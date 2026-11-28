"""Run one analysis and write its results and provenance atomically."""

from __future__ import annotations

from collections import Counter, defaultdict
import csv
import hashlib
import json
import logging
from pathlib import Path
import shutil
import tempfile

from . import __version__
from .audit import REASONS, stage_totals, write_report
from .config import Config
from .grouping import assign_clonotypes, infer_clones
from .io import InputData, read_input, write_clone_tables
from .model import Sequence
from .tree import Edge, choose_representatives, newick, pairwise_align, spanning_tree

LOG = logging.getLogger(__name__)

SEQUENCE_FIELDS = (
    "v_allele", "d_allele", "j_allele", "v_gene", "j_gene", "v_family", "j_family",
    "locus", "v_call_candidates", "d_call_candidates", "j_call_candidates",
    "cdr3_aa", "junction_aa", "vj_in_frame", "productive", "v_identity", "vdj_nt",
    "tree_nt", "vdj_source", "tree_nt_source", "complete_vdj", "partition",
)
ASSIGNMENT_FIELDS = (
    "input_row", "source_sequence_id", "sequence_id", "id_status", "count",
    "exact_nt_count", "initial_clone_id", "clone_id", "refinement_moved",
    "clonotype_id", "status", "stopped_at", "reason", "explanation",
    *SEQUENCE_FIELDS,
)
STAGE_FIELDS = (
    "stage", "description", "rows_entered", "rows_continuing", "rows_excluded",
    "known_reads_entered", "known_reads_continuing", "known_reads_excluded", "reasons",
)


def _write_tsv(path: Path, fields, records) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def _digest(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _annotation_value(value):
    if isinstance(value, tuple):
        return ";".join(value)
    if isinstance(value, bool):
        return str(value).lower()
    return value


def _assignment_rows(data, inference, clonotype_by_id, exclusions):
    sequences = {seq.id: seq for seq in data.sequences}
    by_row = {exclusion.input_row: exclusion for exclusion in exclusions}
    for row in data.rows:
        seq = sequences.get(row.id)
        stopped = by_row.get(row.number)
        clone = inference.final.get(row.id, "")
        clonotype = clonotype_by_id.get(row.id, "")
        status = "assigned" if clonotype else "clone_only" if clone else "unassigned"
        annotations = (
            {field: _annotation_value(getattr(seq, field)) for field in SEQUENCE_FIELDS}
            if seq else {}
        )
        yield {
            "input_row": row.number,
            "source_sequence_id": row.source_id,
            "sequence_id": row.id,
            "id_status": row.id_status,
            "count": row.count,
            "exact_nt_count": row.exact_count,
            "initial_clone_id": inference.initial.get(row.id, ""),
            "clone_id": clone,
            "refinement_moved": "true" if row.id in inference.refined_ids else "false" if clone else "",
            "clonotype_id": clonotype,
            "status": status,
            "stopped_at": stopped.stage if stopped else "",
            "reason": stopped.reason if stopped else "",
            "explanation": REASONS[stopped.reason] if stopped else "",
            **annotations,
        }


def _write_group_summaries(
    output, clone_members, clonotype_members, qualified_reads, reps, tree_reps
) -> None:
    clone_counts = {clone: sum(seq.count for seq in members) for clone, members in clone_members.items()}
    type_counts = {clonotype: sum(seq.count for seq in members) for clonotype, members in clonotype_members.items()}
    by_clone = Counter(clonotype.split("_T", 1)[0] for clonotype in clonotype_members)
    total = sum(clone_counts.values())
    _write_tsv(
        output / "clones.tsv",
        ("clone_id", "sequence_rows", "read_count", "fraction_of_eligible_reads", "clonotype_count", "v_family", "j_family", "partition"),
        (
            {
                "clone_id": clone,
                "sequence_rows": len(members),
                "read_count": clone_counts[clone],
                "fraction_of_eligible_reads": f"{clone_counts[clone] / total:.8f}",
                "clonotype_count": by_clone[clone],
                "v_family": members[0].v_family,
                "j_family": members[0].j_family,
                "partition": members[0].partition,
            }
            for clone, members in sorted(clone_members.items(), key=lambda item: (-clone_counts[item[0]], item[0]))
        ),
    )
    _write_tsv(
        output / "clonotypes.tsv",
        (
            "clonotype_id", "clone_id", "sequence_rows", "read_count",
            "fraction_of_qualified_clone_reads", "representative_id", "representative_cdr3_aa",
            "tree_representative_id",
        ),
        (
            {
                "clonotype_id": clonotype,
                "clone_id": (clone := clonotype.split("_T", 1)[0]),
                "sequence_rows": len(members),
                "read_count": type_counts[clonotype],
                "fraction_of_qualified_clone_reads": f"{type_counts[clonotype] / qualified_reads[clone]:.8f}",
                "representative_id": reps[clonotype].id,
                "representative_cdr3_aa": reps[clonotype].cdr3_aa,
                "tree_representative_id": tree_reps[clonotype].id if clonotype in tree_reps else "",
            }
            for clonotype, members in sorted(clonotype_members.items(), key=lambda item: (-type_counts[item[0]], item[0]))
        ),
    )


def _produce(config: Config, input_path: Path, output: Path) -> dict:
    LOG.info("Reading %s and applying the configured input checks", input_path.name)
    input_sha256 = _digest(input_path)
    data = read_input(input_path, config.input)
    sequences = data.sequences
    LOG.info("%s of %s input rows can enter clone assignment", f"{len(sequences):,}", f"{len(data.rows):,}")
    inference = infer_clones(sequences, config.clone)
    clone_by_id = inference.final
    LOG.info("Assigning clonotypes with preset %s", config.clonotype.definition)
    clonotype_by_id, definition_exclusions = assign_clonotypes(
        sequences, clone_by_id, config.clonotype
    )
    exclusions = sorted([*data.exclusions, *definition_exclusions], key=lambda item: item.input_row)
    clone_members: dict[str, list[Sequence]] = defaultdict(list)
    clonotype_members: dict[str, list[Sequence]] = defaultdict(list)
    qualified_reads = Counter()
    for seq in sequences:
        clone = clone_by_id[seq.id]
        clone_members[clone].append(seq)
        if clonotype := clonotype_by_id.get(seq.id):
            clonotype_members[clonotype].append(seq)
            qualified_reads[clone] += seq.count

    _write_tsv(output / "assignments.tsv", ASSIGNMENT_FIELDS, _assignment_rows(data, inference, clonotype_by_id, exclusions))
    reps = choose_representatives(
        sequences,
        clonotype_by_id,
        prefer_v_identity=(
            config.clonotype.definition == "L2"
            and config.clonotype.l2.representative == "highest_v_identity"
        ),
    )
    tree_reps = choose_representatives(sequences, clonotype_by_id, require_tree_nt=True)
    _write_group_summaries(output, clone_members, clonotype_members, qualified_reads, reps, tree_reps)
    _write_tsv(
        output / "excluded.tsv",
        ("input_row", "source_sequence_id", "sequence_id", "stage", "reason", "explanation"),
        (
            {
                "input_row": exclusion.input_row,
                "source_sequence_id": data.rows[exclusion.input_row - 1].source_id,
                "sequence_id": exclusion.sequence_id,
                "stage": exclusion.stage,
                "reason": exclusion.reason,
                "explanation": REASONS[exclusion.reason],
            }
            for exclusion in exclusions
        ),
    )
    LOG.info("Writing clone and unassigned exports for all %s input rows", f"{len(data.rows):,}")
    source_columns, exported_columns, renamed_columns = write_clone_tables(
        input_path, output / "clones", data.rows, clone_by_id, clonotype_by_id
    )
    if _digest(input_path) != input_sha256:
        raise ValueError("Input file changed during analysis")

    LOG.info("Checking distance tree settings and available sequences")
    tree_summary = _write_trees(config, output, clone_members, clonotype_members, tree_reps)
    stages = stage_totals(data, exclusions)
    _write_tsv(
        output / "stages.tsv",
        STAGE_FIELDS,
        ({**stage, "reasons": json.dumps(stage["reasons"], sort_keys=True)} for stage in stages),
    )
    manifest = {
        "software": "clonodefs",
        "version": __version__,
        "input_path": str(input_path.resolve()),
        "input_sha256": input_sha256,
        "input_source": data.source,
        "config": config.as_dict(),
        "input_stats": data.stats,
        "eligible_read_count": sum(seq.count for seq in sequences),
        "qualified_clonotype_read_count": sum(qualified_reads.values()),
        "eligible_locus_rows": dict(sorted(Counter(seq.locus for seq in sequences).items())),
        "eligible_ambiguous_call_rows": {
            segment: sum(len(getattr(seq, f"{segment}_call_candidates")) > 1 for seq in sequences)
            for segment in ("v", "d", "j")
        },
        "clone_count": len(clone_members),
        "clonotype_count": len(clonotype_members),
        "clone_tables": {
            "directory": "clones",
            "file_pattern": "{clone_id}.tsv",
            "file_count": len(clone_members),
            "row_count": len(sequences),
            "unassigned_file": "unassigned.tsv",
            "unassigned_rows": len(data.rows) - len(sequences),
            "source_columns": source_columns,
            "exported_columns": exported_columns,
            "source_column_renames": renamed_columns,
            "appended_columns": ["input_row", "clone_id", "clonotype_id"],
        },
        "exclusion_reasons": dict(sorted(Counter(item.reason for item in exclusions).items())),
        "trace": {
            "initial_clone_count": len(set(inference.initial.values())),
            "refined_rows": len(inference.refined_ids),
            "clonotype_rows": len(clonotype_by_id),
            "generated_or_disambiguated_ids": sum(row.id_status != "original" for row in data.rows),
            "input_rows_without_valid_count": sum(row.count is None for row in data.rows),
            "stages": stages,
        },
        "similarity_grouping": {
            "clones": config.clone.algorithm,
            "clonotypes": "lexical first-fit all-pairs" if config.clonotype.definition in {"L4", "L5"} else "exact keys",
        },
        "tree_method": "rooted minimum spanning tree of observed representatives",
        "trees": tree_summary,
    }
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    write_report(output / "run_report.md", input_path, config, data, manifest)
    LOG.info("Finished with %s clones and %s clonotypes. See run_report.md in the output directory.",
             f"{len(clone_members):,}", f"{len(clonotype_members):,}")
    return manifest


def _edge_alignment_rows(
    edges: list[Edge], sequences: dict[str, str], representatives: dict[str, Sequence]
):
    for edge in edges:
        parent_aligned, child_aligned = pairwise_align(
            sequences[edge.parent], sequences[edge.child]
        )
        observed_distance = sum(a != b for a, b in zip(parent_aligned, child_aligned))
        if observed_distance != edge.distance:
            raise AssertionError("Pairwise alignment disagrees with tree edge distance")
        yield {
            "parent": edge.parent,
            "child": edge.child,
            "parent_representative_id": representatives[edge.parent].id,
            "child_representative_id": representatives[edge.child].id,
            "aligned_parent_nt": parent_aligned,
            "aligned_child_nt": child_aligned,
            "edit_distance": edge.distance,
        }


def _write_trees(config, output, clone_members, clonotype_members, tree_reps):
    tree_summary = []
    if config.tree.enabled and config.tree.top_clones:
        tree_dir = output / "trees"
        tree_dir.mkdir()
        selected_clones = sorted(
            clone_members, key=lambda c: (-sum(s.count for s in clone_members[c]), c)
        )[: config.tree.top_clones]
        for clone in selected_clones:
            types = [t for t in clonotype_members if t.startswith(clone + "_T")]
            types.sort(key=lambda t: (-sum(s.count for s in clonotype_members[t]), t))
            chosen = [t for t in types if t in tree_reps][
                : config.tree.max_clonotypes_per_clone
            ]
            missing_representatives = sum(t not in tree_reps for t in types)
            if not chosen:
                tree_summary.append(
                    {
                        "clone_id": clone,
                        "status": "no_representative_nucleotide_sequence",
                        "clonotypes_without_tree_sequence": missing_representatives,
                    }
                )
                continue
            if config.tree.root_method == "highest_v_identity":
                root_type = min(
                    chosen,
                    key=lambda t: (
                        -(
                            tree_reps[t].v_identity
                            if tree_reps[t].v_identity is not None
                            else -1
                        ),
                        t,
                    ),
                )
            else:
                root_type = chosen[0]
            tree_sequences = {t: tree_reps[t].tree_nt for t in chosen}
            abundance = {t: sum(s.count for s in clonotype_members[t]) for t in chosen}
            edges = spanning_tree(tree_sequences, root_type, abundance)
            (tree_dir / f"{clone}.nwk").write_text(newick(edges, root_type))
            _write_tsv(
                tree_dir / f"{clone}_edges.tsv",
                ["parent", "child", "distance"],
                (
                    {"parent": e.parent, "child": e.child, "distance": e.distance}
                    for e in edges
                ),
            )
            _write_tsv(
                tree_dir / f"{clone}_edge_alignments.tsv",
                [
                    "parent",
                    "child",
                    "parent_representative_id",
                    "child_representative_id",
                    "aligned_parent_nt",
                    "aligned_child_nt",
                    "edit_distance",
                ],
                _edge_alignment_rows(edges, tree_sequences, tree_reps),
            )
            tree_summary.append(
                {
                    "clone_id": clone,
                    "status": "written",
                    "root_clonotype_id": root_type,
                    "nodes": len(chosen),
                    "root_type": "observed_representative",
                    "clonotypes_without_tree_sequence": missing_representatives,
                }
            )
    return tree_summary


def run(config: Config, input_path: Path, output: Path) -> dict:
    """Write a complete result directory, or leave no partial result."""
    config.validate()
    input_path = input_path.resolve()
    output = output.resolve()
    if output.exists():
        raise FileExistsError(f"Output directory exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=".clonodefs-", dir=output.parent))
    try:
        manifest = _produce(config, input_path, staging)
        staging.rename(output)
        return manifest
    except BaseException:
        shutil.rmtree(staging)
        raise
