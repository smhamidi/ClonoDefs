"""Single reproducible analysis path from AIRR table to research outputs."""

from __future__ import annotations

from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import shutil
import tempfile

from . import __version__
from .config import Config
from .grouping import assign_clones, assign_clonotypes
from .io import read_airr, write_clone_tables
from .model import Exclusion, Sequence
from .tree import Edge, choose_representatives, newick, pairwise_align, spanning_tree


def _write_tsv(path: Path, fields: list[str], records) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(records)


def _digest(path: Path) -> str:
    hash_ = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            hash_.update(chunk)
    return hash_.hexdigest()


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


def _produce(config: Config, input_path: Path, output: Path) -> dict:
    input_sha256 = _digest(input_path)
    sequences, exclusions, stats = read_airr(input_path, config.input)
    if not sequences:
        raise ValueError("No sequences remain after input validation")
    clone_by_id = assign_clones(sequences, config.clone)
    clonotype_by_id, method_exclusions = assign_clonotypes(
        sequences, clone_by_id, config.clonotype
    )
    exclusions.extend(method_exclusions)
    if not clonotype_by_id:
        raise ValueError(
            f"No sequences qualify for {config.clonotype.definition}; see definition requirements"
        )
    by_id = {s.id: s for s in sequences}
    clone_members: dict[str, list[Sequence]] = defaultdict(list)
    clonotype_members: dict[str, list[Sequence]] = defaultdict(list)
    for seq in sequences:
        clone_members[clone_by_id[seq.id]].append(seq)
        if seq.id in clonotype_by_id:
            clonotype_members[clonotype_by_id[seq.id]].append(seq)
    total_count = sum(seq.count for seq in sequences)
    qualified_count = sum(by_id[sid].count for sid in clonotype_by_id)
    _write_tsv(
        output / "assignments.tsv",
        [
            "sequence_id",
            "count",
            "clone_id",
            "clonotype_id",
            "v_allele",
            "d_allele",
            "j_allele",
            "v_gene",
            "j_gene",
            "v_family",
            "j_family",
            "locus",
            "v_call_candidates",
            "d_call_candidates",
            "j_call_candidates",
            "cdr3_aa",
            "junction_aa",
            "vj_in_frame",
            "productive",
            "v_identity",
            "vdj_nt",
            "tree_nt",
        ],
        (
            {
                "sequence_id": seq.id,
                "count": seq.count,
                "clone_id": clone_by_id[seq.id],
                "clonotype_id": clonotype_by_id.get(seq.id, ""),
                "v_allele": seq.v_allele,
                "d_allele": seq.d_allele,
                "j_allele": seq.j_allele,
                "v_gene": seq.v_gene,
                "j_gene": seq.j_gene,
                "v_family": seq.v_family,
                "j_family": seq.j_family,
                "locus": seq.locus,
                "v_call_candidates": ";".join(seq.v_call_candidates),
                "d_call_candidates": ";".join(seq.d_call_candidates),
                "j_call_candidates": ";".join(seq.j_call_candidates),
                "cdr3_aa": seq.cdr3_aa,
                "junction_aa": seq.junction_aa,
                "vj_in_frame": (
                    "" if seq.vj_in_frame is None else str(seq.vj_in_frame).lower()
                ),
                "productive": (
                    "" if seq.productive is None else str(seq.productive).lower()
                ),
                "v_identity": "" if seq.v_identity is None else seq.v_identity,
                "vdj_nt": seq.vdj_nt,
                "tree_nt": seq.tree_nt,
            }
            for seq in sorted(sequences, key=lambda s: s.id)
        ),
    )
    reps = choose_representatives(
        sequences,
        clonotype_by_id,
        prefer_v_identity=(
            config.clonotype.definition == "L2"
            and config.clonotype.l2.representative == "highest_v_identity"
        ),
    )
    tree_reps = choose_representatives(sequences, clonotype_by_id, require_tree_nt=True)
    _write_tsv(
        output / "clones.tsv",
        [
            "clone_id",
            "sequence_rows",
            "read_count",
            "fraction_of_eligible_reads",
            "clonotype_count",
            "v_family",
            "j_family",
        ],
        (
            {
                "clone_id": clone,
                "sequence_rows": len(members),
                "read_count": sum(s.count for s in members),
                "fraction_of_eligible_reads": f"{sum(s.count for s in members) / total_count:.8f}",
                "clonotype_count": sum(
                    t.startswith(clone + "_T") for t in clonotype_members
                ),
                "v_family": members[0].v_family,
                "j_family": members[0].j_family,
            }
            for clone, members in sorted(
                clone_members.items(), key=lambda x: (-sum(s.count for s in x[1]), x[0])
            )
        ),
    )
    _write_tsv(
        output / "clonotypes.tsv",
        [
            "clonotype_id",
            "clone_id",
            "sequence_rows",
            "read_count",
            "fraction_of_qualified_clone_reads",
            "representative_id",
            "representative_cdr3_aa",
            "tree_representative_id",
        ],
        (
            {
                "clonotype_id": t,
                "clone_id": t.split("_T")[0],
                "sequence_rows": len(members),
                "read_count": sum(s.count for s in members),
                "fraction_of_qualified_clone_reads": f"{sum(s.count for s in members) / sum(s.count for s in clone_members[t.split('_T')[0]] if s.id in clonotype_by_id):.8f}",
                "representative_id": reps[t].id,
                "representative_cdr3_aa": reps[t].cdr3_aa,
                "tree_representative_id": tree_reps[t].id if t in tree_reps else "",
            }
            for t, members in sorted(
                clonotype_members.items(),
                key=lambda x: (-sum(s.count for s in x[1]), x[0]),
            )
        ),
    )
    _write_tsv(
        output / "excluded.tsv",
        ["sequence_id", "reason"],
        (
            {"sequence_id": x.sequence_id, "reason": x.reason}
            for x in sorted(exclusions, key=lambda x: (x.sequence_id, x.reason))
        ),
    )
    source_columns, exported_columns, renamed_columns = write_clone_tables(
        input_path, output / "clones", clone_by_id, clonotype_by_id
    )
    if _digest(input_path) != input_sha256:
        raise ValueError("Input file changed during analysis")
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
    manifest = {
        "software": "clonodefs",
        "version": __version__,
        "input_path": str(input_path.resolve()),
        "input_sha256": input_sha256,
        "config": config.as_dict(),
        "input_stats": stats,
        "eligible_read_count": total_count,
        "qualified_clonotype_read_count": qualified_count,
        "eligible_locus_rows": dict(
            sorted(Counter(seq.locus for seq in sequences).items())
        ),
        "eligible_ambiguous_call_rows": {
            segment: sum(
                len(getattr(seq, f"{segment}_call_candidates")) > 1 for seq in sequences
            )
            for segment in ("v", "d", "j")
        },
        "clone_count": len(clone_members),
        "clonotype_count": len(clonotype_members),
        "clone_tables": {
            "directory": "clones",
            "file_pattern": "{clone_id}.tsv",
            "file_count": len(clone_members),
            "row_count": len(sequences),
            "source_columns": source_columns,
            "exported_columns": exported_columns,
            "source_column_renames": renamed_columns,
            "appended_columns": ["clone_id", "clonotype_id"],
        },
        "exclusion_reasons": dict(
            sorted(Counter(x.reason for x in exclusions).items())
        ),
        "similarity_grouping": "lexical first-fit all-pairs partition on distinct CDR3 AA; abundance-independent membership",
        "tree_method": "direct pairwise unit-cost nucleotide edit distance; rooted minimum spanning tree; optimal pairwise edge alignments",
        "trees": tree_summary,
    }
    (output / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    return manifest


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
