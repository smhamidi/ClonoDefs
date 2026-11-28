"""Select tree inputs and record each clonotype's tree decision."""

from __future__ import annotations

import logging
import shutil
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from .config import Config, TreeConfig
from .io import write_tsv
from .model import Sequence
from .tree import distance, hamming_distance, newick, pairwise_align, spanning_tree

LOG = logging.getLogger(__name__)

TREE_DECISIONS = {
    "written": "This clonotype is in the tree.",
    "disabled": "Tree generation was disabled.",
    "outside_clone_limit": "The clone was outside the configured abundance ranking for trees.",
    "missing_tree_sequence": "No member had a usable V(D)J sequence with the configured coverage.",
    "different_sequence_source": "The available sequence spans a different region from the other tree representatives.",
    "outside_clonotype_limit": "The clonotype was outside the configured abundance ranking for this tree.",
    "no_germline_reference": "The selected group had no usable annotated germline reference.",
    "missing_alignment_tool": "MUSCLE was unavailable.",
    "alignment_failed": "MUSCLE could not produce a verified alignment.",
    "incomparable_sequence_spans": "The selected sequences have different lengths and unaligned Hamming distance requires equal lengths.",
}


def _write_fasta(path: Path, sequences: dict[str, str]) -> None:
    path.write_text(
        "".join(f">{label}\n{sequence}\n" for label, sequence in sequences.items()),
        encoding="ascii",
    )


def _read_fasta(path: Path) -> dict[str, str]:
    fragments: dict[str, list[str]] = {}
    label = None
    with path.open(encoding="ascii") as handle:
        for line in handle:
            value = line.strip()
            if not value:
                continue
            if value.startswith(">"):
                identifiers = value[1:].split()
                if not identifiers:
                    raise ValueError("MUSCLE returned an empty FASTA identifier")
                label = identifiers[0]
                if label in fragments:
                    raise ValueError("MUSCLE returned a repeated FASTA identifier")
                fragments[label] = []
            elif label is None:
                raise ValueError(
                    "MUSCLE returned a sequence without a FASTA identifier"
                )
            else:
                fragments[label].append(value.upper())
    return {label: "".join(parts) for label, parts in fragments.items()}


def _muscle(
    sequences: dict[str, str], settings: TreeConfig, executable: str
) -> dict[str, str]:
    if len(sequences) == 1:
        return sequences
    with TemporaryDirectory(prefix="clonodefs-muscle-") as tmp:
        input_path = Path(tmp) / "sequences.fasta"
        output_path = Path(tmp) / "aligned.fasta"
        _write_fasta(input_path, sequences)
        flags = (
            ("-in", "-out") if settings.muscle_version == 3 else ("-align", "-output")
        )
        proc = subprocess.run(
            [executable, flags[0], str(input_path), flags[1], str(output_path)],
            capture_output=True,
            text=True,
            timeout=settings.muscle_timeout_seconds,
            check=False,
        )
        if proc.returncode:
            detail = (proc.stderr or proc.stdout).strip().splitlines()
            raise ValueError(
                detail[-1][:500]
                if detail
                else f"MUSCLE exited with code {proc.returncode}"
            )
        aligned = _read_fasta(output_path)
    if (
        aligned.keys() != sequences.keys()
        or len(set(map(len, aligned.values()))) != 1
        or any(
            strands.replace("-", "") != sequences[label]
            for label, strands in aligned.items()
        )
    ):
        raise ValueError(
            "The multiple alignment does not match the original tree sequences"
        )
    return {label: aligned[label] for label in sequences}


def _identity(value: float | None) -> float:
    return -1.0 if value is None else value


def _sequence_scope(seq: Sequence) -> str:
    if seq.tree_nt_source in {"imgt_alignment", "coordinates"}:
        return "V(D)J interval"
    return seq.tree_nt_source


def _root(
    method: str,
    chosen: list[str],
    representatives: dict[str, Sequence],
    variant_abundance: dict[str, int],
) -> str | None:
    if method == "most_abundant_clonotype":
        return chosen[0]
    if method == "highest_v_identity":
        return min(
            chosen,
            key=lambda label: (-_identity(representatives[label].v_identity), label),
        )
    germline_candidates = [
        label for label in chosen if representatives[label].germline_nt
    ]
    return min(
        germline_candidates,
        key=lambda label: (
            -_identity(representatives[label].v_identity),
            -_identity(representatives[label].j_identity),
            -_identity(representatives[label].d_identity),
            -variant_abundance[label],
            label,
        ),
        default=None,
    )


def _write_clone_tree(
    tree_dir: Path,
    clone: str,
    chosen: list[str],
    representatives: dict[str, Sequence],
    abundance: dict[str, int],
    variant_abundance: dict[str, int],
    config: Config,
    executable: str | None,
) -> dict:
    if not chosen:
        return {"status": "no_representative_nucleotide_sequence"}
    root_type = _root(config.root_method, chosen, representatives, variant_abundance)
    if root_type is None:
        return {"status": "no_germline_reference"}
    root_seq = representatives[root_type]
    sequences = {label: representatives[label].tree_nt for label in chosen}
    representative_ids = {label: representatives[label].id for label in chosen}
    weights = {label: abundance[label] for label in chosen}
    inferred = config.root_method == "inferred_germline"
    root_id = f"{clone}_germline" if inferred else root_type
    if inferred:
        sequences[root_id] = root_seq.germline_nt
        representative_ids[root_id] = root_seq.id
        weights[root_id] = 1

    aligned = None
    if config.tree.alignment == "muscle":
        if executable is None:
            return {"status": "missing_alignment_tool"}
        try:
            aligned = _muscle(sequences, config.tree, executable)
        except subprocess.TimeoutExpired:
            return {
                "status": "alignment_failed",
                "detail": f"MUSCLE exceeded {config.tree.muscle_timeout_seconds} seconds.",
            }
        except (ValueError, OSError) as error:
            return {"status": "alignment_failed", "detail": str(error)}

    positional = config.tree.distance_metric == "hamming"
    measure = hamming_distance if positional else distance
    compared = aligned if positional and aligned is not None else sequences
    if positional and len(set(map(len, compared.values()))) != 1:
        return {"status": "incomparable_sequence_spans"}
    edges = spanning_tree(compared, root_id, weights, measure)

    if aligned is not None:
        _write_fasta(tree_dir / f"{clone}.msa.fasta", aligned)
    (tree_dir / f"{clone}.nwk").write_text(newick(edges, root_id), encoding="utf-8")
    write_tsv(
        tree_dir / f"{clone}_edges.tsv",
        ("parent", "child", "distance"),
        (
            {"parent": edge.parent, "child": edge.child, "distance": edge.distance}
            for edge in edges
        ),
    )
    alignment_rows = []
    for edge in edges:
        a, b = compared[edge.parent], compared[edge.child]
        if not positional:
            a, b = pairwise_align(a, b)
        if hamming_distance(a, b) != edge.distance:
            raise AssertionError("Edge alignment disagrees with the tree distance")
        alignment_rows.append(
            {
                "parent": edge.parent,
                "child": edge.child,
                "parent_representative_id": representative_ids[edge.parent],
                "child_representative_id": representative_ids[edge.child],
                "aligned_parent_nt": a,
                "aligned_child_nt": b,
                "edit_distance": edge.distance,
            }
        )
    write_tsv(
        tree_dir / f"{clone}_edge_alignments.tsv",
        (
            "parent",
            "child",
            "parent_representative_id",
            "child_representative_id",
            "aligned_parent_nt",
            "aligned_child_nt",
            "edit_distance",
        ),
        alignment_rows,
    )
    return {
        "status": "written",
        "nodes": len(sequences),
        "root_clonotype_id": root_type,
        "root_node_id": root_id,
        "root_representative_id": root_seq.id,
        "root_type": "inferred_germline" if inferred else "observed_representative",
        "root_sequence_source": root_seq.germline_source
        if inferred
        else root_seq.tree_nt_source,
        "edge_alignment": "multiple_sequence_alignment"
        if positional and aligned is not None
        else "positional"
        if positional
        else "pairwise",
    }


def write_trees(
    config: Config,
    output: Path,
    clone_members: dict[str, list[Sequence]],
    clonotype_members: dict[str, list[Sequence]],
    representatives: dict[str, Sequence],
) -> list[dict]:
    trees = []
    decisions = {}
    selected = (
        sorted(
            clone_members,
            key=lambda clone: (-sum(seq.count for seq in clone_members[clone]), clone),
        )[: config.tree.top_clones]
        if config.tree.enabled
        else []
    )
    types_by_clone = defaultdict(list)
    abundance = {}
    variant_abundance = {}
    for clonotype, members in clonotype_members.items():
        types_by_clone[clonotype.split("_T", 1)[0]].append(clonotype)
        abundance[clonotype] = sum(seq.count for seq in members)
        if representative := representatives.get(clonotype):
            variant_abundance[clonotype] = sum(
                seq.count for seq in members if seq.tree_nt == representative.tree_nt
            )
    executable = None
    if selected and config.tree.alignment == "muscle":
        executable = shutil.which(config.tree.muscle_executable)
    tree_dir = output / "trees"
    if selected:
        tree_dir.mkdir()
    for clonotype in clonotype_members:
        decisions[clonotype] = (
            "outside_clone_limit"
            if config.tree.enabled and config.tree.top_clones
            else "disabled"
        )
    for clone in selected:
        ranked = sorted(
            types_by_clone[clone], key=lambda label: (-abundance[label], label)
        )
        available = [label for label in ranked if label in representatives]
        scope = _sequence_scope(representatives[available[0]]) if available else ""
        comparable = [
            label
            for label in available
            if _sequence_scope(representatives[label]) == scope
        ]
        chosen = comparable[: config.tree.max_clonotypes_per_clone]
        result = (
            _write_clone_tree(
                tree_dir,
                clone,
                chosen,
                representatives,
                abundance,
                variant_abundance,
                config,
                executable,
            )
            if ranked
            else {"status": "no_qualifying_clonotypes"}
        )
        chosen_set, comparable_set = set(chosen), set(comparable)
        for label in ranked:
            if label in chosen_set:
                decisions[label] = result["status"]
            elif label not in representatives:
                decisions[label] = "missing_tree_sequence"
            elif label not in comparable_set:
                decisions[label] = "different_sequence_source"
            else:
                decisions[label] = "outside_clonotype_limit"
        if result["status"] != "written":
            LOG.info(
                "Tree for %s was skipped (%s)",
                clone,
                result["status"].replace("_", " "),
            )
        trees.append(
            {
                "clone_id": clone,
                "selected_clonotypes": len(chosen),
                "clonotypes_in_tree": len(chosen)
                if result["status"] == "written"
                else 0,
                "clonotypes_without_tree_sequence": len(ranked) - len(available),
                "tree_sequence_scope": scope,
                "clonotype_decisions": dict(
                    sorted(Counter(decisions[label] for label in ranked).items())
                ),
                **result,
            }
        )
    write_tsv(
        output / "tree_status.tsv",
        ("clone_id", "clonotype_id", "representative_id", "status", "explanation"),
        (
            {
                "clone_id": label.split("_T", 1)[0],
                "clonotype_id": label,
                "representative_id": representatives[label].id
                if label in representatives
                else "",
                "status": status,
                "explanation": TREE_DECISIONS[status],
            }
            for label, status in sorted(decisions.items())
        ),
    )
    return trees
