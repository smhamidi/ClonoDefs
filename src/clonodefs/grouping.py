"""Clone and clonotype assignment, independent of file formats."""

from __future__ import annotations

from collections import defaultdict

from .config import CloneConfig, ClonotypeConfig
from .model import Exclusion, Sequence
from .similarity import all_pairs_partition


def assign_clones(sequences: list[Sequence], config: CloneConfig) -> dict[str, str]:
    """Partition by V/J call level then cluster distinct CDR3 AA strings."""
    blocks: dict[tuple[str, str], list[Sequence]] = defaultdict(list)
    for seq in sequences:
        v = seq.v_family if config.v_j_level == "family" else seq.v_gene
        j = seq.j_family if config.v_j_level == "family" else seq.j_gene
        blocks[(v, j)].append(seq)
    clusters: list[list[str]] = []
    for key in sorted(blocks):
        block = blocks[key]
        by_cdr3: dict[str, list[str]] = defaultdict(list)
        for seq in block:
            by_cdr3[seq.cdr3_aa].append(seq.id)
        for group in all_pairs_partition(
            set(by_cdr3), config.cdr3_similarity_threshold, config.similarity_metric
        ):
            clusters.append([sid for cdr3 in group for sid in by_cdr3[cdr3]])
    weights = {seq.id: seq.count for seq in sequences}
    clusters.sort(key=lambda ids: (-sum(weights[sid] for sid in ids), min(ids)))
    return {sid: f"C{i:06d}" for i, ids in enumerate(clusters, 1) for sid in ids}


def definition_key(seq: Sequence, method: str) -> tuple[str, ...] | None:
    if method == "L1":
        return (seq.vdj_nt,) if seq.vdj_nt else None
    if method == "L2":
        calls = (
            seq.v_call_candidates or (seq.v_allele,),
            seq.d_call_candidates or (seq.d_allele,),
            seq.j_call_candidates or (seq.j_allele,),
        )
        if (
            not all("*" in call for call in (seq.v_allele, seq.d_allele, seq.j_allele))
            or any(len(set(alternatives)) != 1 for alternatives in calls)
            or seq.vj_in_frame is not True
            or not seq.junction_aa.startswith("C")
            or not seq.junction_aa.endswith(("W", "F"))
        ):
            return None
        return (seq.v_allele, seq.d_allele, seq.j_allele, seq.cdr3_aa)
    if method == "L3":
        return (seq.v_family, seq.j_family, seq.cdr3_aa)
    return (seq.v_gene,)


def assign_clonotypes(
    sequences: list[Sequence], clone_by_id: dict[str, str], config: ClonotypeConfig
) -> tuple[dict[str, str], list[Exclusion]]:
    """Apply L1–L5 within supplied clone assignments.

    L4 uses the configured similarity metric. L5 uses same-length positional
    identity. Similarity partitions use a documented lexical all-pairs rule.
    """
    blocks: dict[str, list[Sequence]] = defaultdict(list)
    exclusions: list[Exclusion] = []
    for seq in sequences:
        key = definition_key(seq, config.definition)
        if key is None:
            if config.definition == "L1":
                reason = "missing_full_vdj_nt"
            elif config.definition == "L2" and any(
                len(set(calls)) > 1
                for calls in (
                    seq.v_call_candidates,
                    seq.d_call_candidates,
                    seq.j_call_candidates,
                )
            ):
                reason = "ambiguous_imgt_allele"
            elif config.definition == "L2" and not seq.d_allele:
                reason = "missing_d_allele"
            else:
                reason = "missing_imgt_allele_anchor_or_frame"
            exclusions.append(Exclusion(seq.id, reason))
        else:
            blocks[clone_by_id[seq.id]].append(seq)
    result: dict[str, str] = {}
    for clone in sorted(blocks):
        block = blocks[clone]
        groups: list[list[Sequence]] = []
        if config.definition in {"L1", "L2", "L3"}:
            by_key: dict[tuple[str, ...], list[Sequence]] = defaultdict(list)
            for seq in block:
                by_key[definition_key(seq, config.definition)].append(seq)
            groups = list(by_key.values())
        else:
            by_gene: dict[tuple[str, int | None], list[Sequence]] = defaultdict(list)
            for seq in block:
                length = len(seq.cdr3_aa) if config.definition == "L5" else None
                by_gene[(seq.v_gene, length)].append(seq)
            for gene_block in by_gene.values():
                by_cdr3: dict[str, list[Sequence]] = defaultdict(list)
                for seq in gene_block:
                    by_cdr3[seq.cdr3_aa].append(seq)
                metric = (
                    config.similarity_metric if config.definition == "L4" else "hamming"
                )
                for component in all_pairs_partition(
                    set(by_cdr3), config.similarity_threshold, metric
                ):
                    groups.append([seq for cdr3 in component for seq in by_cdr3[cdr3]])
        groups.sort(
            key=lambda group: (-sum(s.count for s in group), min(s.id for s in group))
        )
        for i, group in enumerate(groups, 1):
            for seq in group:
                result[seq.id] = f"{clone}_T{i:04d}"
    return result, exclusions
