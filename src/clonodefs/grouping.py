"""Clone and clonotype assignment, independent of file formats."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

from .config import CloneConfig, ClonotypeConfig
from .consensus import cluster_block
from .model import Exclusion, Sequence
from .similarity import all_pairs_partition


@dataclass(slots=True)
class CloneInference:
    initial: dict[str, str]
    final: dict[str, str]
    refined_ids: set[str]


def assign_clones(sequences: list[Sequence], config: CloneConfig) -> dict[str, str]:
    return infer_clones(sequences, config).final


def _clone_ids(groups: list[list[Sequence]], prefix: str) -> dict[str, str]:
    groups.sort(
        key=lambda group: (-sum(s.count for s in group), min(s.id for s in group))
    )
    return {
        seq.id: f"{prefix}{i:06d}" for i, group in enumerate(groups, 1) for seq in group
    }


def infer_clones(sequences: list[Sequence], config: CloneConfig) -> CloneInference:
    """Assign clones and report initial groups and rows moved in refinement."""
    blocks: dict[tuple[str, ...], list[Sequence]] = defaultdict(list)
    for seq in sequences:
        blocks[(seq.partition, *_vj_key(seq, config.v_j_level))].append(seq)
    initial: list[list[Sequence]] = []
    final: list[list[Sequence]] = []
    moved: set[str] = set()
    for key in sorted(blocks):
        block = blocks[key]
        if config.algorithm == "consensus":
            initial_groups, final_groups, moved_in_block = cluster_block(block, config)
            initial.extend(initial_groups)
            final.extend(final_groups)
            moved.update(moved_in_block)
            continue
        by_cdr3: dict[str, list[Sequence]] = defaultdict(list)
        for seq in block:
            by_cdr3[seq.cdr3_aa].append(seq)
        for group in all_pairs_partition(
            set(by_cdr3), config.cdr3_similarity_threshold, config.similarity_metric
        ):
            members = [seq for cdr3 in group for seq in by_cdr3[cdr3]]
            initial.append(members)
            final.append(members)
    return CloneInference(_clone_ids(initial, "I"), _clone_ids(final, "C"), moved)


def _vj_key(seq: Sequence, level: str) -> tuple[str, ...]:
    if level == "family":
        return seq.v_family, seq.j_family
    if level == "gene":
        return seq.v_gene, seq.j_gene
    if level == "allele":
        return seq.v_allele, seq.j_allele
    return ()


def _l2_key(
    seq: Sequence, config: ClonotypeConfig
) -> tuple[tuple[str, ...] | None, str]:
    settings = config.l2
    d_optional = settings.d_allele == "when_applicable" and seq.locus in {"IGK", "IGL"}
    if not seq.d_allele and not d_optional:
        return None, "missing_d_allele"

    calls = [seq.v_call_candidates or (seq.v_allele,)]
    if seq.d_allele:
        calls.append(seq.d_call_candidates or (seq.d_allele,))
    calls.extend(seq.additional_d_calls)
    calls.append(seq.j_call_candidates or (seq.j_allele,))
    if any(not options or "*" not in options[0] for options in calls):
        return None, "missing_imgt_allele"
    if any(options[0][:3] != seq.locus for options in calls):
        return None, "inconsistent_imgt_locus"
    if settings.ambiguous_alleles == "exclude" and any(
        len(set(options)) > 1 for options in calls
    ):
        return None, "ambiguous_imgt_allele"
    if settings.require_in_frame and seq.vj_in_frame is not True:
        return None, "junction_frame_not_confirmed"
    if settings.check_anchors:
        junction = seq.junction_aa
        if not (
            len(junction) >= 3
            and junction[0] == settings.v_anchor
            and junction[-1] in settings.j_anchors
        ):
            return None, "missing_imgt_anchors"
        if junction[1:-1] != seq.cdr3_aa:
            return None, "inconsistent_junction_cdr3"
    return (*(options[0] for options in calls), seq.cdr3_aa), ""


def definition_evidence(
    seq: Sequence, config: ClonotypeConfig
) -> tuple[tuple[str, ...] | None, str]:
    method = config.definition
    if method == "L1":
        if seq.complete_vdj is False:
            return None, "incomplete_vdj"
        if config.l1.coverage == "require_confirmed" and seq.complete_vdj is not True:
            return None, "unconfirmed_vdj_coverage"
        nucleotide, _ = l1_nucleotide(seq, config)
        return ((nucleotide,), "") if nucleotide else (None, "missing_full_vdj_nt")
    if method == "L2":
        return _l2_key(seq, config)
    if method == "L3":
        return (*_vj_key(seq, config.l3.v_j_level), seq.cdr3_aa), ""
    return (seq.v_gene,), ""


def l1_nucleotide(seq: Sequence, config: ClonotypeConfig) -> tuple[str, str]:
    source = config.l1.nucleotide_source
    if source == "auto":
        return seq.vdj_nt, seq.vdj_source
    if source == "alignment":
        return seq.aligned_nt, source
    return seq.coordinate_nt, source


def definition_key(
    seq: Sequence, method: str | ClonotypeConfig
) -> tuple[str, ...] | None:
    config = ClonotypeConfig(definition=method) if isinstance(method, str) else method
    return definition_evidence(seq, config)[0]


def assign_clonotypes(
    sequences: list[Sequence], clone_by_id: dict[str, str], config: ClonotypeConfig
) -> tuple[dict[str, str], list[Exclusion]]:
    """Apply the selected definition to each clone independently."""
    exact = config.definition in {"L1", "L2", "L3"}
    length_matters = config.definition == "L5"
    blocks = defaultdict(lambda: defaultdict(list))
    exclusions: list[Exclusion] = []
    for seq in sequences:
        key, reason = definition_evidence(seq, config)
        if key is None:
            exclusions.append(Exclusion(seq.id, reason, "clonotypes", seq.input_row))
            continue
        if length_matters:
            key = (*key, len(seq.cdr3_aa))
        blocks[clone_by_id[seq.id]][key].append(seq)

    result: dict[str, str] = {}
    for clone in sorted(blocks):
        groups = []
        for block in blocks[clone].values():
            if exact:
                groups.append(block)
                continue
            by_cdr3 = defaultdict(list)
            for seq in block:
                by_cdr3[seq.cdr3_aa].append(seq)
            for component in all_pairs_partition(
                set(by_cdr3), config.threshold, config.metric
            ):
                groups.append([seq for cdr3 in component for seq in by_cdr3[cdr3]])
        groups.sort(
            key=lambda group: (-sum(s.count for s in group), min(s.id for s in group))
        )
        for i, group in enumerate(groups, 1):
            for seq in group:
                result[seq.id] = f"{clone}_T{i:04d}"
    return result, exclusions
