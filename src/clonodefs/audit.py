"""Plain-language and machine-readable records of pipeline decisions."""

from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path

from .config import Config
from .io import InputData
from .model import Exclusion

STAGES = {
    "input": "Read the input table",
    "quality": "Check nucleotide quality",
    "abundance": "Apply the exact-sequence count minimum",
    "productivity": "Check rearrangement productivity",
    "clone_eligibility": "Check annotations for clone assignment",
    "clone_inference": "Assign initial clones",
    "refinement": "Refine clone membership",
    "clonotypes": "Assign clonotypes",
}

REASONS = {
    "malformed_tsv_row": "This row has a different number of fields from the header.",
    "invalid_count": "The configured read-count field has no positive whole number.",
    "unknown_base_in_alignment": "The nucleotide alignment contains an unknown base (N).",
    "missing_exact_nt_for_filter": "There is no nucleotide sequence for the exact-sequence count filter.",
    "below_minimum_exact_nt_count": "This exact nucleotide sequence has fewer observations than the configured minimum.",
    "not_productive": "The annotation does not explicitly mark this rearrangement as productive.",
    "missing_v_j_or_cdr3": "A V call, J call, or CDR3 amino acid sequence is missing.",
    "ambiguous_v_or_j_gene": "Alternative V or J calls name different genes and this run rejects such alternatives.",
    "inconsistent_v_j_locus": "The reported V and J calls come from different immunoglobulin chains.",
    "invalid_cdr3_aa": "The CDR3 contains a symbol outside the 20 standard amino acids.",
    "missing_j_alignment": "The input has a J nucleotide alignment column, but this row has no J alignment.",
    "missing_partition_value": "The configured sample grouping field is empty.",
    "incomplete_vdj": "The annotation marks the V(D)J region as incomplete.",
    "unconfirmed_vdj_coverage": "This preset requires explicit confirmation of full V(D)J coverage.",
    "missing_full_vdj_nt": "There is no usable, unambiguous V(D)J nucleotide sequence from the selected source.",
    "missing_d_allele": "This preset requires an annotated D allele for this chain.",
    "missing_imgt_allele": "At least one required gene call has no allele designation.",
    "inconsistent_imgt_locus": "The allele calls do not come from the same immunoglobulin chain.",
    "ambiguous_imgt_allele": "At least one gene has multiple candidate alleles and this preset requires a single call.",
    "junction_frame_not_confirmed": "The junction is not explicitly annotated as in frame.",
    "missing_imgt_anchors": "The junction does not have the required amino acids at both ends.",
    "inconsistent_junction_cdr3": "The junction sequence between its anchors differs from the annotated CDR3.",
}

PRESETS = {
    "L1": "Strict full V(D)J nucleotide identity",
    "L2": "IMGT-style allele, anchor, frame and exact CDR3 grouping",
    "L3": "Exact CDR3 amino acid grouping",
    "L4": "Same V gene and similar CDR3 amino acids",
    "L5": "Same V gene and CDR3 length with positional identity",
}

METRICS = {
    "length_aware": "length-aware similarity (positional identity for equal lengths)",
    "hamming": "Hamming (comparison at the same positions)",
    "levenshtein": "Levenshtein (substitutions, insertions and deletions)",
    "alignment": "global alignment identity (matching residues divided by alignment columns)",
}

TREE_STATES = {
    "written": "Tree written",
    "no_qualifying_clonotypes": "This clone had no clonotypes under the selected preset",
    "no_representative_nucleotide_sequence": "No clonotype had a usable V(D)J sequence for this tree",
    "no_germline_reference": "No selected clonotype had an annotated germline reference",
    "missing_alignment_tool": "MUSCLE was unavailable",
    "alignment_failed": "MUSCLE could not align these sequences",
    "incomparable_sequence_spans": "The nucleotide sequences did not have comparable coverage",
}


def stage_totals(data: InputData, exclusions: list[Exclusion]) -> list[dict]:
    reasons = defaultdict(Counter)
    excluded_reads = Counter()
    reads = sum(row.count or 0 for row in data.rows)
    for exclusion in exclusions:
        reasons[exclusion.stage][exclusion.reason] += 1
        excluded_reads[exclusion.stage] += data.rows[exclusion.input_row - 1].count or 0

    row_count = len(data.rows)
    stages = []
    for stage, title in STAGES.items():
        counts = reasons[stage]
        excluded_rows = sum(counts.values())
        stages.append(
            {
                "stage": stage,
                "description": title,
                "rows_entered": row_count,
                "rows_continuing": row_count - excluded_rows,
                "rows_excluded": excluded_rows,
                "known_reads_entered": reads,
                "known_reads_continuing": reads - excluded_reads[stage],
                "known_reads_excluded": excluded_reads[stage],
                "reasons": dict(sorted(counts.items())),
            }
        )
        row_count -= excluded_rows
        reads -= excluded_reads[stage]
    return stages


def _policy_notes(config: Config, data: InputData) -> list[str]:
    inp = config.input
    clone = config.clone
    presets = config.clonotype
    mode = {
        "consensus": "consensus clustering",
        "all_pairs": "all-pairs similarity clustering",
    }[clone.algorithm]
    notes = [
        f"- The input was interpreted as {'IMGT' if data.source == 'imgt' else 'general AIRR'} data.",
        f"- {('Counts came from the ' + inp.count_column + ' column.') if inp.count_column else 'Each input row counted as one observation.'}",
        f"- {'Excluded' if inp.reject_ambiguous_alignment else 'Retained'} rows with an unknown base (N) in the nucleotide alignment.",
        (
            f"- Required {inp.minimum_exact_nt_count:,} observations of an identical nucleotide sequence in `{data.exact_count_source}`."
            if inp.minimum_exact_nt_count > 1
            else "- The minimum exact-sequence count filter was off."
        ),
        (
            "- Required explicit productive annotation."
            if inp.require_productive
            else "- Both productive and nonproductive records could enter clone assignment."
        ),
        (
            "- Used the first reported V and J calls and kept all alternatives in the output."
            if inp.ambiguous_call_policy == "first"
            else "- Excluded records with V or J calls spanning multiple genes."
        ),
        f"- Used {mode} within V/J {clone.v_j_level} groups at a {clone.cdr3_similarity_threshold:.2%} threshold using {METRICS[clone.similarity_metric]}.",
    ]
    if inp.partition_column:
        notes.append(
            f"- Grouped records separately by the `{inp.partition_column}` column."
        )
    if inp.require_j_alignment:
        notes.append(
            "- Required a J nucleotide alignment where the input provided that column."
            if data.has_j_alignment
            else "- The input has no J nucleotide alignment column. Clone grouping proceeded using V, J and CDR3 annotations."
        )
    if inp.require_unambiguous_cdr3:
        notes.append("- Required CDR3 strings made up of the 20 standard amino acids.")
    if clone.algorithm == "consensus":
        notes.append(
            f"- Allowed a CDR3 length difference of up to {clone.length_tolerance} for ordinary J calls and {clone.ighj6_length_tolerance} for IGHJ6."
        )
        notes.append(
            f"- Built consensus clusters in batches of up to {clone.chunk_size:,} distinct CDR3s per length."
        )
    if presets.definition == "L1":
        source = {
            "auto": "the annotated IMGT V(D)J alignment or orientation-corrected AIRR coordinates",
            "coordinates": "orientation-corrected coordinates",
            "alignment": "the ungapped nucleotide alignment",
        }[presets.l1.nucleotide_source]
        coverage = (
            "required explicit confirmation of complete coverage"
            if presets.l1.coverage == "require_confirmed"
            else "excluded records explicitly marked incomplete"
        )
        notes.append(
            f"- Grouped identical V(D)J nucleotide sequences using {source} and {coverage}."
        )
    elif presets.definition == "L2":
        l2 = presets.l2
        d_rule = "for every chain" if l2.d_allele == "required" else "for heavy chains"
        ambiguity = (
            "required single allele calls"
            if l2.ambiguous_alleles == "exclude"
            else "used the first reported alleles"
        )
        notes.append(
            f"- Compared allele calls and exact CDR3 amino acids, required D {d_rule}, and {ambiguity}."
        )
        if l2.check_anchors:
            endings = " or ".join(l2.j_anchors)
            notes.append(
                f"- Required a junction starting with {l2.v_anchor} and ending in {endings}. The sequence between the anchors had to match the CDR3."
            )
        if l2.require_in_frame:
            notes.append("- Required an explicit in-frame junction annotation.")
    elif presets.definition == "L3":
        level = presets.l3.v_j_level
        field = (
            "the CDR3 alone within each clone"
            if level == "cdr3_only"
            else f"V/J {level} and the exact CDR3"
        )
        notes.append(f"- Compared {field}.")
    else:
        length = " and the same CDR3 length" if presets.definition == "L5" else ""
        notes.append(
            f"- Required the same V gene{length} and at least {presets.threshold:.2%} similarity using {METRICS[presets.metric]}."
        )
    return notes


def write_report(
    destination: Path, source: Path, config: Config, data: InputData, manifest: dict
) -> None:
    trace = manifest["trace"]
    rows = manifest["input_stats"]["input_rows"]
    clones = manifest["clone_count"]
    assigned = manifest["input_stats"]["eligible_rows"]
    typed = trace["clonotype_rows"]
    level = config.clonotype.definition
    lines = [
        "# ClonoDefs run report",
        "",
        f"**Input** {source.name}",
        "",
        f"**Preset** {level} · {PRESETS[level]}",
        "",
        "| Outcome | Count |",
        "| --- | ---: |",
        f"| Input rows saved in the exports | {rows:,} |",
        f"| Rows assigned to a clone | {assigned:,} |",
        f"| Rows assigned to a clonotype | {typed:,} |",
        f"| Rows kept in a clone without a clonotype | {assigned - typed:,} |",
        f"| Rows kept without a clone | {rows - assigned:,} |",
        f"| Clones | {clones:,} |",
        f"| Clonotypes | {manifest['clonotype_count']:,} |",
        "",
        "## How the rows progressed",
        "",
        "| Stage | Entered | Continued | Stopped here |",
        "| --- | ---: | ---: | ---: |",
    ]
    for stage in trace["stages"]:
        lines.append(
            f"| {stage['description']} | {stage['rows_entered']:,} | {stage['rows_continuing']:,} | {stage['rows_excluded']:,} |"
        )
    lines.extend(
        [
            "",
            "A row that stopped is still in the export. Each row is counted at its first stopping stage.",
        ]
    )
    if trace["input_rows_without_valid_count"]:
        lines.append(
            f"{trace['input_rows_without_valid_count']:,} rows had no valid read count. The table above counts rows."
        )
    if config.input.count_column:
        known_reads = trace["stages"][0]["known_reads_entered"]
        lines.append(
            f"Valid counts represented {known_reads:,} reads. "
            f"{manifest['eligible_read_count']:,} reads entered clone assignment and "
            f"{manifest['qualified_clonotype_read_count']:,} received clonotype assignments."
        )
    if trace["generated_or_disambiguated_ids"]:
        lines.append(
            f"The pipeline generated or disambiguated {trace['generated_or_disambiguated_ids']:,} analysis IDs. The original IDs are in the source export."
        )
    lines.extend(
        [
            "",
            "### Why rows stopped",
            "",
        ]
    )
    has_exclusions = False
    for stage in trace["stages"]:
        if stage["reasons"]:
            has_exclusions = True
            lines.extend([f"**{stage['description']}**", ""])
            for reason, count in stage["reasons"].items():
                lines.append(f"- **{count:,}** — {REASONS[reason]}")
            lines.append("")
    if not has_exclusions:
        lines.extend(
            ["Every input row received a clone and a clonotype assignment.", ""]
        )
    lines.extend(["## Settings used", "", *_policy_notes(config, data), ""])
    if (
        config.clone.algorithm == "consensus"
        and config.clone.refine
        and config.clone.refinement_passes
    ):
        lines.append(
            f"Refinement examined up to {config.clone.refinement_passes} passes per V/J group and moved {trace['refined_rows']:,} rows at least once. The number of clones went from {trace['initial_clone_count']:,} to {clones:,}."
        )
    else:
        lines.append("Clone refinement was off.")
    ambiguity = manifest["eligible_ambiguous_call_rows"]
    lines.append(
        f"Among clone-assigned rows, {ambiguity['v']:,} had multiple V candidates, {ambiguity['d']:,} had multiple D candidates, and {ambiguity['j']:,} had multiple J candidates."
    )
    lines.extend(["", "## Distance trees", ""])
    if config.tree.enabled and config.tree.top_clones:
        root_style = {
            "inferred_germline": "the germline assembled from the highest-ranked reference",
            "most_abundant_clonotype": "the representative of the most abundant clonotype",
            "highest_v_identity": "the representative with the highest V identity",
        }[config.root_method]
        if config.tree.distance_metric == "levenshtein":
            comparison = "pairwise Levenshtein edit distance"
        elif config.tree.alignment == "muscle":
            comparison = "Hamming distance on the MUSCLE multiple alignment"
        else:
            comparison = "Hamming distance on equal-length nucleotide sequences"
        lines.extend(
            [
                f"Requested trees for up to {config.tree.top_clones} clones and {config.tree.max_clonotypes_per_clone} clonotypes per clone.",
                f"The selected root is {root_style}. Tree edges use {comparison}.",
                "",
            ]
        )
    if not manifest["trees"]:
        lines.append("Tree generation was off or no clones were available.")
    else:
        lines.extend(
            [
                "| Clone | Result | Root | Clonotypes in tree |",
                "| --- | --- | --- | ---: |",
            ]
        )
        for tree in manifest["trees"]:
            status = TREE_STATES[tree["status"]]
            root = tree.get("root_representative_id", "—")
            lines.append(
                f"| {tree['clone_id']} | {status} | {root.replace('|', '&#124;')} | {tree['clonotypes_in_tree']} |"
            )
        lines.append("")
        lines.append(
            "See the manifest for tree selection and sequence-coverage counts."
        )
    lines.extend(
        [
            "",
            "## Find a particular row",
            "",
            "Use the input row number to connect the source data, assignment decisions, and exports.",
            "",
            "- [Assignments](assignments.tsv) gives the result and reason for every input row.",
            "- [Exclusions](excluded.tsv) lists rows that stopped and the stage where they stopped.",
            "- [Clone exports](clones/) contain all rows assigned to each clone, including rows without a clonotype.",
            "- [Unassigned source rows](unassigned.tsv) contains the original values for rows without a clone.",
            "- [Tree decisions](tree_status.tsv) gives the tree outcome for each clonotype.",
            "- [Stage totals](stages.tsv) and the [manifest](manifest.json) record the settings and counts for reuse.",
        ]
    )
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")
