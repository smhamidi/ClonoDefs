"""AIRR TSV ingestion, explicit filtering, and call normalization."""

from __future__ import annotations

from collections import Counter, OrderedDict
import csv
import gzip
from io import TextIOBase
import math
from pathlib import Path
import re
import zipfile

from .config import InputConfig
from .model import Exclusion, Sequence

CALL = re.compile(r"IG[HKL][VDJ][A-Za-z0-9./-]+(?:\*[A-Za-z0-9]+)?")
NT = set("ACGT")
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
AA = set("ACDEFGHIKLMNPQRSTVWY")
ASSIGNMENT_COLUMNS = ("clone_id", "clonotype_id")


def parse_calls(raw: str, segment: str) -> tuple[str, ...]:
    """Return distinct calls in AIRR priority order for one V, D, or J segment."""
    return tuple(
        dict.fromkeys(
            match.group().rstrip(".,")
            for match in CALL.finditer(raw.upper())
            if match.group()[3] == segment
        )
    )


def parse_call(raw: str, segment: str) -> tuple[str, str, str]:
    """Return the first called allele, gene and family; alternatives are audited separately."""
    candidates = parse_calls(raw, segment)
    if not candidates:
        return "", "", ""
    allele = candidates[0]
    gene = allele.split("*")[0]
    if segment == "V":
        family_hit = re.match(r"IG[HKL]V\d+", gene)
        family = family_hit.group() if family_hit else ""
    elif segment == "J":
        family_hit = re.match(r"IG[HKL]J\d+", gene)
        family = family_hit.group() if family_hit else ""
    else:
        family = gene
    return allele, gene, family


def boolean(raw: str) -> bool | None:
    if raw.strip().lower() in {"t", "true", "1"}:
        return True
    if raw.strip().lower() in {"f", "false", "0"}:
        return False
    return None


def _open_table(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", newline="", encoding="utf-8-sig")
    if path.suffix == ".zip":
        archive = zipfile.ZipFile(path)
        names = [
            n
            for n in archive.namelist()
            if n.lower().endswith((".tsv", ".txt"))
            and not n.startswith("__MACOSX/")
            and not Path(n).name.startswith("._")
        ]
        if len(names) != 1:
            archive.close()
            raise ValueError("ZIP input must contain exactly one TSV/TXT file")
        import io

        stream = io.TextIOWrapper(
            archive.open(names[0]), newline="", encoding="utf-8-sig"
        )

        class ZipTable:
            def __enter__(self):
                return stream

            def __exit__(self, *_):
                stream.close()
                archive.close()

        return ZipTable()
    return path.open(newline="", encoding="utf-8-sig")


def _vdj_from_row(row: dict[str, str], *, imgt: bool = False) -> str:
    raw = row.get("sequence", "").upper()
    if imgt and row.get("insertions"):
        # IMGT reports coordinates on the corrected sequence in this case.
        return ""
    if not imgt and boolean(row.get("rev_comp", "")) is True:
        raw = raw.translate(COMPLEMENT)[::-1]
    try:
        start = int(row.get("v_sequence_start", ""))
        end = int(row.get("j_sequence_end", ""))
    except (ValueError, TypeError):
        return ""
    if start < 1 or end < start or end > len(raw):
        return ""
    segment = raw[start - 1 : end]
    return segment if set(segment) <= NT else ""


def _ungapped_nt(raw: str) -> str:
    normalized = raw.upper().replace(".", "").replace("-", "")
    return normalized if normalized and set(normalized) <= NT else ""


def _tree_nt(row: dict[str, str], vdj: str, source: str) -> tuple[str, str]:
    if boolean(row.get("complete_vdj", "")) is False:
        return "", ""
    if vdj:
        return vdj, source
    parts = [
        row.get(x, "") for x in ("fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4")
    ]
    joined = "".join(parts).upper()
    if all(parts) and set(joined) <= NT:
        return joined, "frameworks_and_cdrs"
    return "", ""


def _finite_number(raw: str) -> float | None:
    try:
        value = float(raw)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def read_airr(
    path: str | Path, config: InputConfig
) -> tuple[list[Sequence], list[Exclusion], dict]:
    """Read one observation per row unless count_column is explicitly configured."""
    source = Path(path)
    if not source.is_file():
        raise FileNotFoundError(source)
    sequences: list[Sequence] = []
    exclusions: list[Exclusion] = []
    seen: set[str] = set()
    exact_counts: Counter[str] = Counter()
    exact_by_id: dict[str, str] = {}
    total = 0
    with _open_table(source) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)):
            raise ValueError("Duplicate AIRR column names")
        header = set(fields)
        imgt = config.source == "imgt" or (
            config.source == "auto" and {"sequence_analysis_category", "junction_decryption"} <= header
        )
        required = {"sequence_id", "v_call", "j_call", "cdr3_aa"}
        if config.count_column:
            required.add(config.count_column)
        if config.partition_column:
            required.add(config.partition_column)
        absent = required - header
        if absent:
            raise ValueError(f"Missing AIRR columns: {', '.join(sorted(absent))}")
        for row in reader:
            total += 1
            sid = (row.get("sequence_id") or "").strip()
            if not sid:
                exclusions.append(Exclusion(f"row:{total}", "missing_sequence_id"))
                continue
            if sid in seen:
                raise ValueError(f"Duplicate sequence_id: {sid}")
            seen.add(sid)
            if None in row or any(value is None for value in row.values()):
                exclusions.append(Exclusion(sid, "malformed_tsv_row"))
                continue
            try:
                count = int(row[config.count_column]) if config.count_column else 1
                if count < 1:
                    raise ValueError
            except (ValueError, TypeError):
                exclusions.append(Exclusion(sid, "invalid_count"))
                continue
            aligned = row.get("sequence_alignment", "")
            if config.reject_ambiguous_alignment and "N" in aligned.upper():
                exclusions.append(Exclusion(sid, "unknown_base_in_alignment", "quality", total))
                continue
            if config.minimum_exact_nt_count > 1:
                exact = (aligned if "sequence_alignment" in header else row.get("sequence", "")).upper()
                exact_by_id[sid] = exact
                if exact:
                    exact_counts[exact] += count
            v_candidates = parse_calls(row.get("v_call", ""), "V")
            d_candidates = parse_calls(row.get("d_call", ""), "D")
            j_candidates = parse_calls(row.get("j_call", ""), "J")
            if config.ambiguous_call_policy == "reject_cross_gene" and (
                len({call.split("*")[0] for call in v_candidates}) > 1
                or len({call.split("*")[0] for call in j_candidates}) > 1
            ):
                exclusions.append(Exclusion(sid, "ambiguous_v_or_j_gene"))
                continue
            v_allele, v_gene, v_family = parse_call(row.get("v_call", ""), "V")
            d_allele, _, _ = parse_call(row.get("d_call", ""), "D")
            j_allele, j_gene, j_family = parse_call(row.get("j_call", ""), "J")
            cdr3 = row.get("cdr3_aa", "").strip().upper().replace("#", ".")
            if not v_family or not j_family or cdr3 in {"", "_"}:
                exclusions.append(Exclusion(sid, "missing_v_j_or_cdr3"))
                continue
            if v_gene[:3] != j_gene[:3]:
                exclusions.append(Exclusion(sid, "inconsistent_v_d_j_locus"))
                continue
            if config.require_unambiguous_cdr3 and not set(cdr3) <= AA:
                exclusions.append(Exclusion(sid, "invalid_cdr3_aa"))
                continue
            j_nt = row.get("j_sequence_alignment", "").strip().upper()
            if config.require_j_alignment and "j_sequence_alignment" in header and j_nt in {"", "_"}:
                exclusions.append(Exclusion(sid, "missing_j_alignment", "clone_eligibility", total))
                continue
            partition = row.get(config.partition_column, "").strip() if config.partition_column else ""
            if config.partition_column and not partition:
                exclusions.append(Exclusion(sid, "missing_partition_value", "clone_eligibility", total))
                continue
            productive = boolean(row.get("productive", ""))
            if config.require_productive and productive is not True:
                exclusions.append(Exclusion(sid, "not_productive"))
                continue
            coordinate_nt = _vdj_from_row(row, imgt=imgt)
            aligned_nt = _ungapped_nt(row.get("sequence_alignment", ""))
            vdj = aligned_nt if imgt else coordinate_nt
            vdj_source = ("imgt_alignment" if imgt else "coordinates") if vdj else ""
            tree_nt, tree_nt_source = _tree_nt(row, vdj, vdj_source)
            d_calls = tuple(
                parse_calls(row[field], "D")
                for field in ("d2_call", "d3_call")
                if row.get(field)
            )
            sequences.append(
                Sequence(
                    sid,
                    count,
                    v_allele,
                    d_allele,
                    j_allele,
                    v_gene,
                    j_gene,
                    v_family,
                    j_family,
                    cdr3,
                    (row.get("junction_aa") or "").strip().upper(),
                    boolean(row.get("vj_in_frame", "")),
                    productive,
                    vdj,
                    tree_nt,
                    _finite_number(row.get("v_identity", "")),
                    v_candidates,
                    d_candidates,
                    j_candidates,
                    additional_d_calls=d_calls,
                    complete_vdj=boolean(row.get("complete_vdj", "")),
                    vdj_source=vdj_source,
                    coordinate_nt=coordinate_nt,
                    aligned_nt=aligned_nt,
                    tree_nt_source=tree_nt_source,
                    j_nt=j_nt,
                    germline_nt=_ungapped_nt(row.get("germline_alignment", "")),
                    j_identity=_finite_number(row.get("j_identity", "")),
                    d_identity=_finite_number(row.get("d_identity", "")),
                    partition=partition,
                    input_row=total,
                )
            )
    if config.minimum_exact_nt_count > 1:
        retained = []
        for seq in sequences:
            exact = exact_by_id[seq.id]
            if not exact:
                exclusions.append(Exclusion(seq.id, "missing_exact_nt_for_filter"))
            elif exact_counts[exact] < config.minimum_exact_nt_count:
                exclusions.append(Exclusion(seq.id, "below_minimum_exact_nt_count"))
            else:
                retained.append(seq)
        sequences = retained
    return (
        sequences,
        exclusions,
        {
            "input_rows": total,
            "eligible_rows": len(sequences),
            "excluded_rows": len(exclusions),
        },
    )


def write_clone_tables(
    source: Path,
    directory: Path,
    clone_by_id: dict[str, str],
    clonotype_by_id: dict[str, str],
    *,
    max_open_files: int = 64,
) -> tuple[list[str], list[str], dict[str, str]]:
    """Stream original AIRR rows into per-clone TSVs in source order.

    The source is reopened after assignment so arbitrary AIRR columns and their
    original cell values are retained without keeping raw rows in memory. A
    bounded LRU of file handles supports repertoires with many clones.
    """
    if max_open_files < 1:
        raise ValueError("max_open_files must be positive")
    directory.mkdir()
    open_files: OrderedDict[str, tuple[TextIOBase, csv.DictWriter]] = OrderedDict()
    created: set[str] = set()
    exported: set[str] = set()
    try:
        with _open_table(source) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = reader.fieldnames or []
            if len(fields) != len(set(fields)):
                raise ValueError("Input header changed: duplicate columns")
            used = set(fields) | set(ASSIGNMENT_COLUMNS)
            renamed: dict[str, str] = {}
            for assignment_column in ASSIGNMENT_COLUMNS:
                if assignment_column in fields:
                    candidate = f"input_{assignment_column}"
                    suffix = 2
                    while candidate in used:
                        candidate = f"input_{assignment_column}_{suffix}"
                        suffix += 1
                    renamed[assignment_column] = candidate
                    used.add(candidate)
            output_fields = [renamed.get(field, field) for field in fields]
            output_fields.extend(ASSIGNMENT_COLUMNS)
            for row in reader:
                sid = (row.get("sequence_id") or "").strip()
                clone = clone_by_id.get(sid)
                if clone is None:
                    continue
                if sid in exported:
                    raise ValueError(
                        f"Input changed during clone export: duplicate {sid}"
                    )
                if None in row or any(value is None for value in row.values()):
                    raise ValueError(
                        f"Input changed during clone export: malformed {sid}"
                    )
                exported.add(sid)
                if clone in open_files:
                    file, writer = open_files.pop(clone)
                else:
                    if len(open_files) >= max_open_files:
                        oldest_file, _ = open_files.popitem(last=False)[1]
                        oldest_file.close()
                    file = (directory / f"{clone}.tsv").open(
                        "a" if clone in created else "w", newline="", encoding="utf-8"
                    )
                    writer = csv.DictWriter(
                        file,
                        fieldnames=output_fields,
                        delimiter="\t",
                        lineterminator="\n",
                    )
                    if clone not in created:
                        writer.writeheader()
                        created.add(clone)
                open_files[clone] = (file, writer)
                output_row = {renamed.get(field, field): row[field] for field in fields}
                output_row["clone_id"] = clone
                output_row["clonotype_id"] = clonotype_by_id.get(sid, "")
                writer.writerow(output_row)
        if len(exported) != len(clone_by_id):
            raise ValueError(
                "Input changed during clone export: assigned rows are missing"
            )
    finally:
        for file, _ in open_files.values():
            file.close()
    return fields, output_fields, renamed
