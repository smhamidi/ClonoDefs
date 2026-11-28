"""Read original records, resolve AIRR annotations, and export every row."""

from __future__ import annotations

import csv
import gzip
import json
import math
import re
import tarfile
import zipfile
from collections import Counter, OrderedDict
from contextlib import contextmanager
from dataclasses import dataclass
from io import TextIOWrapper
from pathlib import Path

from .config import InputConfig
from .model import Exclusion, Sequence

CALL = re.compile(r"IG[HKL][VDJ][A-Za-z0-9./()-]+(?:\*[A-Za-z0-9]+)?")
FAMILY = re.compile(r"IG[HKL][VJ]\d+")
NT = set("ACGT")
AA = set("ACDEFGHIKLMNPQRSTVWY")
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
ASSIGNMENT_COLUMNS = ("input_row", "clone_id", "clonotype_id")
UNASSIGNED_COLUMN = "source_fields_json"


@dataclass(frozen=True, slots=True)
class InputRow:
    number: int
    id: str
    source_id: str
    count: int | None
    id_status: str = "original"
    exact_count: int | None = None


@dataclass(slots=True)
class InputData:
    rows: list[InputRow]
    sequences: list[Sequence]
    exclusions: list[Exclusion]
    source: str
    exact_count_source: str
    has_j_alignment: bool

    @property
    def stats(self) -> dict[str, int]:
        return {
            "input_rows": len(self.rows),
            "eligible_rows": len(self.sequences),
            "excluded_rows": len(self.exclusions),
        }


def parse_calls(raw: str, segment: str) -> tuple[str, ...]:
    """Return distinct candidates in their reported order."""
    return tuple(
        dict.fromkeys(
            match.group().rstrip(".,)")
            for match in CALL.finditer(raw.upper())
            if match.group()[3] == segment
        )
    )


def _gene(allele: str) -> str:
    return allele.split("*", 1)[0]


def _family(gene: str) -> str:
    match = FAMILY.match(gene)
    return match.group() if match else gene.split("-", 1)[0]


def parse_call(raw: str, segment: str) -> tuple[str, str, str]:
    candidates = parse_calls(raw, segment)
    if not candidates:
        return "", "", ""
    allele = candidates[0]
    gene = _gene(allele)
    return allele, gene, gene if segment == "D" else _family(gene)


def boolean(raw: str) -> bool | None:
    value = raw.strip().lower()
    if value in {"t", "true", "1"}:
        return True
    if value in {"f", "false", "0"}:
        return False
    return None


def _table_member(names: list[str]) -> str:
    choices = [
        name
        for name in names
        if "__MACOSX" not in Path(name).parts and not Path(name).name.startswith("._")
    ]
    for suffix in (".tsv", ".csv", ".txt"):
        matches = [
            name
            for name in choices
            if Path(name).suffix.lower() == suffix
            and not Path(name).stem.lower().endswith("parameters")
        ]
        if len(matches) == 1:
            return matches[0]
        if matches:
            raise ValueError(f"Archive contains more than one {suffix} data table")
    raise ValueError("Archive contains no AIRR table")


@contextmanager
def _open_table(path: Path):
    extension = path.suffix.lower()
    options = {"newline": "", "encoding": "utf-8-sig"}
    if extension == ".zip":
        with zipfile.ZipFile(path) as archive:
            name = _table_member(
                [item.filename for item in archive.infolist() if not item.is_dir()]
            )
            if archive.namelist().count(name) != 1:
                raise ValueError(
                    "Archive contains duplicate entries for the AIRR table"
                )
            with TextIOWrapper(archive.open(name), **options) as handle:
                yield handle, Path(name).suffix.lower()
    elif path.name.lower().endswith((".txz", ".tar.xz", ".tar.gz", ".tgz", ".tar")):
        with tarfile.open(path) as archive:
            members = [item for item in archive.getmembers() if item.isfile()]
            name = _table_member([item.name for item in members])
            if sum(item.name == name for item in members) != 1:
                raise ValueError(
                    "Archive contains duplicate entries for the AIRR table"
                )
            with TextIOWrapper(archive.extractfile(name), **options) as handle:
                yield handle, Path(name).suffix.lower()
    elif extension == ".gz":
        with gzip.open(path, "rt", **options) as handle:
            yield handle, Path(path.stem).suffix.lower()
    else:
        with path.open(**options) as handle:
            yield handle, extension


@contextmanager
def _read_table(path: Path):
    try:
        with _open_table(path) as (handle, extension):
            reader = csv.reader(
                handle, delimiter="," if extension == ".csv" else "\t", strict=True
            )
            columns = next(reader, [])
            if not columns or "" in columns or len(columns) != len(set(columns)):
                raise ValueError(
                    "The AIRR header must contain unique, nonblank column names"
                )
            yield columns, (row for row in reader if row)
    except (
        zipfile.BadZipFile,
        tarfile.TarError,
        csv.Error,
        UnicodeError,
        EOFError,
    ) as exc:
        raise ValueError(
            f"Could not read the AIRR table in {path.name}: {exc}"
        ) from exc


def _column_indexes(columns: list[str]) -> dict[str, int]:
    indexes = {name: index for index, name in enumerate(columns)}
    for name in columns:
        if name.startswith("imgt_airr_"):
            indexes.setdefault(name.removeprefix("imgt_airr_"), indexes[name])
    if "Seq_ID" in indexes:
        indexes.setdefault("sequence_id", indexes["Seq_ID"])
    return indexes


def _value(fields: list[str], indexes: dict[str, int], column: str) -> str:
    index = indexes.get(column)
    return fields[index] if index is not None and index < len(fields) else ""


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
    except ValueError:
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


def _germline(row: dict[str, str]) -> tuple[str, str]:
    v, j = (row.get(f"{segment}_germline_alignment", "") for segment in ("v", "j"))
    d_segments = [
        (segment, row.get(f"{segment}_germline_alignment", ""))
        for segment in ("d", "d2", "d3")
        if row.get(f"{segment}_call") or row.get(f"{segment}_germline_alignment")
    ]
    junction_fields = [f"np{i}" for i in range(1, len(d_segments) + 2)]
    if (
        v
        and j
        and all(field in row for field in junction_fields)
        and all(sequence for _, sequence in d_segments)
    ):
        parts = [v, row.get("np1", "")]
        for index, (_, sequence) in enumerate(d_segments, 2):
            parts.extend([sequence, row.get(f"np{index}", "")])
        parts.append(j)
        if germline := _ungapped_nt("".join(parts)):
            return germline, "germline_segments_with_annotated_junction"
    aligned = _ungapped_nt(row.get("germline_alignment", ""))
    return aligned, "germline_alignment" if aligned else ""


def _finite_number(raw: str) -> float | None:
    try:
        value = float(raw)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def _read_count(raw: str, configured: bool) -> int | None:
    if not configured:
        return 1
    try:
        count = int(raw)
    except ValueError:
        return None
    return count if count > 0 else None


def _exact_counts(source: Path, config: InputConfig) -> Counter[tuple[str, str]]:
    counts: Counter[tuple[str, str]] = Counter()
    with _read_table(source) as (columns, records):
        indexes = _column_indexes(columns)
        nucleotide_field = (
            "sequence_alignment" if "sequence_alignment" in indexes else "sequence"
        )
        for fields in records:
            if len(columns) != len(fields):
                continue
            count = _read_count(
                _value(fields, indexes, config.count_column), bool(config.count_column)
            )
            if count is None:
                continue
            aligned = _value(fields, indexes, "sequence_alignment")
            if config.reject_ambiguous_alignment and "N" in aligned.upper():
                continue
            exact = _value(fields, indexes, nucleotide_field).upper()
            if exact:
                partition = (
                    _value(fields, indexes, config.partition_column).strip()
                    if config.partition_column
                    else ""
                )
                counts[partition, exact] += count
    return counts


def _sequence(
    record: InputRow,
    row: dict[str, str],
    config: InputConfig,
    imgt: bool,
    has_j_alignment: bool,
) -> tuple[Sequence | None, str, str]:
    v_calls = parse_calls(row.get("v_call", ""), "V")
    d_calls = parse_calls(row.get("d_call", ""), "D")
    j_calls = parse_calls(row.get("j_call", ""), "J")
    cdr3 = row["cdr3_aa"].strip().upper().replace("#", ".")
    if not v_calls or not j_calls or cdr3 in {"", "_"}:
        return None, "clone_eligibility", "missing_v_j_or_cdr3"
    v_allele, j_allele = v_calls[0], j_calls[0]
    if v_allele[:3] != j_allele[:3]:
        return None, "clone_eligibility", "inconsistent_v_j_locus"
    if config.ambiguous_call_policy == "reject_cross_gene" and any(
        len({_gene(call) for call in calls}) > 1 for calls in (v_calls, j_calls)
    ):
        return None, "clone_eligibility", "ambiguous_v_or_j_gene"
    if config.require_unambiguous_cdr3 and not set(cdr3) <= AA:
        return None, "clone_eligibility", "invalid_cdr3_aa"
    j_nt = row.get("j_sequence_alignment", "").strip().upper()
    if config.require_j_alignment and has_j_alignment and j_nt in {"", "_"}:
        return None, "clone_eligibility", "missing_j_alignment"
    partition = (
        row.get(config.partition_column, "").strip() if config.partition_column else ""
    )
    if config.partition_column and not partition:
        return None, "clone_eligibility", "missing_partition_value"

    v_gene, j_gene = _gene(v_allele), _gene(j_allele)
    coordinate_nt = _vdj_from_row(row, imgt=imgt)
    raw_alignment = row.get("sequence_alignment", "")
    aligned_nt = _ungapped_nt(raw_alignment)
    use_alignment = imgt and bool(raw_alignment)
    vdj = aligned_nt if use_alignment else coordinate_nt
    vdj_source = ("imgt_alignment" if use_alignment else "coordinates") if vdj else ""
    tree_nt, tree_nt_source = _tree_nt(row, vdj, vdj_source)
    germline_nt, germline_source = _germline(row)
    return (
        Sequence(
            id=record.id,
            count=record.count,
            v_allele=v_allele,
            d_allele=d_calls[0] if d_calls else "",
            j_allele=j_allele,
            v_gene=v_gene,
            j_gene=j_gene,
            v_family=_family(v_gene),
            j_family=_family(j_gene),
            cdr3_aa=cdr3,
            junction_aa=row.get("junction_aa", "").strip().upper(),
            vj_in_frame=boolean(row.get("vj_in_frame", "")),
            productive=boolean(row.get("productive", "")),
            vdj_nt=vdj,
            tree_nt=tree_nt,
            v_identity=_finite_number(row.get("v_identity", "")),
            v_call_candidates=v_calls,
            d_call_candidates=d_calls,
            j_call_candidates=j_calls,
            additional_d_calls=tuple(
                parse_calls(row[field], "D")
                for field in ("d2_call", "d3_call")
                if row.get(field)
            ),
            complete_vdj=boolean(row.get("complete_vdj", "")),
            vdj_source=vdj_source,
            coordinate_nt=coordinate_nt,
            aligned_nt=aligned_nt,
            tree_nt_source=tree_nt_source,
            j_nt=j_nt if j_nt != "_" else "",
            germline_nt=germline_nt,
            germline_source=germline_source,
            j_identity=_finite_number(row.get("j_identity", "")),
            d_identity=_finite_number(row.get("d_identity", "")),
            partition=partition,
            input_row=record.number,
        ),
        "",
        "",
    )


def read_input(path: str | Path, config: InputConfig) -> InputData:
    source = Path(path)
    rows: list[InputRow] = []
    sequences: list[Sequence] = []
    exclusions: list[Exclusion] = []
    used_ids: set[str] = set()
    apply_abundance_filter = config.minimum_exact_nt_count > 1
    counts = _exact_counts(source, config) if apply_abundance_filter else Counter()
    with _read_table(source) as (columns, records):
        indexes = _column_indexes(columns)
        required = {"sequence_id", "v_call", "j_call", "cdr3_aa"}
        required.update(x for x in (config.count_column, config.partition_column) if x)
        if missing := required - indexes.keys():
            raise ValueError(f"Missing AIRR columns: {', '.join(sorted(missing))}")
        imgt = config.source == "imgt" or (
            config.source == "auto"
            and (
                {"sequence_analysis_category", "junction_decryption"} <= indexes.keys()
                or any(name.startswith("imgt_airr_") for name in columns)
            )
        )
        nucleotide_field = (
            "sequence_alignment" if "sequence_alignment" in indexes else "sequence"
        )
        has_j_alignment = "j_sequence_alignment" in indexes
        # Avoid building row dictionaries for unrelated source metadata.
        names = {
            "v_call",
            "d_call",
            "j_call",
            "cdr3_aa",
            "sequence",
            "sequence_alignment",
            "insertions",
            "rev_comp",
            "v_sequence_start",
            "j_sequence_end",
            "complete_vdj",
            "fwr1",
            "cdr1",
            "fwr2",
            "cdr2",
            "fwr3",
            "cdr3",
            "fwr4",
            "j_sequence_alignment",
            "junction_aa",
            "vj_in_frame",
            "productive",
            "v_identity",
            "d_identity",
            "j_identity",
            "d2_call",
            "d3_call",
            "germline_alignment",
            "v_germline_alignment",
            "d_germline_alignment",
            "d2_germline_alignment",
            "d3_germline_alignment",
            "j_germline_alignment",
            "np1",
            "np2",
            "np3",
            "np4",
            config.partition_column,
        }
        annotation_indexes = {name: indexes[name] for name in names if name in indexes}

        for number, fields in enumerate(records, 1):
            source_id = _value(fields, indexes, "sequence_id")
            sid = source_id.strip()
            id_status = "original"
            if not sid or sid in used_ids:
                id_status = "duplicate" if sid else "missing"
                sid = f"{sid} [row {number}]".strip()
                while sid in used_ids:
                    sid += "_"
            used_ids.add(sid)
            count = _read_count(
                _value(fields, indexes, config.count_column), bool(config.count_column)
            )
            exact_count = None
            aligned = _value(fields, indexes, "sequence_alignment")
            stage, reason = "", ""
            if len(fields) != len(columns):
                stage, reason = "input", "malformed_tsv_row"
            elif count is None:
                stage, reason = "input", "invalid_count"
            elif config.reject_ambiguous_alignment and "N" in aligned.upper():
                stage, reason = "quality", "unknown_base_in_alignment"
            elif apply_abundance_filter:
                exact = _value(fields, indexes, nucleotide_field).upper()
                partition = (
                    _value(fields, indexes, config.partition_column).strip()
                    if config.partition_column
                    else ""
                )
                if not exact:
                    stage, reason = "abundance", "missing_exact_nt_for_filter"
                else:
                    exact_count = counts[partition, exact]
                    if exact_count < config.minimum_exact_nt_count:
                        stage, reason = "abundance", "below_minimum_exact_nt_count"
            record = InputRow(number, sid, source_id, count, id_status, exact_count)
            rows.append(record)
            if not reason:
                row = {
                    name: fields[index] for name, index in annotation_indexes.items()
                }
                if (
                    config.require_productive
                    and boolean(row.get("productive", "")) is not True
                ):
                    stage, reason = "productivity", "not_productive"
                else:
                    seq, stage, reason = _sequence(
                        record, row, config, imgt, has_j_alignment
                    )
                    if seq is not None:
                        sequences.append(seq)
            if reason:
                exclusions.append(Exclusion(sid, reason, stage, number))
    return InputData(
        rows,
        sequences,
        exclusions,
        "imgt" if imgt else "airr",
        nucleotide_field,
        has_j_alignment,
    )


def read_airr(
    path: str | Path, config: InputConfig
) -> tuple[list[Sequence], list[Exclusion], dict]:
    data = read_input(path, config)
    return data.sequences, data.exclusions, data.stats


def write_clone_tables(
    source: Path,
    directory: Path,
    records: list[InputRow],
    clone_by_id: dict[str, str],
    clonotype_by_id: dict[str, str],
    *,
    max_open_files: int = 64,
) -> tuple[list[str], list[str], dict[str, str]]:
    """Export rows in source order, including rows without clone assignments."""
    if max_open_files < 1:
        raise ValueError("max_open_files must be positive")
    directory.mkdir()
    open_files = OrderedDict()
    created: set[str] = set()
    exported: set[str] = set()
    assignment_columns = (*ASSIGNMENT_COLUMNS, UNASSIGNED_COLUMN)
    try:
        with _read_table(source) as (fields, source_rows):
            used = set(fields) | set(assignment_columns)
            renamed: dict[str, str] = {}
            for field in assignment_columns:
                if field not in fields:
                    continue
                candidate = f"input_{field}"
                suffix = 2
                while candidate in used:
                    candidate = f"input_{field}_{suffix}"
                    suffix += 1
                renamed[field] = candidate
                used.add(candidate)
            header = [renamed.get(field, field) for field in fields] + list(
                ASSIGNMENT_COLUMNS
            )
            with (directory.parent / "unassigned.tsv").open(
                "w", encoding="utf-8", newline=""
            ) as out:
                unassigned = csv.writer(out, delimiter="\t", lineterminator="\n")
                unassigned.writerow([*header, UNASSIGNED_COLUMN])
                for record, raw in zip(records, source_rows, strict=True):
                    clone = clone_by_id.get(record.id, "")
                    appended = [
                        record.number,
                        clone,
                        clonotype_by_id.get(record.id, ""),
                    ]
                    if not clone:
                        original = (
                            raw
                            if len(raw) == len(fields)
                            else (
                                raw[: len(fields)]
                                + [""] * max(0, len(fields) - len(raw))
                            )
                        )
                        extra = (
                            json.dumps(raw, ensure_ascii=False)
                            if len(raw) != len(fields)
                            else ""
                        )
                        unassigned.writerow([*original, *appended, extra])
                        continue
                    if len(raw) != len(fields):
                        raise ValueError(
                            f"Input changed during export at row {record.number}"
                        )
                    if clone in open_files:
                        file, writer = open_files.pop(clone)
                    else:
                        if len(open_files) >= max_open_files:
                            oldest_file, _ = open_files.popitem(last=False)[1]
                            oldest_file.close()
                        file = (directory / f"{clone}.tsv").open(
                            "a" if clone in created else "w",
                            newline="",
                            encoding="utf-8",
                        )
                        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
                        if clone not in created:
                            writer.writerow(header)
                            created.add(clone)
                    open_files[clone] = file, writer
                    writer.writerow([*raw, *appended])
                    exported.add(record.id)
        if exported != clone_by_id.keys():
            raise ValueError("Assigned rows are missing from the clone export")
    finally:
        for file, _ in open_files.values():
            file.close()
    return fields, header, renamed


def write_tsv(path: Path, fields, records) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(records)
