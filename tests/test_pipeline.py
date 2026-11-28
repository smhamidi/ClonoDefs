import csv
import gzip
import io
import json
import zipfile
from dataclasses import replace
from pathlib import Path

import pytest

from clonodefs.config import (
    ClonotypeConfig,
    Config,
    InputConfig,
    TreeConfig,
    load_config,
)
from clonodefs.io import (
    InputRow,
    parse_call,
    parse_calls,
    read_airr,
    write_clone_tables,
)
from clonodefs.pipeline import run
from clonodefs.similarity import edit_distance
from clonodefs.tree import distance, newick, pairwise_align, spanning_tree


def input_config(**overrides):
    options = {
        "minimum_exact_nt_count": 1,
        "require_unambiguous_cdr3": True,
        "ambiguous_call_policy": "reject_cross_gene",
    }
    return InputConfig(**(options | overrides))


def test_call_parsing_and_invalid_input(tmp_path):
    assert parse_call("Homsap IGHV4-38-2*01 F, or Homsap IGHV4-38-2*02 F", "V") == (
        "IGHV4-38-2*01",
        "IGHV4-38-2",
        "IGHV4",
    )
    path = tmp_path / "x.tsv"
    path.write_text(
        "sequence_id\tv_call\tj_call\tcdr3_aa\nA\tIGHV3-23*01\tIGHJ4*01\tAAAA\nA\tIGHV3-23*01\tIGHJ4*01\tAAAA\n"
    )
    records, exclusions, _ = read_airr(path, input_config(path=str(path)))
    assert [row.id for row in records] == ["A", "A [row 2]"]
    assert exclusions == []


def test_cross_gene_call_policy_is_explicit(tmp_path):
    path = tmp_path / "calls.tsv"
    path.write_text(
        "sequence_id\tv_call\tj_call\tcdr3_aa\n"
        "a\tIGHV3-23*01, or IGHV3-30*01\tIGHJ4*01\tAAAA\n"
        "b\tIGHV3-23*01, or IGHV3-23*02\tIGHJ4*01\tAAAA\n"
    )
    assert parse_calls("IGHV3-23*01, or IGHV3-30*01", "V") == (
        "IGHV3-23*01",
        "IGHV3-30*01",
    )
    rows, excluded, _ = read_airr(path, input_config(path=str(path)))
    assert [row.id for row in rows] == ["b"]
    assert [(item.sequence_id, item.reason) for item in excluded] == [
        ("a", "ambiguous_v_or_j_gene")
    ]
    rows_first, excluded_first, _ = read_airr(
        path, input_config(path=str(path), ambiguous_call_policy="first")
    )
    assert [row.id for row in rows_first] == ["a", "b"]
    assert excluded_first == []
    assert rows_first[0].v_call_candidates == ("IGHV3-23*01", "IGHV3-30*01")


def test_mixed_heavy_and_light_chain_calls_are_excluded(tmp_path):
    path = tmp_path / "mixed.tsv"
    path.write_text(
        "sequence_id\tv_call\tj_call\tcdr3_aa\na\tIGHV3-23*01\tIGKJ1*01\tAAAA\n"
    )
    rows, exclusions, _ = read_airr(path, input_config(path=str(path)))
    assert rows == []
    assert [(item.sequence_id, item.reason) for item in exclusions] == [
        ("a", "inconsistent_v_j_locus")
    ]


def test_config_validation_catches_unknown_and_types(tmp_path):
    path = tmp_path / "x.toml"
    path.write_text('[input]\npath = "x.tsv"\n[clonotype]\ndefinition = "L6"\n')
    with pytest.raises(ValueError, match="definition"):
        load_config(path)
    path.write_text('[input]\npath = "x.tsv"\n[tree]\nenabled = "false"\n')
    with pytest.raises(ValueError, match="tree.enabled"):
        load_config(path)
    path.write_text('[input]\npath = "x.tsv"\n[clone]\nunknown = 2\n')
    with pytest.raises(ValueError, match="Unknown clone option"):
        load_config(path)


def test_airr_coordinate_extraction_counts_and_filter(tmp_path):
    path = tmp_path / "rearrangements.tsv"
    path.write_text(
        "sequence_id\tv_call\tj_call\tcdr3_aa\tsequence\tv_sequence_start\tj_sequence_end\treads\n"
        "a\tIGHV3-23*01\tIGHJ4*01\tAAAA\tNNACGTNN\t3\t6\t2\n"
        "b\tIGHV3-23*01\tIGHJ4*01\tAAAA\tNNACGTNN\t3\t6\t3\n"
        "c\tIGHV3-23*01\tIGHJ4*01\tAAAA\tNNACGANN\t3\t6\t1\n"
    )
    config = input_config(
        path=str(path), count_column="reads", minimum_exact_nt_count=2
    )
    rows, excluded, stats = read_airr(path, config)
    assert [r.id for r in rows] == ["a", "b"]
    assert [r.vdj_nt for r in rows] == ["ACGT", "ACGT"]
    assert sum(r.count for r in rows) == 5
    assert [(e.sequence_id, e.reason) for e in excluded] == [
        ("c", "below_minimum_exact_nt_count")
    ]
    assert stats["eligible_rows"] == 2


def test_zip_ignores_macos_metadata_entry(tmp_path):
    archive = tmp_path / "sample.tsv.zip"
    with zipfile.ZipFile(archive, "w") as handle:
        handle.writestr(
            "sample.tsv",
            "sequence_id\tv_call\tj_call\tcdr3_aa\ns1\tIGHV3-23*01\tIGHJ4*01\tAAAA\n",
        )
        handle.writestr("__MACOSX/._sample.tsv", "metadata")
    rows, exclusions, _ = read_airr(archive, input_config(path=str(archive)))
    assert [r.id for r in rows] == ["s1"]
    assert exclusions == []


def test_clonotype_representative_exists_without_tree_sequence(tmp_path):
    source = tmp_path / "minimal.tsv"
    source.write_text(
        "sequence_id\tv_call\tj_call\tcdr3_aa\na\tIGHV3-23*01\tIGHJ4*01\tAAAA\n"
    )
    output = tmp_path / "result"
    config = Config(
        input=input_config(path=str(source)), tree=TreeConfig(enabled=False)
    )
    run(config, source, output)
    with (output / "clonotypes.tsv").open() as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    assert row["representative_id"] == "a"
    assert row["tree_representative_id"] == ""


@pytest.mark.parametrize("source_format", ["tsv", "gz", "zip"])
def test_clone_tables_preserve_source_columns_and_definition_exclusions(
    tmp_path, source_format
):
    original_columns = [
        "custom_note",
        "sequence_id",
        "v_call",
        "j_call",
        "cdr3_aa",
        "sequence",
        "v_sequence_start",
        "j_sequence_end",
    ]
    rows = [
        {
            "custom_note": "A\tB",
            "sequence_id": "a",
            "v_call": "IGHV3-23*01",
            "j_call": "IGHJ4*01",
            "cdr3_aa": "AAAA",
            "sequence": "ACGT",
            "v_sequence_start": "1",
            "j_sequence_end": "4",
        },
        {
            "custom_note": "lower Case\nvalue",
            "sequence_id": "b",
            "v_call": "IGHV3-23*01",
            "j_call": "IGHJ4*01",
            "cdr3_aa": "AAAA",
            "sequence": "TGCA",
            "v_sequence_start": "",
            "j_sequence_end": "",
        },
        {
            "custom_note": "03",
            "sequence_id": "c",
            "v_call": "IGHV4-34*01",
            "j_call": "IGHJ4*01",
            "cdr3_aa": "CCCC",
            "sequence": "GGGG",
            "v_sequence_start": "1",
            "j_sequence_end": "4",
        },
        {
            "custom_note": "excluded",
            "sequence_id": "x",
            "v_call": "IGHV3-23*01",
            "j_call": "IGHJ4*01",
            "cdr3_aa": "*",
            "sequence": "ACGT",
            "v_sequence_start": "1",
            "j_sequence_end": "4",
        },
    ]
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(
        buffer, fieldnames=original_columns, delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)
    source = tmp_path / f"source.{source_format}"
    if source_format == "gz":
        with gzip.open(source, "wt", newline="") as handle:
            handle.write(buffer.getvalue())
    elif source_format == "zip":
        with zipfile.ZipFile(source, "w") as archive:
            archive.writestr("source.tsv", buffer.getvalue())
    else:
        source.write_text(buffer.getvalue())

    result = tmp_path / "result"
    manifest = run(
        Config(
            input=input_config(path=str(source)),
            clonotype=ClonotypeConfig(definition="L1"),
            tree=TreeConfig(enabled=False),
        ),
        source,
        result,
    )
    assert manifest["clone_tables"] == {
        "directory": "clones",
        "file_pattern": "{clone_id}.tsv",
        "file_count": 2,
        "row_count": 3,
        "unassigned_file": "unassigned.tsv",
        "unassigned_rows": 1,
        "source_columns": original_columns,
        "exported_columns": original_columns
        + ["input_row", "clone_id", "clonotype_id"],
        "source_column_renames": {},
        "appended_columns": ["input_row", "clone_id", "clonotype_id"],
    }
    with (result / "assignments.tsv").open() as handle:
        assignments = {
            row["sequence_id"]: row for row in csv.DictReader(handle, delimiter="\t")
        }
    assert assignments["b"]["clonotype_id"] == ""
    exported_ids = []
    for clone_file in sorted((result / "clones").glob("*.tsv")):
        with clone_file.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            assert reader.fieldnames == original_columns + [
                "input_row",
                "clone_id",
                "clonotype_id",
            ]
            for exported in reader:
                sid = exported["sequence_id"]
                exported_ids.append(sid)
                assert {key: exported[key] for key in original_columns} == next(
                    row for row in rows if row["sequence_id"] == sid
                )
                assert (
                    exported["clone_id"]
                    == clone_file.stem
                    == assignments[sid]["clone_id"]
                )
                assert exported["clonotype_id"] == assignments[sid]["clonotype_id"]
    assert sorted(exported_ids) == ["a", "b", "c"]
    with (result / "clones" / f"{assignments['a']['clone_id']}.tsv").open() as handle:
        assert [
            row["sequence_id"] for row in csv.DictReader(handle, delimiter="\t")
        ] == ["a", "b"]


def test_clone_export_handles_more_clones_than_open_file_limit(tmp_path):
    source = tmp_path / "many.tsv"
    with source.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["sequence_id", "extra"], delimiter="\t"
        )
        writer.writeheader()
        for round_ in range(2):
            for index in range(70):
                writer.writerow(
                    {"sequence_id": f"s{index}_{round_}", "extra": str(round_)}
                )
    clones = {
        f"s{index}_{round_}": f"C{index:06d}"
        for round_ in range(2)
        for index in range(70)
    }
    records = [InputRow(number, sid, sid, 1) for number, sid in enumerate(clones, 1)]
    source_fields, exported_fields, renames = write_clone_tables(
        source, tmp_path / "clones", records, clones, {}, max_open_files=3
    )
    assert source_fields == ["sequence_id", "extra"]
    assert exported_fields == [
        "sequence_id",
        "extra",
        "input_row",
        "clone_id",
        "clonotype_id",
    ]
    assert renames == {}
    assert len(list((tmp_path / "clones").glob("*.tsv"))) == 70
    with (tmp_path / "clones" / "C000069.tsv").open() as handle:
        exported = list(csv.DictReader(handle, delimiter="\t"))
    assert [row["sequence_id"] for row in exported] == ["s69_0", "s69_1"]
    assert [row["clonotype_id"] for row in exported] == ["", ""]


def test_source_assignment_column_is_retained_under_explicit_name(tmp_path):
    source = tmp_path / "collision.tsv"
    source.write_text(
        "sequence_id\tv_call\tj_call\tcdr3_aa\tclone_id\tinput_clone_id\tclonotype_id\n"
        "a\tIGHV3-23*01\tIGHJ4*01\tAAAA\told\toriginal\tprevious\n"
    )
    result = tmp_path / "result"
    manifest = run(
        Config(input=input_config(path=str(source)), tree=TreeConfig(enabled=False)),
        source,
        result,
    )
    renames = manifest["clone_tables"]["source_column_renames"]
    assert renames == {
        "clone_id": "input_clone_id_2",
        "clonotype_id": "input_clonotype_id",
    }
    clone = next((result / "clones").glob("*.tsv"))
    with clone.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert len(reader.fieldnames) == len(set(reader.fieldnames))
        row = next(reader)
    assert row["input_clone_id_2"] == "old"
    assert row["input_clone_id"] == "original"
    assert row["input_clonotype_id"] == "previous"
    assert row["clone_id"] == clone.stem
    assert row["clonotype_id"].startswith(clone.stem + "_T")


def test_alignment_and_tree_deterministic():
    sequences = {"root": "ACGT", "one": "ACGGT", "two": "ACT"}
    assert distance(sequences["root"], sequences["one"]) == 1
    edges = spanning_tree(sequences, "root", {"root": 3, "one": 2, "two": 1})
    assert len(edges) == 2
    assert {(e.parent, e.child) for e in edges} == {("root", "one"), ("root", "two")}
    assert newick(edges, "root").endswith("'root';\n")


def test_indels_do_not_distort_mst_distance_or_topology():
    sequences = {"root": "GT", "a": "GACT", "b": "GCT"}
    assert distance(sequences["a"], sequences["b"]) == 1
    aligned_a, aligned_b = pairwise_align(sequences["a"], sequences["b"])
    assert sum(x != y for x, y in zip(aligned_a, aligned_b)) == 1
    edges = spanning_tree(sequences, "root", {name: 1 for name in sequences})
    assert [(e.parent, e.child, e.distance) for e in edges] == [
        ("root", "b", 1),
        ("b", "a", 1),
    ]


def test_edit_distance_matches_independent_dynamic_programming():
    def reference_distance(a: str, b: str) -> int:
        costs = list(range(len(b) + 1))
        for i, left in enumerate(a, 1):
            updated = [i]
            for j, right in enumerate(b, 1):
                updated.append(
                    min(costs[j] + 1, updated[-1] + 1, costs[j - 1] + (left != right))
                )
            costs = updated
        return costs[-1]

    pairs = [
        ("", "ACGT"),
        ("GACT", "GCT"),
        ("ACGT" * 17, "ACGA" * 17),
        ("A" * 130 + "CGT", "A" * 65 + "CGT" + "A" * 65),
        ("ACGT" * 100, "ACGTT" * 80),
    ]
    for a, b in pairs:
        assert edit_distance(a, b) == reference_distance(a, b)
        assert edit_distance(b, a) == reference_distance(b, a)
        aligned_a, aligned_b = pairwise_align(a, b)
        assert sum(x != y for x, y in zip(aligned_a, aligned_b)) == edit_distance(a, b)


def test_real_airr_excerpt_end_to_end_all_definitions(tmp_path):
    source = Path(__file__).resolve().parents[1] / "data" / "example_airr.tsv"
    for method in ("L1", "L2", "L3", "L4", "L5"):
        base = Config(
            input=input_config(path=str(source)), tree=TreeConfig(top_clones=1)
        )
        config = replace(base, clonotype=replace(base.clonotype, definition=method))
        output = tmp_path / method
        manifest = run(config, source, output)
        assert manifest["clone_count"] > 0
        assert manifest["clonotype_count"] > 0
        with (output / "assignments.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert len(rows) == manifest["input_stats"]["input_rows"]
        clone_files = list((output / "clones").glob("C*.tsv"))
        assert len(clone_files) == manifest["clone_count"]
        exported_rows = 0
        for path in clone_files:
            with path.open() as handle:
                exported_rows += sum(1 for _ in csv.DictReader(handle, delimiter="\t"))
        assert exported_rows == manifest["input_stats"]["eligible_rows"]
        assert (
            sum(bool(r["clonotype_id"]) for r in rows)
            + sum(
                manifest["exclusion_reasons"].get(k, 0)
                for k in (
                    "missing_full_vdj_nt",
                    "incomplete_vdj",
                    "missing_imgt_allele",
                    "missing_imgt_anchors",
                    "junction_frame_not_confirmed",
                    "inconsistent_junction_cdr3",
                    "inconsistent_imgt_locus",
                    "unconfirmed_vdj_coverage",
                    "ambiguous_imgt_allele",
                    "missing_d_allele",
                )
            )
            == manifest["input_stats"]["eligible_rows"]
        )
        assert (output / "manifest.json").is_file()
        assert (
            json.loads((output / "manifest.json").read_text())["config"]["clonotype"][
                "definition"
            ]
            == method
        )
        with pytest.raises(FileExistsError):
            run(config, source, output)


def test_vdj_extraction_distinguishes_imgt_and_airr_orientation(tmp_path):
    source = tmp_path / "strands.tsv"
    source.write_text(
        "sequence_id\tv_call\tj_call\tcdr3_aa\tsequence\trev_comp\t"
        "v_sequence_start\tj_sequence_end\tsequence_alignment\tinsertions\n"
        "forward\tIGHV3-23*01\tIGHJ4*01\tAAAA\tAACCTG\tF\t2\t5\tA.CCT\t\n"
        "reverse\tIGHV3-23*01\tIGHJ4*01\tAAAA\tCAGGTT\tT\t2\t5\tA.CCT\tcorrected\n"
    )
    airr, _, _ = read_airr(source, input_config(source="airr"))
    assert [s.vdj_nt for s in airr] == ["ACCT", "ACCT"]
    imgt, _, _ = read_airr(source, input_config(source="imgt"))
    assert [s.vdj_nt for s in imgt] == ["ACCT", "ACCT"]
    assert imgt[-1].coordinate_nt == ""


def test_per_definition_settings_are_loaded_from_toml(tmp_path):
    settings = tmp_path / "analysis.toml"
    settings.write_text(
        '[input]\npath = "x.tsv"\n[clonotype]\ndefinition = "L5"\n'
        "[clonotype.l4]\nsimilarity_threshold = 0.84\n[clonotype.l5]\nsimilarity_threshold = 0.91\n"
        '[root]\nmethod = "highest_v_identity"\n'
    )
    config = load_config(settings)
    assert config.clonotype.threshold == 0.91
    assert config.clonotype.metric == "hamming"
    assert config.clonotype.l4.similarity_threshold == 0.84
    assert config.root_method == "highest_v_identity"


def test_default_filter_uses_starter_abundance_and_keeps_alternative_calls(tmp_path):
    source = tmp_path / "starter.tsv"
    source.write_text(
        "sequence_id\tv_call\tj_call\tcdr3_aa\tsequence_alignment\tj_sequence_alignment\n"
        + "".join(
            f"keep{i}\tIGHV3-23*01, IGHV3-30*01\tIGHJ4*01\tAAAX\tACGT\tGG\n"
            for i in range(4)
        )
        + "singleton\tIGHV3-23*01\tIGHJ4*01\tAAAA\tACGA\tGG\n"
        + "unknown\tIGHV3-23*01\tIGHJ4*01\tAAAA\tANGT\tGG\n"
    )
    rows, excluded, _ = read_airr(source, InputConfig())
    assert [row.id for row in rows] == [f"keep{i}" for i in range(4)]
    assert all(
        row.v_gene == "IGHV3-23" and len(row.v_call_candidates) == 2 for row in rows
    )
    assert {item.sequence_id: item.reason for item in excluded} == {
        "singleton": "below_minimum_exact_nt_count",
        "unknown": "unknown_base_in_alignment",
    }


def test_audit_preserves_every_row_even_if_no_clonotypes_qualify(tmp_path):
    source = tmp_path / "mixed.tsv"
    source.write_text(
        "sequence_id\tv_call\tj_call\tcdr3_aa\tsequence_alignment\n"
        "same\tIGHV3-23*01\tIGHJ4*01\tAAAA\tACGT\n"
        "same\tIGHV3-23*01\tIGHJ4*01\tAAAA\tACGT\n"
        "\tIGHV3-23*01\tIGHJ4*01\tAAAA\tACGT\n"
        "unknown\tIGHV3-23*01\tIGHJ4*01\tAAAA\tACGN\n"
        "bad\tIGHV3-23*01\tIGHJ4*01\tAAAA\tACGT\tlater\n"
    )
    dest = tmp_path / "audit"
    manifest = run(
        Config(
            input=input_config(path=str(source)),
            clonotype=replace(Config().clonotype, definition="L2"),
        ),
        source,
        dest,
    )
    assert manifest["clone_count"] == 1
    assert manifest["clonotype_count"] == 0
    with (dest / "assignments.tsv").open() as file:
        assignments = list(csv.DictReader(file, delimiter="\t"))
    assert [int(row["input_row"]) for row in assignments] == [1, 2, 3, 4, 5]
    assert [row["id_status"] for row in assignments[:3]] == [
        "original",
        "duplicate",
        "missing",
    ]
    assert [row["stopped_at"] for row in assignments] == ["clonotypes"] * 3 + [
        "quality",
        "input",
    ]
    with (dest / "unassigned.tsv").open() as file:
        unassigned = list(csv.DictReader(file, delimiter="\t"))
    assert [row["input_row"] for row in unassigned] == ["4", "5"]
    assert json.loads(unassigned[1]["source_fields_json"])[-1] == "later"
    assert all(not row["clone_id"] for row in unassigned)
    with next((dest / "clones").glob("*.tsv")).open() as file:
        cloned = list(csv.DictReader(file, delimiter="\t"))
    assert [row["sequence_id"] for row in cloned] == ["same", "same", ""]
    assert (
        "The nucleotide alignment contains an unknown base"
        in (dest / "run_report.md").read_text()
    )
    assert sum(stage["rows_excluded"] for stage in manifest["trace"]["stages"]) == 5


def test_official_imgt_archive_layouts_and_prefixed_csv(tmp_path):
    import tarfile

    table = (
        b"Seq_ID,imgt_airr_v_call,imgt_airr_j_call,imgt_airr_cdr3_aa,imgt_airr_sequence_alignment\n"
        b"s1,IGHV3-23*01,IGHJ4*01,AAAA,A.CGT\n"
    )
    zip_path = tmp_path / "imgt.zip"
    with zipfile.ZipFile(zip_path, "w") as archive:
        archive.writestr("nested/data.csv", table)
        archive.writestr("nested/Parameters.txt", "version and settings")
    tar_path = tmp_path / "imgt.txz"
    with tarfile.open(tar_path, "w:xz") as archive:
        for name, content in (
            ("vquest/data.csv", table),
            ("vquest/11_Parameters.txt", b"params"),
        ):
            info = tarfile.TarInfo(name)
            info.size = len(content)
            archive.addfile(info, io.BytesIO(content))
    for path in (zip_path, tar_path):
        rows, exclusions, _ = read_airr(path, input_config())
        assert exclusions == []
        assert [(row.id, row.vdj_source, row.vdj_nt) for row in rows] == [
            ("s1", "imgt_alignment", "ACGT")
        ]


def test_tree_root_uses_annotated_germline_and_logs_partial_coverage(tmp_path):
    from clonodefs.config import CloneConfig

    fields = [
        "sequence_id",
        "v_call",
        "d_call",
        "j_call",
        "cdr3_aa",
        "sequence_alignment",
        "complete_vdj",
        "v_identity",
        "j_identity",
        "d_identity",
        "v_germline_alignment",
        "d_germline_alignment",
        "j_germline_alignment",
        "np1",
        "np2",
    ]
    source = tmp_path / "tree.tsv"
    with source.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(fields)
        writer.writerows(
            [
                (
                    "a",
                    "IGHV3-23*01",
                    "IGHD2-2*01",
                    "IGHJ4*01",
                    "AAAA",
                    "AACCGGTT",
                    "T",
                    90,
                    90,
                    90,
                    "AA",
                    "C",
                    "TT",
                    "C",
                    "GG",
                ),
                (
                    "b",
                    "IGHV3-23*01",
                    "IGHD2-2*01",
                    "IGHJ4*01",
                    "AAAC",
                    "CACCGGTT",
                    "T",
                    99,
                    99,
                    99,
                    "TA",
                    "C",
                    "TT",
                    "C",
                    "GG",
                ),
                (
                    "c",
                    "IGHV3-23*01",
                    "IGHD2-2*01",
                    "IGHJ4*01",
                    "AAAD",
                    "CCGGTT",
                    "F",
                    100,
                    100,
                    100,
                    "",
                    "",
                    "",
                    "",
                    "",
                ),
            ]
        )
    out = tmp_path / "out"
    manifest = run(
        Config(
            input=input_config(path=str(source), source="imgt"),
            clone=CloneConfig(cdr3_similarity_threshold=0.70, refine=False),
            tree=TreeConfig(alignment="pairwise", distance_metric="levenshtein"),
        ),
        source,
        out,
    )
    tree = manifest["trees"][0]
    assert tree["root_type"] == "inferred_germline"
    assert tree["root_representative_id"] == "b"
    assert tree["root_sequence_source"] == "germline_segments_with_annotated_junction"
    assert tree["clonotypes_in_tree"] == 2
    assert tree["nodes"] == 3
    assert tree["clonotype_decisions"] == {"missing_tree_sequence": 1, "written": 2}
    assert "TACCGGTT" in next((out / "trees").glob("*_edge_alignments.tsv")).read_text()


def test_unavailable_muscle_preserves_completed_assignments(tmp_path):
    from clonodefs.config import RootConfig

    source = tmp_path / "input.tsv"
    source.write_text(
        "sequence_id\tv_call\tj_call\tcdr3_aa\tsequence_alignment\tcomplete_vdj\n"
        "a\tIGHV3-23*01\tIGHJ4*01\tAAAA\tACGT\tT\n"
    )
    config = Config(
        input=input_config(path=str(source), source="imgt"),
        root=RootConfig(method="most_abundant_clonotype"),
        tree=TreeConfig(muscle_executable=str(tmp_path / "missing")),
    )
    out = tmp_path / "result"
    manifest = run(config, source, out)
    assert manifest["clonotype_count"] == 1
    assert manifest["trees"][0]["status"] == "missing_alignment_tool"
    assert "MUSCLE was unavailable" in (out / "run_report.md").read_text()


def test_default_clone_path_allows_l4_but_not_l5_to_join_different_lengths(tmp_path):
    source = tmp_path / "ighj6.tsv"
    source.write_text(
        "sequence_id\tv_call\tj_call\tcdr3_aa\n"
        "a\tIGHV3-23*01\tIGHJ6*01\tAAAAA\n"
        "b\tIGHV3-23*01\tIGHJ6*01\tAAAA\n"
    )
    config = Config(
        input=input_config(path=str(source)), tree=TreeConfig(enabled=False)
    )
    for level, number in (("L4", 1), ("L5", 2)):
        manifest = run(
            replace(config, clonotype=replace(config.clonotype, definition=level)),
            source,
            tmp_path / level,
        )
        assert manifest["clone_count"] == 1
        assert manifest["clonotype_count"] == number
