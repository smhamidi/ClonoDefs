import json
from collections import defaultdict
from dataclasses import replace
from pathlib import Path

from clonodefs.config import CloneConfig, ClonotypeConfig
from clonodefs.grouping import assign_clones, assign_clonotypes
from clonodefs.model import Sequence
from clonodefs.similarity import all_pairs_partition, similarity
from clonodefs.tree import choose_representatives


def seq(
    sid: str,
    cdr3: str = "AAAAA",
    *,
    v: str = "IGHV3-23*01",
    d: str = "IGHD2-2*01",
    j: str = "IGHJ4*01",
    vdj: str = "ACGT",
    junction: str = "CAAAAAW",
    frame: bool = True,
) -> Sequence:
    v_gene = v.split("*")[0]
    return Sequence(
        sid,
        1,
        v,
        d,
        j,
        v_gene,
        j.split("*")[0],
        v_gene.split("-")[0],
        j.split("*")[0],
        cdr3,
        junction,
        frame,
        True,
        vdj,
        vdj,
        98.0,
    )


def groups(method: str, sequences: list[Sequence], threshold: float = 0.8):
    clones = {s.id: "C000001" for s in sequences}
    assigned, exclusions = assign_clonotypes(
        sequences,
        clones,
        ClonotypeConfig(definition=method, similarity_threshold=threshold),
    )
    return assigned, exclusions


def test_l1_full_vdj_nucleotide_only():
    a = seq("a", vdj="ACGT")
    b = seq("b", vdj="ACGT")
    c = seq("c", vdj="ACGA")
    assignment, excluded = groups("L1", [a, b, c])
    assert assignment["a"] == assignment["b"] != assignment["c"]
    assert excluded == []
    assert [x.sequence_id for x in groups("L1", [replace(c, vdj_nt="")])[1]] == ["c"]


def test_l2_alleles_cdr3_anchors_and_frame():
    a = seq("a")
    b = seq("b", vdj="GGGG")
    different_d = seq("d", d="IGHD2-2*02")
    different_v = seq("v", v="IGHV3-23*02")
    different_j = seq("j", j="IGHJ4*02")
    invalid_anchor = seq("x", junction="AAAAAW")
    out_frame = seq("f", frame=False)
    assignment, excluded = groups(
        "L2", [a, b, different_d, different_v, different_j, invalid_anchor, out_frame]
    )
    assert assignment["a"] == assignment["b"]
    assert len({assignment[x] for x in ("a", "d", "v", "j")}) == 4
    assert {x.sequence_id for x in excluded} == {"x", "f"}


def test_l2_rejects_ambiguous_allele_and_absent_d_call():
    ambiguous = replace(seq("a"), v_call_candidates=("IGHV3-23*01", "IGHV3-23*02"))
    light = seq("l", v="IGKV1-5*01", d="", j="IGKJ1*01")
    assigned, excluded = groups("L2", [ambiguous, light])
    assert assigned == {}
    assert {(item.sequence_id, item.reason) for item in excluded} == {
        ("a", "ambiguous_imgt_allele"),
        ("l", "missing_d_allele"),
    }
    assert set(groups("L3", [ambiguous, light])[0]) == {"a", "l"}


def test_l3_matches_original_bdive_grouping_within_a_clone():
    # Starter two_level_clonal_info.py groups rows by exact CDR3 inside each clone.
    a = seq("a", "AAAAA")
    b = seq("b", "AAAAA", v="IGHV3-30*02")
    c = seq("c", "AAAAT")
    assigned, _ = groups("L3", [a, b, c])
    assert assigned["a"] == assigned["b"] != assigned["c"]
    # Assignment is always clone-scoped, even for identical CDR3s.
    split, _ = assign_clonotypes([a, b], {"a": "C1", "b": "C2"}, ClonotypeConfig())
    assert split["a"] != split["b"]


def test_l3_matches_starter_generated_golden_partition_for_fixed_clones():
    fixture = json.loads(
        (Path(__file__).parent / "fixtures" / "bdive_l3_reference.json").read_text()
    )
    rows = [
        seq(item["id"], item["cdr3"], v=item["v"], j=item["j"])
        for item in fixture["records"]
    ]
    clones = {item["id"]: item["clone"] for item in fixture["records"]}
    assigned, excluded = assign_clonotypes(
        rows, clones, ClonotypeConfig(definition="L3")
    )
    assert excluded == []
    by_type = defaultdict(list)
    for sid, clonotype in assigned.items():
        by_type[clonotype].append(sid)
    actual = defaultdict(list)
    for clonotype, members in by_type.items():
        actual[clonotype.split("_T")[0]].append(sorted(members))
    assert {clone: sorted(groups) for clone, groups in actual.items()} == {
        clone: sorted(groups) for clone, groups in fixture["expected_groups"].items()
    }


def test_l4_accepts_length_change_l5_rejects_it():
    a = seq("a", "AAAAA")
    b = seq("b", "AAAA")
    assert groups("L4", [a, b])[0]["a"] == groups("L4", [a, b])[0]["b"]
    assert groups("L5", [a, b])[0]["a"] != groups("L5", [a, b])[0]["b"]
    hamming, _ = assign_clonotypes(
        [a, b],
        {"a": "C1", "b": "C1"},
        ClonotypeConfig(definition="L4", similarity_metric="hamming"),
    )
    assert hamming["a"] != hamming["b"]


def test_l5_boundary_and_gene_requirement():
    a = seq("a", "AAAAA")
    b = seq("b", "AAAAT")
    c = seq("c", "AAAAT", v="IGHV3-30*01")
    assignment, _ = groups("L5", [a, b, c], threshold=0.8)
    assert assignment["a"] == assignment["b"] != assignment["c"]
    assert (
        groups("L5", [a, b], threshold=0.81)[0]["a"]
        != groups("L5", [a, b], threshold=0.81)[0]["b"]
    )


def test_all_pairs_partition_prevents_nontransitive_similarity_groups():
    # AAAA ~ AAAB ~ AABB at 0.75; AAAA and AABB have 0.5 identity.
    parts = all_pairs_partition({"AAAA", "AAAB", "AABB"}, 0.75, "hamming")
    assert parts == [["AAAA", "AAAB"], ["AABB"]]
    assert similarity("AAAA", "AABB", "hamming") == 0.5


def test_similarity_membership_is_independent_of_abundance():
    rows = [seq("a", "AAAA"), seq("b", "AAAB"), seq("c", "AABB")]
    reweighted = [
        replace(rows[0], count=1),
        replace(rows[1], count=2),
        replace(rows[2], count=100),
    ]

    def partition(assignment):
        return {
            frozenset(sid for sid, group in assignment.items() if group == value)
            for value in assignment.values()
        }

    clone_config = CloneConfig(
        cdr3_similarity_threshold=0.75,
        similarity_metric="hamming",
        algorithm="all_pairs",
    )
    assert partition(assign_clones(rows, clone_config)) == partition(
        assign_clones(reweighted, clone_config)
    )
    fixed_clone = {s.id: "C1" for s in rows}
    for level in ("L4", "L5"):
        config = ClonotypeConfig(
            definition=level, similarity_threshold=0.75, similarity_metric="hamming"
        )
        assert partition(assign_clonotypes(rows, fixed_clone, config)[0]) == partition(
            assign_clonotypes(reweighted, fixed_clone, config)[0]
        )


def test_general_and_tree_representatives_have_distinct_purposes():
    a = replace(seq("a", "AAAA"), count=10, tree_nt="")
    b = replace(seq("b", "AAAB"), count=8, tree_nt="ACGT")
    membership = {"a": "C1_T0001", "b": "C1_T0001"}
    assert choose_representatives([a, b], membership)["C1_T0001"].id == "a"
    assert (
        choose_representatives([a, b], membership, require_tree_nt=True)["C1_T0001"].id
        == "b"
    )


def test_clone_partition_enforces_v_j_and_pairwise_threshold():
    a = seq("a", "AAAA")
    b = seq("b", "AAAB")
    c = seq("c", "AABB")
    d = seq("d", "AAAA", v="IGHV4-30*01")
    assigned = assign_clones(
        [a, b, c, d],
        CloneConfig(
            cdr3_similarity_threshold=0.75,
            similarity_metric="hamming",
            algorithm="all_pairs",
        ),
    )
    assert assigned["a"] == assigned["b"]
    assert assigned["a"] != assigned["c"]
    assert assigned["a"] != assigned["d"]


def test_assignment_does_not_depend_on_airr_row_order():
    rows = [
        seq("z", "AAAA"),
        seq("b", "AAAB"),
        seq("a", "AABB"),
        seq("c", "AAAA", v="IGHV4-30*01"),
    ]
    config = CloneConfig(
        cdr3_similarity_threshold=0.75,
        similarity_metric="hamming",
        algorithm="all_pairs",
    )
    assert assign_clones(rows, config) == assign_clones(list(reversed(rows)), config)
    clones = assign_clones(rows, config)
    assert (
        assign_clonotypes(rows, clones, ClonotypeConfig(definition="L3"))[0]
        == assign_clonotypes(
            list(reversed(rows)), clones, ClonotypeConfig(definition="L3")
        )[0]
    )


def test_l1_strict_coverage_and_compatible_alternatives():
    from clonodefs.config import L1Config
    from clonodefs.grouping import definition_evidence

    strict = ClonotypeConfig(definition="L1", l1=L1Config(coverage="require_confirmed"))
    assert definition_evidence(seq("unknown"), strict)[1] == "unconfirmed_vdj_coverage"
    partial = replace(seq("partial"), complete_vdj=False)
    assert (
        definition_evidence(partial, ClonotypeConfig(definition="L1"))[1]
        == "incomplete_vdj"
    )
    assert definition_evidence(replace(partial, complete_vdj=True), strict) == (
        ("ACGT",),
        "",
    )


def test_l2_checks_the_annotated_cdr3_and_all_d_segments():
    from clonodefs.grouping import definition_evidence

    config = ClonotypeConfig(definition="L2")
    inconsistent = seq("bad", junction="CAAAACW")
    assert definition_evidence(inconsistent, config)[1] == "inconsistent_junction_cdr3"
    a = replace(seq("a"), additional_d_calls=(("IGHD4-4*01",),))
    b = replace(seq("b"), additional_d_calls=(("IGHD5-5*01",),))
    assert definition_evidence(a, config)[0] != definition_evidence(b, config)[0]


def test_levenshtein_threshold_includes_an_exact_decimal_boundary():
    assert all_pairs_partition(
        {"A" * 100, "A" * 93 + "C" * 7}, 0.93, "levenshtein"
    ) == [["A" * 100, "A" * 93 + "C" * 7]]


def test_bdive_defaults_group_by_gene_and_use_each_cdr3_length():
    rows = [
        seq("short", "AAAA"),
        seq("long", "AAAAA"),
        seq("other_gene", "AAAA", v="IGHV3-30*01"),
    ]
    assert len(set(assign_clones(rows, CloneConfig()).values())) == 3
    j6 = [replace(s, j_gene="IGHJ6", j_allele="IGHJ6*01") for s in rows[:2]]
    assert len(set(assign_clones(j6, CloneConfig()).values())) == 1
    assert (
        len(set(assign_clones(j6, CloneConfig(ighj6_length_tolerance=0)).values())) == 2
    )


def test_partition_labels_bound_clones():
    a = replace(seq("a"), partition="subject1")
    b = replace(a, id="b", partition="subject2")
    assert len(set(assign_clones([a, b], CloneConfig()).values())) == 2


def test_alignment_similarity_uses_the_number_of_alignment_columns():
    a, b = "ACG", "CGA"
    assert similarity(a, b, "alignment") == similarity(b, a, "alignment") == 0.5
    assert similarity(a, b, "levenshtein") == 1 / 3
    assert similarity(a, b, "hamming") == 0
