"""Cross-check the full public exercise with a VCF and HGNC join independent of session resolution."""

from collections import Counter

import biomount as bm
from benchmarks.bioclaimbench import panel
from examples.discovery import panel as exercise


def test_transition_matrix_matches_frozen_alleles(tmp_path):
    def state(label):
        if label and label.startswith("Conflicting "):
            return "conflicted"
        if label in {"Pathogenic", "Pathogenic/Likely pathogenic", "Likely pathogenic"}:
            return "supported"
        if label in {"Benign", "Benign/Likely benign", "Likely benign"}:
            return "falsified"
        return "undetermined"

    results = exercise.run(tmp_path)
    reference = panel.reference()
    review = bm.open_session(tmp_path / "biomount.lock", expect_lock=results["lock_sha256"])
    assert reference.keys() == review.rows.keys()
    assert len(reference) == results["later_rows"] == 1059
    assert results["earlier_rows"] == sum(r["old"] is not None for r in reference.values()) == 799
    transitions = Counter()
    for name, record in reference.items():
        row = review.rows[name]
        pair = review.facts[row["root"]]
        expected = (state(record["old"]), state(record["new"]))
        assert (row["baseline"], row["current"]) == expected
        transitions[expected] += 1
        for index, side in enumerate(("baseline", "current")):
            observation, = pair[side]["observations"]
            assert observation.get("line") == record["lines"][index]
            assert observation["actual"] == record[("old", "new")[index]]
    for (old, new), count in transitions.items():
        assert results["matrix"][old][new] == count
    assert results["events"] == dict(now_supported=55, conflicted=111, now_false=1,
                                     now_falsified=140, lost_evidence=31)
    assert results["new_support_without_earlier_row"] == 8
