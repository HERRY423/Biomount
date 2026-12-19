"""Notice and article roles in the separate Watch shared-PMID review."""

from hashlib import sha256
import pytest
from benchmarks.bioclaimbench import notice_identity as ni


def test_post_hoc_queue_distinguishes_rows_from_relationships():
    rows, info = ni.audit()
    assert info["watch_rows"] == len(rows) == 1342
    assert (info["two_distinct_dois"], info["ordered_pairs"], info["largest_group"]) == (454, 183, 254)
    assert (info["searched_dois"], info["unique_matches"], info["article_and_notice_unique"]) == (
        353,
        189,
        27,
    )
    assert info["reciprocal_role"] == dict(notice=5, article=10, unresolved=1327)
    assert info["notice_ids"] == [2694, 3712, 40097, 57425, 72205]
    assert sum(1 / row["pair_rows"] for row in rows if row["pair_rows"]) == pytest.approx(183)
    assert (
        info["tsv_sha256"]
        == sha256(ni.tsv(rows)).hexdigest()
        == ("d4999c34f8c7b049164f68eb58495b7ec9fccbd2fabea498ba74a6032e3196b5")
    )
    found = ni.lookup(rows, {25644821})
    assert found == ni.lookup(rows, {41730980}) == ni.lookup(rows, {25644821, 41730980})
    (row,) = found
    assert row["watch_id"] == 72205 and row["reciprocal_role"] == "notice"
    assert row["notice_pmid"] == row["shared_pmid"] != row["article_pmid"]
    assert row["article_doi"] == "10.1038/srep08209"


def test_reciprocity_only_on_two_distinct_ids_and_exact_dois():
    records = {"15": {"relations": [["Retraction in", 16]]}, "16": {"relations": []}}
    assert ni.role(16, 15, 16, records) == "unresolved"
    records["16"]["relations"].append(["Retraction of", 15])
    assert ni.role(16, 15, 16, records) == "notice"
    assert ni.role(15, 15, 16, records) == "article"
    for ids in ((16, 16, 16), (16, None, 16), (16, 15, None), (17, 15, 16), (15, 16, 15)):
        assert ni.role(*ids, records) == "unresolved"
    assert ni.unique([15, 16]) is None


def test_search_never_equates_free_text_search_result_with_a_doi_match():
    rows = {"123": dict(article="10.1234/a", notice="10.1234/z", pmid=43)}
    q = dict(request=["10.1234/a", "10.1234/z"], results=["42", "43"])
    results = dict(queries=[q], records={"42": {"dois": ["10.1234/a"]}, "43": {"dois": ["10.1234/zz"]}})
    assert ni.doi_index(rows, results) == {"10.1234/a": [42], "10.1234/z": []}
    with pytest.raises(ValueError, match="incomplete"):
        ni.doi_index(rows, dict(results, queries=[]))
    q["results"].append("42")
    with pytest.raises(ValueError, match="repeated"):
        ni.doi_index(rows, results)
