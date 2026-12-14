"""Release-time simulation using tiny fabricated records, without downloading any archives."""

import gzip
import hashlib

import pytest

from benchmarks import fragility_backtest as study


def observation(vid, label="Benign", stars=1):
    return [{"variation_id": vid, "classification": label, "review_stars": stars}]


def release(day, **observations):
    return day, observations, len(observations), "fixture"


def test_predictions_are_unchanged_by_next_release_and_future_absences():
    history = [
        release("2019-11-10", a=observation(1), b=observation(2), c=observation(3, stars=3)),
        release("2019-12-05", a=observation(1, stars=2), b=observation(2), c=observation(3, stars=3)),
        release("2020-01-02", a=observation(1, stars=2), b=observation(2, "Likely benign"), c=observation(3)),
    ]
    first = release("2020-01-05", a=observation(1), b=observation(2, "Likely benign"), c=observation(3))
    second = release("2020-01-05", a=observation(1, "Pathogenic"), b=[], c=observation(3))
    end = release("2020-03-07", a=observation(1), b=observation(2), c=observation(3))
    a, folds_a = study.backtest([*history, first, end], "2020-01-01")
    b, folds_b = study.backtest([*history, second, end], "2020-01-01")
    assert a["interval_days_min_max"] == [3, 62]
    assert a["calendar_months"] == 4
    assert a["training_before_first_forecast"] == dict(n=6, either=3, classification=1, review=2)
    assert folds_a[0]["predictions_sha256"] == folds_b[0]["predictions_sha256"]
    assert folds_a[1]["predictions_sha256"] != folds_b[1]["predictions_sha256"]
    assert folds_a[0]["either"]["pooled"]["expected"] == 1.5
    assert folds_b[0]["either"]["pooled"]["expected"] == 1.0
    assert b["test"]["counts"]["censored_missing"] == 1
    assert b["test"]["counts"]["origin_missing"] == 1
    assert b["test"]["counts"]["comparable"] == 4  # no bridge over a missing release


def test_regularization_uses_only_prior_pairs_and_different_ids_are_censored():
    rates = study.Rates()
    initial = study.observation(observation(1))
    assert rates.forecast(initial) is None
    changed = study.observation(observation(1, "Likely benign", 3))
    rates.update(initial, study.changes(initial, changed))
    rates.update(changed, study.changes(changed, changed))
    seen = rates.forecast(initial)["classification"]
    assert seen["pooled"] == 0.5
    assert seen["review"] == seen["classification_review"] == (1 + 50 * 0.5) / 51
    unseen = study.observation(observation(4, "Uncertain significance"))
    assert rates.forecast(unseen)["classification"]["classification_review"] == 0.5
    assert study.changes(initial, study.observation(observation(2))) == "different_variation_id"
    assert study.observation(observation(None)) == "no_variation_id"
    assert study.observation(observation(1) * 2) == "ambiguous"
    assert study.observation(observation(1, "unrecognized")) == "unmapped"
    assert study.observation(observation(1, stars=None)) == "unmapped"


def test_no_cross_release_concordance_and_half_credit_for_ties():
    tied = study.metric({0.1: {False: 2, True: 1}, 0.8: {False: 1, True: 2}})
    assert tied["pairs"] == 9
    assert tied["concordance"] == 6
    assert tied["error"] == pytest.approx(1.55)
    history = [
        release("2019-11-01", a=observation(1)),
        release("2019-12-01", a=observation(1)),
        release("2020-01-01", a=observation(1, "Pathogenic")),
        release("2020-03-01", a=observation(1, "Pathogenic")),
    ]
    report, _ = study.backtest(history, "2019-12-01")
    result = report["test"]["outcomes"]["classification"]
    assert result["events"] == 1 and result["case_control_pairs"] == 0
    assert result["models"]["review"]["within_release_c"] is None
    assert result["models"]["pooled"]["brier"] == pytest.approx(0.625)
    with pytest.raises(ValueError, match="increasing"):
        study.backtest(history[::-1], "2019-12-01")
    with pytest.raises(ValueError, match="fixed set"):
        study.backtest([*history, release("2020-04-01", b=[])], "2019-12-01")


def test_anchor_selection_depends_on_identity_not_label_or_availability(tmp_path):
    header = "#AlleleID\tAssembly\tVariationID\tGeneSymbol\tClinicalSignificance\n"
    body = ["1\tGRCh38\t11\tAAA\t-\n", "2\tGRCh38\t12\tBBB\tBenign\n",
            "3\tGRCh38\t13\tTP53\tBenign\n", "4\tGRCh38\t14\tDDD\tBenign\n",
            "5\tGRCh38\t15\tEEE\tBenign\n", "6\tGRCh38\t15\tFFF\tBenign\n",
            "7\tGRCh38\t17\tGGG;HHH\tBenign\n", "1\tGRCh37\t11\tAAA\t-\n"]
    path = tmp_path / "input.gz"
    for lines in (body, [line.replace("Benign", "invalid") for line in reversed(body)]):
        data = gzip.compress((header + "".join(lines)).encode())
        path.write_bytes(data)
        meta = {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}
        chosen, selection = study.sample(path, meta, {4}, size=2)
        assert chosen == [1, 2] and selection["eligible"] == 2
    with pytest.raises(ValueError, match="digest mismatch"):
        study.sample(path, {**meta, "sha256": "0" * 64}, {4}, size=2)
