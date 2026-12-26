"""Exercise manuscript revision, observation drift and agent admission on synthetic inputs only."""

import argparse
import json
from pathlib import Path

import biomount as bm
from biomount import report_review

HERE = Path(__file__).resolve().parent


def run(destination):
    root = Path(destination).absolute()
    root.mkdir(mode=0o700, parents=True, exist_ok=False)
    draft, approved, edited = (root / name for name in ("draft", "approved", "edited"))
    first, prior = bm.review_report(HERE / "paper.md", [HERE / "before.csv"], out=draft)
    assert not first["summary"]["accepted"]
    # Every field rule in this fixed fixture has been checked by the example author.
    _, parent = report_review.update(draft, out=approved, expect=prior, confirm_all=True)
    result, pin = report_review.update(
        approved, [HERE / "after.csv"], revise=HERE / "revision.md", out=edited, expect=parent
    )
    assert report_review.verify(edited, expect=pin, parent=approved) == result
    agent = bm.open_review(edited, expect=pin)
    page = agent.review_report()
    assert agent.explain_change("S0001")["statement"]["event"] == "now_false"
    assert agent.verify_claim("S0002")["statement"]["state"] == "falsified"
    assert agent.monitor_study()["removed_checks"][0]["id"] == "R0006"
    assert agent.find_evidence_gaps()["total"] == 4
    for item in page["statements"]:
        receipt = agent.accept_evidence(item["id"], pin, item["span_sha256"])
        assert receipt["accepted"] == (item["id"] == "S0003")
        print(item["id"], item["state"], item["coverage"], "eligible" if receipt["accepted"] else "withhold")
    pins = {"draft": prior, "approved": parent, "edited": pin}
    (root / "pins.json").write_text(json.dumps(pins, indent=2) + "\n", encoding="utf-8")
    print("Open", edited / "review.html")
    print("Review SHA-256", pin)
    return pins


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="a fresh directory")
    run(parser.parse_args().out)
