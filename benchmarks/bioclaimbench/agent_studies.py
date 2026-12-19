"""Regrade the two local agent studies or export their inputs. Never runs a model or a live service."""

import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
ARCHIVE = ROOT / "agent-data.zip"
ARCHIVE_SHA256 = "cc3d5a67f61964f527e172c2a94c7ddf0dcfcf23a71c2b85cd482910853eaaa5"
PROGRAMS = (
    "agent/judge/regrade.py",
    "agent/solver/prompts.py",
    "agent/solver/run_local.py",
    "link-agent/judge/score.py",
    "link-agent/judge/select_panel.py",
    "link-agent/solver/infer.py",
    "link-agent/tools/bridge.py",
    "link-agent/tools/fetch_records.py",
    "link-agent/tools/replay_biomcp.py",
)
STUDIES = {
    "agent": ("judge/regrade.py", ("bulk", "select"), 80),
    "link-agent": ("judge/score.py", ("article", "paired"), 320),
}
# Only the pinned data below can be unpacked. The Python sources stay separately reviewable.
DATA = {
    "agent/plan.json",
    "agent/smoke.json",
    "agent/judge/keys.json",
    "agent/judge/screen-summaries.json",
    "agent/solver/cases.jsonl",
    "agent/solver/panel/cohort.vcf",
    "agent/solver/panel/deseq2.tsv",
    "agent/solver/panel/paper.bib",
    "agent/solver/panel/screens.json",
    "link-agent/judge/answers.json",
    "link-agent/judge/pubmed-2026-09.json.gz",
    "link-agent/solver/article.jsonl",
    "link-agent/solver/paired.jsonl",
    *(
        "link-agent/protocol/" + name
        for name in (
            "biomcp-LICENSE",
            "coverage.json",
            "design.json",
            "frozen.sha256",
            "metadata-timing.json",
            "metadata.json",
            "model-plan.json",
            "pmids.json",
            "screen-timing.json",
            "screens.json",
            "services.json",
        )
    ),
    *(name + "/score.json" for name in STUDIES),
    *(
        f"{name}/traces/{arm}-{i}.jsonl"
        for name, (_, arms, _) in STUDIES.items()
        for arm in arms
        for i in range(2)
    ),
}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def export(dest):
    """Unpack into a new directory. Only each solver/ subtree should go to a model."""
    raw = ARCHIVE.read_bytes()
    require(sha256(raw).hexdigest() == ARCHIVE_SHA256, "changed agent data archive")
    with ZipFile(BytesIO(raw)) as bundle:
        names = DATA | {"programs.json"}
        require(
            len(bundle.namelist()) == len(names) and set(bundle.namelist()) == names, "wrong archive members"
        )
        require(sum(i.file_size for i in bundle.infolist()) <= 16 << 20, "oversize agent archive")
        programs = json.loads(bundle.read("programs.json"))
        require(set(programs) == set(PROGRAMS), "unexpected study program")
        sources = {name: (ROOT / "studies" / name).read_bytes() for name in PROGRAMS}
        require({n: sha256(b).hexdigest() for n, b in sources.items()} == programs, "changed study program")
        for month in ("02", "03", "05", "07", "10", "11"):
            filename = f"pubmed-2026-{month}.json.gz"
            sources["judge/benchmarks/bioclaimbench/" + filename] = (ROOT / filename).read_bytes()
        dest.mkdir(mode=0o700)
        for name in sorted(DATA | sources.keys()):
            target = dest / name
            target.parent.mkdir(exist_ok=True, parents=True)
            with target.open("xb") as output:
                output.write(sources[name] if name in sources else bundle.read(name))


# The frozen SDK runner used hashlib.file_digest, added in Python 3.11.
# Its judge only hashes small local fixtures. Supply the same digest on 3.9 and 3.10.
JUDGE = """import hashlib,runpy,sys
if not hasattr(hashlib, "file_digest"):
    hashlib.file_digest = lambda f, alg: hashlib.new(alg, f.read())
sys.argv.pop(0)
runpy.run_path(sys.argv[0], run_name="__main__")
"""


def grade(folder):
    reports = {}
    for name, (judge, arms, attempts) in STUDIES.items():
        base = folder / name
        args = ["--traces"] if name == "link-agent" else []
        report = json.loads(
            subprocess.check_output(
                [sys.executable, "-I", "-B", "-c", JUDGE, judge, *args, "traces"], cwd=base, timeout=90
            )
        )
        require(report == json.loads((base / "score.json").read_bytes()), "different " + name + " scores")
        scores = report["model"]["arms"] if name == "link-agent" else report["arms"]
        key = "questions" if name == "link-agent" else "attempts"
        require(
            set(scores) == set(arms) and all(row[key] * 2 == attempts for row in scores.values()),
            "incomplete " + name + " comparison",
        )
        reports[name] = report
    return reports


def regrade():
    with tempfile.TemporaryDirectory() as work:
        folder = Path(work) / "studies"
        export(folder)
        return grade(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--export", type=Path, help="write inputs, programs, traces and judges to a new directory"
    )
    args = parser.parse_args()
    if args.export:
        export(args.export)
    else:
        print(json.dumps(regrade(), ensure_ascii=False, sort_keys=True, indent=2))
