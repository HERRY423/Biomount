"""Exchange A and B in the same blinded BioMCP pairs and audit order effects offline."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent / "studies" / "order"
DESIGN = json.loads((HERE / "design.json").read_bytes())
ARMS = ("article", "paired")


def flip(row):
    return dict(row, A=row["B"], B=row["A"])


def visible(row, marker):
    """Which marker is supported by the fields the model actually saw? No reference labels."""
    paper = row["available"] and ("retracted publication" in (row["publication_type"] or "").casefold()
                                  or row["opening_marker"] in {"retracted", "retraction", "withdrawal", "withdrawn"})
    screen = "retraction" in row.get("screen", [])
    return {"P": paper, "R": screen, "-": not paper and not screen}.get(marker, False)


def analyze(data, keys, queries, metadata, screens, arm, plans, dirs):
    """All comparisons refer to the work in the original layout. Never pool repeats as new pairs."""
    original, reversed_ = dirs
    grade, view = data["grade"], data["view"]
    packets = list(view(queries, metadata, screens, arm))
    full = [data["prompt"](p) for p in packets]
    flipped = [data["prompt"](flip(p)) for p in packets]
    result = Counter(pairs=0, identical_prompt=0, same_answer_by_work=0, both_layouts_correct=0,
                     mixed=0, mixed_both_correct=0, mixed_same_by_work=0)
    sides = {k: Counter() for k in ("A", "B")}
    labels = Counter()
    for rep in range(2):
        name = f"{arm}-{rep}.jsonl"
        witnesses = []
        for layout, base, plan in zip((0, 1), (original, reversed_), plans):
            ref = [flip(x) for x in keys] if layout else keys
            q = [flip(x) for x in queries] if layout else queries
            lines = (base / name).read_bytes().splitlines()
            _, _, answers = grade(ref, q, metadata, screens, arm, rep, lines, plan)
            witnesses.append(answers)
        for key, packet in zip(keys, packets):
            k = key["key"]
            a, b = (w[k] for w in witnesses)
            old, new = a[0], b[0][::-1]
            same = old == new and len(old) == 2 and all(m in "PR-" for m in old)
            both = all(a[1:] + b[1:])
            result["pairs"] += 1
            result["identical_prompt"] += packet["A"] == packet["B"]
            result["same_answer_by_work"] += same
            result["both_layouts_correct"] += both
            mixed = key["A"]["positive"] != key["B"]["positive"]
            if mixed:
                result["mixed"] += 1
                result["mixed_both_correct"] += both
                result["mixed_same_by_work"] += same
            for answer, exact, reverse in ((a[0], a[1:], False), (b[0], b[1:], True)):
                labels[answer] += 1
                for i, slot in enumerate("AB"):
                    side = "BA"[i] if reverse else slot
                    row = sides[slot]
                    row["records"] += 1
                    row["positive"] += key[side]["positive"]
                    row["verified"] += bool(exact[i])
                    cue = answer[i] if len(answer) == 2 else "?"
                    ok = visible(packet[side], cue)
                    row["predicted_positive"] += cue in {"P", "R"}
                    row["supported"] += ok
                    row["supported_and_correct"] += ok and bool(exact[i])
    return dict(result, by_slot=sides, patterns=labels, unique_original=len(set(full)),
                new_unique_on_reversal=len(set(flipped) - set(full)))


def _evaluate(root, plan_only):
    """Run in a private copy of the pinned study, reusing the original judge and runner unchanged."""
    data = runpy.run_path(str(root / "judge/score.py"))
    check, pack = data["require"], data["pack"]
    keys, queries, metadata, screens = data["validated"]()
    original = root / "traces"
    old_report = data["verify_model"](keys, queries, metadata, screens, original)
    check(old_report == data["read"]("score.json")["model"], "original grades differ")
    check(old_report["plan"] == DESIGN["original_plan"], "wrong reference plan")
    inverted = [flip(q) for q in queries]
    solver = root / "solver"
    for arm in ARMS:
        path = solver / f"{arm}.jsonl"
        before = list(data["view"](queries, metadata, screens, arm))
        after = list(data["view"](inverted, metadata, screens, arm))
        check(before == [flip(p) for p in after], "different records")
        check(path.read_bytes() == "".join(pack(p) + "\n" for p in before).encode(), "wrong original")
        path.write_bytes("".join(pack(p) + "\n" for p in after).encode())
    plan = data["plan"](solver)
    new_hash = sha256(pack(plan).encode()).hexdigest()
    spec = dict(plan=plan, sha256=new_hash)
    (root / "protocol/model-plan.json").write_bytes(pack(spec).encode())
    if plan_only:
        return spec
    check(spec == json.loads((HERE / "plan.json").read_bytes()), "wrong reversal plan")
    folder = root / "reverse"
    report = data["verify_model"]([flip(k) for k in keys], inverted, metadata, screens, folder)
    details = {arm: analyze(data, keys, queries, metadata, screens, arm,
                            (old_report["plan"], new_hash), (original, folder)) for arm in ARMS}
    return dict(model=report, paired=details, design=sha256((HERE / "design.json").read_bytes()).hexdigest(),
                judge=sha256(Path(__file__).read_bytes()).hexdigest())


def execute(*, export=None, traces=None, plan_only=False):
    from . import agent_studies

    if agent_studies.ARCHIVE_SHA256 != DESIGN["original_archive"]:
        raise ValueError("wrong original article study")
    with TemporaryDirectory() as temp:
        work = Path(temp) / "studies"
        agent_studies.export(work)
        root = work / "link-agent"
        planning = plan_only or export is not None
        if not planning:
            names = {f"{arm}-{rep}.jsonl" for arm in ARMS for rep in range(2)}
            dest = root / "reverse"
            dest.mkdir()
            if traces is None:
                with ZipFile(HERE / "traces.zip") as z:
                    if sorted(z.namelist()) != sorted(names) or sum(i.file_size for i in z.infolist()) > 1 << 20:
                        raise ValueError("unexpected order study archive")
                    for name in names:
                        (dest / name).write_bytes(z.read(name))
            else:
                if {p.name for p in traces.iterdir()} != names:
                    raise ValueError("expected four reversed batches")
                for name in names:
                    shutil.copyfile(traces / name, dest / name)
        # Keep the historical judges' script-level imports out of the caller's process.
        child = ("import runpy,sys,json,pathlib; d=runpy.run_path(sys.argv[1]); "
                 "print(json.dumps(d['_evaluate'](pathlib.Path.cwd(),sys.argv[2]=='1')))")
        raw = subprocess.check_output([sys.executable, "-I", "-B", "-c", child, str(Path(__file__).resolve()),
                                       str(int(planning))], cwd=root, timeout=120)
        report = json.loads(raw)
        if export is not None:
            if report != json.loads((HERE / "plan.json").read_bytes()):
                raise ValueError("different solver or prompts")
            export.mkdir(mode=0o700)
            for name in ("infer.py", "article.jsonl", "paired.jsonl"):
                shutil.copyfile(root / "solver" / name, export / name)
            shutil.copyfile(HERE / "plan.json", export / "plan.json")
        elif not planning and traces is None and report != json.loads((HERE / "score.json").read_bytes()):
            raise ValueError("changed reversal grades")
        return report


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--export", type=Path, help="export a mirrored solver to a new directory")
    mode.add_argument("--traces", type=Path, help="grade new reversed traces")
    args = parser.parse_args()
    print(json.dumps(execute(export=args.export, traces=args.traces), indent=2, sort_keys=True))
