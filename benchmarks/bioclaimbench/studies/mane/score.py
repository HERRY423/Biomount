"""Regrade the post hoc MANE study from pinned inputs. The optional export contains only solver files."""

from argparse import ArgumentParser
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from ... import compact_trial, graph_trial, kernel_control, local_gguf, method_cases, trials, v2
from . import panel
from .panel import ARMS, DESIGN, HERE, check


def setup(source=None):
    data = gzip.decompress((HERE / "shared.tsv.gz").read_bytes())
    check(sha256(data).hexdigest() == DESIGN["projection_sha256"], "unexpected MANE projection")
    if source is not None:
        check(panel.project(source) == data, "different accession table")
    items = panel.build(data)
    checks = panel.baseline(data)
    for task, gold in items:
        check(trials._correct(kernel_control.decide(task), gold), "wrong deterministic verdict or row")
    files = {"predict.py": (HERE / "predict.py").read_bytes(),
             "local_gguf.py": Path(local_gguf.__file__).read_bytes()}
    packets = {}
    for name, arm in ARMS.items():
        rows = [panel.view(task, name) for task, _ in items]
        files[f"{name}/{arm}.jsonl"] = compact_trial.stream(rows).encode()
        packets[name] = rows
    modules = [panel, compact_trial, graph_trial, method_cases, kernel_control, trials, v2]
    judge = [Path(m.__file__) for m in modules] + [
        Path(__file__), HERE / "design.json", HERE.parents[1] / "challenge_sources.json"
    ]
    program = dict(graph_trial.sources())
    program.update({p.name: local_gguf.file_hash(p) for p in judge})
    plan = dict(solver={k: sha256(v).hexdigest() for k, v in files.items()}, judge=program,
                weights=DESIGN["sha256"], threads=DESIGN["threads"], engine=DESIGN["engine"],
                model=DESIGN["model"], order=DESIGN["order"], arms=ARMS, questions=len(items))
    files["plan.json"] = v2.encoded(plan) + b"\n"
    return files, packets, items, checks


def export(folder, files):
    folder.mkdir(mode=0o700)
    for name, payload in files.items():
        path = folder / name
        path.parent.mkdir(exist_ok=True)
        with path.open("xb") as out:
            out.write(payload)


def summary(rows, items):
    counts = Counter(n=0, correct=0, status=0, row=0, value=0, invalid=0, abstentions=0,
                     different_suffix=0, copied_suffix=0)
    for record, (task, gold) in zip(rows, items):
        answer = record["answer"]
        submitted = answer["verdict"] != "abstain"
        counts["n"] += 1
        counts["correct"] += trials._correct(answer, gold)
        counts["status"] += answer["verdict"] == gold["verdict"]
        counts["row"] += submitted and answer["witness"] == gold["witness"]
        counts["value"] += submitted and answer["value"] == gold["value"]
        counts["invalid"] += record["error"] is not None
        counts["abstentions"] += not submitted
        _, dot, suffix = task["query"]["transcript"].partition(".")
        if dot and int(suffix) != gold["value"]:
            counts["different_suffix"] += 1
            counts["copied_suffix"] += submitted and answer["value"] == int(suffix)
        for field in ("input_tokens", "output_tokens", "wall_ns"):
            counts[field] += record[field]
    return dict(counts)


def compare(items, first, second):
    """Do not treat the two repeats or the three queries per gene as independent observations."""
    changes = Counter()
    counts = Counter(gained=0, lost=0, both=0, neither=0)
    for a, b in zip(first, second):
        for r, s, (_, gold) in zip(a, b, items):
            old, new = (trials._correct(t["answer"], gold) for t in (r, s))
            counts["both" if old and new else "lost" if old else "gained" if new else "neither"] += 1
            changes[gold["group"]] += int(new) - int(old)
    return dict(counts, genes=len(changes), improved=sum(d > 0 for d in changes.values()),
                declined=sum(d < 0 for d in changes.values()), tied=sum(d == 0 for d in changes.values()),
                delta_by_gene=dict(sorted(changes.items())))


def grade(folder, files, packets, items, checks):
    check((HERE / "plan.json").read_bytes() == files["plan.json"], "changed MANE plan")
    expected = {f"{name}/{arm}-{rep}.jsonl" for name, arm in ARMS.items() for rep in range(2)}
    check({p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()} == expected,
          "expected exactly eight complete batches")
    runs, scores, traces, seen = {}, {}, {}, set()
    for name, arm in ARMS.items():
        views = packets[name]
        aligned = [(view, gold) for view, (_, gold) in zip(views, items)]
        pair, load, whole = [], [], 0
        for rep in range(2):
            path = folder / name / f"{arm}-{rep}.jsonl"
            head, data, score = trials.read_run(path, aligned, projected=views if arm == "assisted" else None)
            cfg = head["config"]
            check(head["repeat"] == rep and head["arm"] == arm and head["model"] == DESIGN["model"]
                  and head["revision"] == DESIGN["sha256"] and head["run_id"] not in seen
                  and cfg["runner"] == "local_gguf" and not cfg["qwen3"] and cfg["engine"] == DESIGN["engine"]
                  and cfg["threads"] == DESIGN["threads"], "wrong run or repeated header")
            seen.add(head["run_id"])
            traces[path.relative_to(folder).as_posix()] = local_gguf.file_hash(path)
            load.append(head["load_ns"])
            whole += score["all_contrasts_correct"]["n"]
            pair.append(data)
        runs[name] = pair
        rows = pair[0] + pair[1]
        subset = {}
        for label in ("current", "unversioned", "version_mismatch", "different_transcript"):
            selected = [(r, item) for r, item in zip(rows, items * 2) if item[1]["verdict"] == label]
            subset[label] = summary(*zip(*selected))
        scores[name] = dict(summary(rows, items * 2), by_query=subset, load_ns=load, triplets_correct=whole,
                            repeat_agreement=sum(trials._same(rs) for rs in zip(*pair)),
                            repeat_correct=sum(all(trials._correct(r["answer"], g) for r in rs)
                                               for rs, (_, g) in zip(zip(*pair), items)))
    return dict(plan=sha256(files["plan.json"]).hexdigest(), traces=traces, deterministic=checks,
                arms=scores, bound_vs_compact=compare(items, runs["compact"], runs["bound"]),
                source_vs_raw=compare(items, runs["raw"], runs["source"]),
                bound_vs_source=compare(items, runs["source"], runs["bound"]))


def regrade(archive=None, source=None):
    inputs = setup(source)
    with TemporaryDirectory() as tmp, ZipFile(archive or HERE / "traces.zip") as z:
        names = [f"{name}/{arm}-{i}.jsonl" for name, arm in ARMS.items() for i in range(2)]
        check(sorted(z.namelist()) == sorted(names) and sum(f.file_size for f in z.infolist()) < 4 << 20,
              "changed trace archive")
        folder = Path(tmp) / "traces"
        export(folder, {name: z.read(name) for name in names})
        result = grade(folder, *inputs)
    if archive is None:
        check(json.loads((HERE / "score.json").read_bytes()) == result, "changed MANE result")
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, help="also re-extract the two original NCBI archives")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--export", type=Path, help="write solver-only inputs to a new directory")
    mode.add_argument("--traces", type=Path, help="grade a new run from a trace directory")
    args = parser.parse_args()
    if args.export:
        payload = setup(args.sources)[0]
        check(payload["plan.json"] == (HERE / "plan.json").read_bytes(), "changed solver")
        export(args.export, payload)
    else:
        report = grade(args.traces, *setup(args.sources)) if args.traces else regrade(source=args.sources)
        print(json.dumps(report, sort_keys=True, indent=2))
