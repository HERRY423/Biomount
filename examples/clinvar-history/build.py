"""Build a local, fully pinned history or recheck its compact panels against original archives."""

import argparse
from collections import Counter
import csv
import io
import json
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from biomount import clinvar_history as ch, clinvar_variants, policy, temporal
from biomount.projects import json_bytes
from biomount.snapshots import digest

CATALOG = HERE.parent / "clinvar-months/catalog.json"
PANEL = HERE / "alleles.txt"


def table(header, rows):
    text = io.StringIO()
    output = csv.writer(text, delimiter="\t", lineterminator="\n")
    output.writerow(header.split())
    output.writerows(rows)
    return text.getvalue().encode()


def compare(a, b):
    """Never infer absence, a flip, or continuity from an unknown or ambiguous row."""
    if any(len(x["records"]) != 1 for x in (a, b)):
        return "no_unique_pair"
    old, new = a["records"][0], b["records"][0]
    vid = old["variation_id"]
    if not vid or vid != new["variation_id"]:
        return "unconfirmed_variation"
    codes = [clinvar_variants.classification(r["classification"]) for r in (old, new)]
    stars = [r["review_stars"] for r in (old, new)]
    if None in codes or None in stars:
        return "unmapped_label"
    cls, review = codes[0] != codes[1], (stars[0] < 2) != (stars[1] < 2)
    return "both" if cls and review else "classification" if cls else "review_group" if review else "stable"


def report(root, catalog, ids, full=None):
    versions = temporal.history(root / "store", ch.SOURCE)
    if len(versions) != len(catalog):
        raise ValueError("archive version count differs")
    aligned = sorted(catalog.items(), key=lambda item: item[1]["released"])
    rows, observations, changes, events, counts = [], [], [], Counter(), Counter()
    previous = previous_day = None
    for v, (month, entry) in zip(versions, aligned):
        data = ch.read(v.path)
        if (data["month"] != month or data["archive"] != ch.archive(month, entry)
                or data["alleles"] != ids or v.effective != entry["released"][:10]):
            raise ValueError("projection differs from the pinned month or panel")
        if full is not None:
            if data != ch.project(full / ("variant_summary_" + month + ".txt.gz"), month, entry, ids):
                raise ValueError("source archive and selected records differ")
        index = dict(v.records())
        if index != dict(ch.rows(data)):
            raise ValueError("source and index differ")
        c = Counter()
        for allele in ids:
            key = "A" + str(allele)
            rec = index[key]
            n = len(rec["records"])
            state = "observed" if n == 1 else "ambiguous" if n else "missing_record"
            c[state] += 1
            values = rec["records"][0] if n == 1 else {}
            observations.append([month, v.effective, key, state, *[values.get(k) for k in (
                "variation_id", "gene", "classification", "review_status", "review_stars", "submitters")]])
            if previous is not None:
                outcome = compare(previous[key], rec)
                events[outcome] += 1
                if outcome in ("both", "classification", "review_group"):
                    old = previous[key]["records"][0]
                    changes.append([previous_day, v.effective, key, values["variation_id"], outcome,
                                    old["classification"], values["classification"],
                                    old["review_stars"], values["review_stars"]])
        counts.update(c)
        rows.append([month, v.effective, v.known, entry["bytes"], data["total_rows"], len(data["selected"]),
                     c["observed"], c["missing_record"], c["ambiguous"], entry["url"],
                     entry["sha256"], v.sha256, v.release_id])
        previous, previous_day = index, v.effective
    files = {
        "coverage.tsv": table("month released known_utc bytes source_rows selected_rows observed missing ambiguous "
                              "url archive_sha256 projection_sha256 release_id", rows),
        "observations.tsv": table("month released key status variation_id gene classification review_status "
                                  "review_stars submitters", observations),
        "changes.tsv": table("before after key variation_id change old_class new_class old_stars new_stars", changes),
    }
    summary = {"format": "biomount.clinvar-history.v1", "source": ch.SOURCE, "months": len(rows),
               "first_release": versions[0].effective, "last_release": versions[-1].effective,
               "catalog_sha256": digest(json_bytes(catalog)), "alleles_sha256": digest(PANEL.read_bytes()),
               "head": versions[-1].release_id, "first_known_utc": versions[0].known,
               "archive_month_differs_from_release_month": sum(r[0] != r[1][:7] for r in rows),
               "archive_bytes": sum(r[3] for r in rows), "archive_rows": sum(r[4] for r in rows),
               "alleles": len(ids), "assembly": "GRCh38", "coverage": dict(counts),
               "adjacent_archive_comparisons": dict(events), "changed_pairs": len(changes),
               "files": {name: digest(value) for name, value in files.items()}}
    files["report.json"] = json_bytes(summary)
    return files


def build(root, catalog, ids, archives, panels):
    store = root / "store"
    for month, entry in sorted(catalog.items(), key=lambda item: item[1]["released"]):
        if archives is not None:
            sample = ch.project(archives / ("variant_summary_" + month + ".txt.gz"), month, entry, ids)
        else:
            sample = ch.read(panels / (month + ".json"))
        if sample["archive"] != ch.archive(month, entry) or sample["alleles"] != ids or sample["month"] != month:
            raise ValueError("unexpected archive metadata, selection or month")
        with tempfile.TemporaryDirectory(dir=root) as folder:
            path = Path(folder) / "slice.json"
            block = json_bytes(sample)
            path.write_bytes(block)
            temporal.ingest(store, ch.SOURCE, path, sha256=digest(block))
    for name, blob in report(root, catalog, ids).items():
        (root / name).write_bytes(blob)
    versions = temporal.history(store, ch.SOURCE)
    days = [v.effective for v in versions]
    temporal.view(store, ch.SOURCE, "A33127", days, root / "app")
    # A real write to disk, followed by a separately checkable delivery receipt.
    if temporal.as_of(store, ch.SOURCE, "A33127", days[-1])["status"] == "observed":
        with (root / "app-record.json").open("xb", buffering=0) as handle:
            temporal.deliver(store, ch.SOURCE, "A33127", days[-1], root / "delivery.json", handle.write)
    return check(root, catalog, ids)


def check(root, catalog, ids, full=None):
    output = report(root, catalog, ids, full)
    for name, expected in output.items():
        if (root / name).read_bytes() != expected:
            raise ValueError(f"replayed report differs at {name}")
    summary = json.loads(output["report.json"])
    last = summary["last_release"]
    store = root / "store"
    receipt = None
    app = temporal.as_of(store, ch.SOURCE, "A33127", last)
    if app["status"] == "observed":
        receipt = root / "delivery.json"
        entry = json.loads(receipt.read_bytes())
        if (entry["key"] != "A33127" or entry["source"] != ch.SOURCE or entry["at"] != last
                or entry["head"] != summary["head"] or (root / "app-record.json").read_bytes() != json_bytes(app["fields"])):
            raise ValueError("wrong APP delivery")
    view = json.loads((root / "app/view.json").read_bytes())
    if (view["head"] != summary["head"] or view["source"] != ch.SOURCE or view["key"] != "A33127"
            or view["known_at"] is not None or view["at"] != sorted(v["released"][:10] for v in catalog.values())):
        raise ValueError("unexpected historical view scope")
    replay = temporal.verify(store, expect=summary["head"], view=root / "app", receipt=receipt)
    return {**summary, "replayed": replay, "rechecked_full_archives": full is not None}


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    source = p.add_mutually_exclusive_group()
    source.add_argument("--archives", type=Path, help="folder of complete variant_summary_YYYY-MM.txt.gz files")
    source.add_argument("--panels", type=Path, help="already prechecked YYYY-MM.json projections")
    p.add_argument("--month", action="append", help="repeat to select a subset, default all catalog entries")
    target = p.add_mutually_exclusive_group(required=True)
    target.add_argument("--out", type=Path, help="new output directory")
    target.add_argument("--verify", type=Path, help="replay completed build, optionally against all archives")
    args = p.parse_args()
    available = json.loads(CATALOG.read_bytes())
    months = args.month or list(available)
    if len(set(months)) != len(months) or set(months) - set(available):
        p.error("months must be distinct catalog keys")
    selected = {m: available[m] for m in months}
    ids = ch.panel(PANEL)
    with policy.mount("offline"):
        if args.verify:
            if args.panels:
                p.error("--verify reads panels from the verified store")
            summary = check(args.verify, selected, ids, args.archives)
        else:
            if not args.panels and not args.archives:
                p.error("select --archives or --panels")
            dest = temporal._output(args.out)
            if dest.exists():
                p.error("use a new output directory")
            dest.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
                stage = Path(tmp) / "history"
                stage.mkdir(mode=0o700)
                summary = build(stage, selected, ids, args.archives, args.panels)
                stage.rename(dest)
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
