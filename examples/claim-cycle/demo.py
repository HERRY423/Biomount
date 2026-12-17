"""Exercise the six claim operations with local public records and marked synthetic controls."""

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
IDENTITY = "demo@biomount.invalid"
REVIEW_ID = "VCV000598618"


def read(path):
    return json.loads(path.read_bytes())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(test, message):
    if not test:
        raise ValueError(message)


class Demo:
    def __init__(self, root, secret):
        self.root = root
        self.env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_")}
        self.env.update(BIOMOUNT_MODE="offline", BIOMOUNT_DATA_DIR=str(root / "data"),
                        BIOMOUNT_CACHE_DIR=str(root / "cache"), BIOMOUNT_EGRESS_LEDGER=str(root / "ledger"))
        self.day = datetime.now(timezone.utc).date().isoformat()
        key = secret / "key"
        trust = root / "demo-signers"
        subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-C", IDENTITY, "-N", "", "-f", key], check=True)
        trust.write_text(IDENTITY + " " + key.with_suffix(".pub").read_text(encoding="ascii"), encoding="ascii")
        self.sign = ["--identity", IDENTITY, "--key", key]
        self.check = ["--identity", IDENTITY, "--allowed-signers", trust]

    def run(self, *args):
        result = subprocess.check_output([sys.executable, *map(str, args)], cwd=ROOT, env=self.env)
        return json.loads(result)

    def cli(self, *args):
        route = "claim" if args[0] == "compile" or str(args[0]).startswith("--") else "exp"
        return self.run("-m", "biomount.brief_cli", "--mode", "offline", route, *args)

    def panel(self):
        root = self.root / "panel"
        summary = self.run("examples/public-drift/claims.py", "--work", root)
        ids = read(root / "evaluation/claims.json")["snapshots"]
        a, b = root / "frozen" / ids["baseline"], root / "drift/snapshots" / ids["current"]
        # Render declarations derived strictly from the original baseline. The later values
        # and the machine predictions never enter the generated rule text.
        source = self.root / "panel.claim"
        rows = read(root / "rules.json")
        with source.open("x", encoding="utf-8") as stream:
            for row in rows["claims"]:
                cls, stars = row["all"]
                selector = row["id"] + ', record="' + cls["record"] + '"'
                stream.write(f'claim {row["id"]}:\n  clinvar.classification({selector}) == '
                             f'{json.dumps(cls["value"])},\n  clinvar.review_stars({selector}) '
                             f'{stars["op"]} {stars["value"]}.\n')
        compiled = self.root / "compiled.json"
        self.cli("compile", "--input", source, "--out", compiled)
        migrated = root / "migrated.json"
        self.run("-m", "biomount", "claim", "migrate", root / "rules.json", "--out", migrated)
        require(read(compiled) == read(migrated), "text rules changed predicate semantics")
        args = ["--baseline", a, "--current", b, "--rules", compiled]
        assessed = self.cli(*args, "--out", root / "graph")
        self.cli(*args[:-1], root / "rules.json", "--verify", root / "graph", "--expect", assessed["evaluation_id"])
        def decisions(folder):
            return [(r["id"], r["status"]) for r in read(folder / "claims.json")["claims"]]
        require(decisions(root / "graph") == decisions(root / "evaluation"), "historical decisions changed")
        # Preserve the original blinded form's flat panel and digest.
        blind = self.cli("adjudicate", "prepare", *args[:-1], root / "rules.json", "--out", self.root / "blind")
        require(blind["cases"] == 50 and not blind["scored"], "expected an unscored blinded panel")
        # Read provider labels directly from the fixed archive, independently of the proof objects.
        archive = ROOT / "benchmarks/results/recheck-vcv-pairs.json"
        require(sha(archive) == summary["pairs_sha256"], "unexpected ClinVar reference")
        indexed = {f"VCV{p['a']['id']:09d}": p for p in read(archive)["pairs"]}
        with (self.root / "blind/source.tsv").open("x", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            fields = ("accession", "class", "review")
            writer.writerow(["claim", "gene", *(s + "_" + k for s in ("a", "b") for k in fields)])
            for rule in rows["claims"]:
                pair = indexed[rule["id"]]
                writer.writerow([rule["id"], pair["panel_gene"],
                                 *(pair[s][k] for s in ("a", "b") for k in fields)])
        (self.root / "blind/README.md").write_bytes((HERE / "review.md").read_bytes())
        return args, {**assessed, "panel": blind}

    def synthetic(self):
        root = self.root / "rna"
        self.run("examples/rna/prepare.py", "--work", root)
        ids = read(root / "workspace/workspace.json")
        a, b = (root / "snapshots" / ids[side] for side in ("baseline", "current"))
        rules = self.root / "rna.json"
        self.cli("compile", "--input", HERE / "rna.claim", "--out", rules)
        args = ["--baseline", a, "--current", b, "--rules", rules]
        assessed = self.cli(*args, "--out", self.root / "rna-evaluation")
        require(assessed["summary"]["still_holds"] == 2, "synthetic RNA control failed")
        return args, assessed

    def cache(self, name, evidence, expected):
        layout = self.root / "oci"
        common = ["--public", "--oci-layout", layout, *evidence]
        built = self.cli("cache", "build", *common, *self.sign)
        use = ["cache", "use", *common, *self.check, "--expect", built["receipt_id"]]
        hit = self.cli(*use, "--out", self.root / (name + "-hit"))
        replay = self.cli(*use, "--out", self.root / (name + "-recomputed"), "--replay")
        require(hit["hit"] and not hit["replayed"] and replay["replayed"] and
                built["evaluation_id"] == hit["evaluation_id"] == replay["evaluation_id"] == expected,
                "signed result and local recomputation differ")
        return hit

    def rna_tables(self, baseline):
        common = ["--public", "--oci-layout", self.root / "oci", "--input", ROOT / "examples/rna/cells.json"]
        built = self.cli("cache", "rna", "build", *common, *self.sign)
        use = ["cache", "rna", "use", *common, *self.check, "--expect", built["receipt_id"]]
        output = self.root / "tables-hit"
        hit = self.cli(*use, "--out", output)
        replay = self.cli(*use, "--out", self.root / "tables-recomputed", "--replay")
        require(hit["hit"] and not hit["replayed"] and replay["replayed"] and
                built["result_id"] == hit["result_id"] == replay["result_id"] and
                all(sha(output / name) == sha(baseline / "transcriptome/cells-demo" / name)
                    for name in ("differential.tsv", "enrichment.tsv")), "cached RNA tables differ from snapshot")
        return hit

    def timeline(self):
        root = self.root / "archive"
        store = ["--store", root]
        source = [*store, "--source", "clinvar"]
        select = [*source, "--key", "VCV000018088"]
        # These EFetch files do not assert complete release dates. Only illustrate two
        # declared single-day effective windows. Ingestion uses the actual local clock.
        for revision, day in ((2, "2021-05-10"), (62, "2026-12-07")):
            path = ROOT / f"examples/hybrid-discovery/local/clinvar-{revision}.xml.gz"
            self.cli("timeline", "ingest", *source, "--input", path, "--sha256", sha(path), "--effective", day)
        view, receipt = self.root / "as-of", self.root / "delivery.json"
        self.cli("timeline", "view", *select, "--at", "2021-05-10", "--at", "2026-12-07", "--out", view)
        self.cli("timeline", "read", *select, "--at", "2026-12-07", "--receipt", receipt)
        return self.cli("timeline", "verify", *store, "--view", view, "--receipt", receipt)

    def badge(self, name, evidence, claim, expected, *binding):
        path = self.root / name
        args = [*evidence, "--claim", claim, *binding]
        badge = self.cli("badge", "build", "--public", *args, *self.sign, "--observed", self.day, "--out", path)
        checked = self.cli("badge", "verify", path, *self.check, *args, "--expect", badge["badge_id"],
                           "--as-of", self.day)
        require(checked["replayed"] and checked["status"] == expected, "unexpected badge")
        return checked

    def draft(self, name, evidence):
        path = self.root / name
        args = ["--public", *evidence]
        draft = self.cli("contribute", "draft", *args, *self.sign, "--out", path)
        result = self.cli("contribute", "verify", path, *args, *self.check, "--expect", draft["draft_id"])
        require(result["replayed"] and result["signed"] and result["state"] == "draft", "unexpected draft")
        return result

    def supplement(self, current):
        # A deliberately corrupted synthetic table is a positive control only.
        table = "transcriptome/bulk-demo/differential.tsv"
        path = self.root / "synthetic-supplement.tsv"
        with (current / table).open(encoding="utf-8") as handle, path.open("x", encoding="utf-8", newline="") as out:
            keys = ["cell_type", "feature_id", "p_value", "q_value"]
            writer = csv.DictWriter(out, keys, delimiter="\t", extrasaction="ignore", lineterminator="\n")
            writer.writeheader()
            for row in csv.DictReader(handle, delimiter="\t"):
                if row["status"] == "tested":
                    if row["feature_id"] == "f01":
                        row["q_value"] = "0.8"
                    writer.writerow(row)
        return self.draft("synthetic-draft", ["--current", current, "--result", table, "--supplement", path,
                          "--doi", "10.0000/biomount.synthetic.example", "--gene", "f01", "--expect-table", sha(path)])

    def cycle(self):
        vcv, panel = self.panel()
        rna, synthetic = self.synthetic()
        cache = {k: self.cache(k, inputs, result["evaluation_id"])
                 for k, inputs, result in (("vcv", vcv, panel), ("rna", rna, synthetic))}
        cache["rna_tables"] = self.rna_tables(rna[1])
        cache["stats"] = self.cli("cache", "stats", "--oci-layout", self.root / "oci")
        timeline = self.timeline()
        followup = self.root / "followup"
        risk = self.run("examples/fragility/demo.py", "--work", followup)
        self.cli("fragility", "--history", followup / "history", "--rules", followup / "rules.json",
                 "--dependencies", followup / "dag.json", "--synthetic", "--verify", followup / "review",
                 "--expect", risk["analysis_id"])
        first = self.badge("vcv-badge", vcv, REVIEW_ID, "now_false")
        second = self.badge("figure-badge", rna, "alpha_demo", "still_holds",
                            "--figure", "transcriptome/cells-demo/differential.svg",
                            "--dependencies", HERE / "rna-figure.json")
        require(second["figure"], "a figure must be bound to its actual output bytes")
        self.cli("badge", "subscribe", self.root / "vcv-badge", self.root / "figure-badge", *self.check,
                 "--subject", first["subject_id"], "--subject", second["subject_id"], "--as-of", self.day,
                 "--out", self.root / "subscription")
        record = self.draft("historical-draft", [*vcv, "--claim", REVIEW_ID])
        require(read(self.root / "historical-draft/receipt.json")["action_key"] == cache["vcv"]["action_key"],
                "draft and signed cache describe different calculations")
        correction = self.supplement(rna[rna.index("--current") + 1])
        return {"G1": {"historical": panel, "synthetic_rna": synthetic}, "G2": cache, "G3": timeline,
                "G4_synthetic": risk, "G5": [first, second], "G6_drafts": [record, correction]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True, help="new private directory")
    root = parser.parse_args().work.resolve()
    root.mkdir(mode=0o700, parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory() as private:
        result = Demo(root, Path(private)).cycle()
    raw = json.dumps(result, indent=2, sort_keys=True) + "\n"
    (root / "summary.json").write_text(raw, encoding="utf-8")
    print(raw, end="")
