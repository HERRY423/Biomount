"""Replay one offline editorial exercise. See README.md for the required, reviewed inputs."""

from collections import Counter
import csv
from hashlib import sha256
from html import escape
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from biomount import claim_signing, execution, watch
from biomount.advisory_audit import _references
from biomount.config import RuntimeConfig, runtime
from biomount.experimental import clinvar_history as history
from biomount.projects import json_bytes
from scripts.signed_demo import PRINCIPAL, render

COMPARE = run_path(str(HERE.parent / "clinvar-history/build.py"))["compare"]
MONTHS = {
    "2026-10": "aa41787914321045cb9a1b703e6579519bd6bee093166e306cf55205e5d12fa1",
    "2026-11": "4ac2ab012c13308c46f0bddab4f82b8698a38e08429993d98ec6dafb967e56bc",
    "2026-12": "9c7dca19370967cfa8856240dbee73547e507d2abc80d41051f754a79ec3dbbc",
}
SAMPLE = "d6a155e1175b355cf6f61c550d05a869d51dcb369e4d58ea7d00bdc31bd065a9"
COHORT = "1000G_phase1.indels.b37.small.vcf.gz"
PAPERS = ("PMC4796320", "PMC4985612")
CONTROL = b"##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n21\t25891784\t.\tC\tT\t.\t.\t.\n"


def require(condition, detail):
    if not condition:
        raise ValueError("Editorial review required for " + detail)


def checksum(path):
    return sha256(path.read_bytes()).hexdigest()


def panel(inputs, out, archives=None):
    catalog = json.loads((HERE.parent / "clinvar-months/catalog.json").read_bytes())
    ids = history.panel(HERE.parent / "clinvar-history/alleles.txt")
    previous = placements = None
    comparisons, changes, sources = [], [], []
    for month, pin in MONTHS.items():
        source = inputs / (month + ".json")
        data = history.read(source)
        entry = catalog[month]
        require(sha256(json_bytes(data)).hexdigest() == pin and data["month"] == month and
                data["archive"] == history.archive(month, entry) and data["alleles"] == ids, month)
        if archives:
            require(history.project(archives / entry["name"], month, entry, ids) == data, month)
        (out / source.name).write_bytes(json_bytes(data))
        date = history.validate(data)
        sources.append(f'<li><a href="{escape(entry["url"])}">{date}</a> · {data["total_rows"]:,} rows · '
                       f'<a href="{source.name}">GRCh38 subset</a><br><code>{entry["sha256"]}</code></li>')
        current = dict(history.rows(data))
        names = data["header"].removeprefix("#").split("\t")
        coords = {}
        for _, line in data["selected"]:
            row = dict(zip(names, line.split("\t")))
            coords[row["AlleleID"]] = (row["ChromosomeAccession"], row["PositionVCF"],
                                       row["ReferenceAlleleVCF"], row["AlternateAlleleVCF"])
        require(len(coords) == len(data["selected"]) == 45 and len(ids) == 51 and
                (placements is None or placements == coords), "panel coverage or placement")
        if previous is not None:
            outcomes = {k: COMPARE(previous[k], current[k]) for k in current}
            counts = Counter(outcomes.values())
            require(counts["no_unique_pair"] == 6 and not (set(counts) - {
                "stable", "no_unique_pair", "both", "classification", "review_group"}), "panel pairing")
            comparisons.append(45 - counts["stable"])
            for key, state in outcomes.items():
                if state in ("no_unique_pair", "stable"):
                    continue
                a, b = (rows[key]["records"][0] for rows in (previous, current))
                vid = b["variation_id"]
                changes.append(f'<li><a href="https://www.ncbi.nlm.nih.gov/clinvar/variation/{vid}/">'
                               f'{escape(b["gene"])} · {key} · Variation {vid}</a><br>'
                               f'{escape(a["classification"])} → {escape(b["classification"])}<br>'
                               f'Stars {a["review_stars"]} → {b["review_stars"]} · '
                               f'Submitters {a["submitters"]} → {b["submitters"]}</li>')
        previous, placements = current, coords
    require(comparisons == [2, 0], "monthly findings")
    return dict(changes="".join(changes), sources="".join(sources),
                missing=", ".join(k for k in current if not current[k]["records"]))


def scan(bundle, tmp):
    upstream = ROOT / "tests/upstream"
    with (upstream / "sources.tsv").open(encoding="utf-8") as file:
        pinned = {row["file"]: row["sha256"] for row in csv.DictReader(file, delimiter="\t")}
    control = tmp / "control.vcf"
    control.write_bytes(CONTROL)
    scans, counts, identifiers = {}, {}, set()
    papers = {label: upstream / (label + ".1.txt") for label in PAPERS}
    for label, path in {"1000G": upstream / COHORT, **papers, "APP": control}.items():
        options = {}
        if label == "APP":
            options.update(assembly="GRCh38", show_local_labels=True, out=tmp / "public-control")
        else:
            require(checksum(path) == pinned[path.name], path.name)
            if label == "1000G":
                options.update(assembly="GRCh37")
        audit = watch(path, observatory=bundle, expect=SAMPLE, allow_sample=True, **options)
        scans[label] = audit
        summary = audit["summary"]
        require(audit["observatory"]["current_events"] and audit["observatory"]["scope"] == "sample", "scope")
        if label in PAPERS:
            refs = [item for _, _, items in _references(path, False, sha256(), public_delta=True)
                    for item in items if item.startswith(("doi:", "PMID:"))]
            require(refs and len(refs) == summary["uncovered"] and not audit["findings"], label)
            counts[label] = f"{len(refs)} mentions · {len(set(refs))} distinct identifiers"
            identifiers.update(refs)
        elif label == "1000G":
            norm = audit["normalization"]
            require(norm["records"] == summary["unassessed_records"] == 201 and
                    norm["failures"] == {"uncovered_requires_fasta": 201} and not audit["findings"], label)
        else:
            finding, = audit["findings"]
            require(summary["review"] == 1 and finding["clinvar_changes"] == ["version_only"] and
                    [finding[k]["vcv"] for k in ("before", "after")] == ["VCV000018088.62", "VCV000018088.63"], label)
    return scans, dict(counts, distinct=len(identifiers))


def sign(out, tmp, scans):
    for original in scans.values():
        body = {k: v for k, v in original.items() if k != "audit_id"}
        require(execution.digest(body) == original["audit_id"], "watch result")
    key, allowed = tmp / "practice", out / "allowed_signers"
    subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-f", str(key), "-C", PRINCIPAL], check=True)
    public = key.with_suffix(".pub").read_text(encoding="ascii").strip()
    allowed.write_bytes(f"{PRINCIPAL} {public}\n".encode("ascii"))
    for name, original in scans.items():
        audit = dict(original)
        source_id = audit.pop("audit_id")
        audit["demo"] = {"notice": "Local editorial exercise. No publisher identity.",
                         "source": name, "source_audit_id": source_id, "index_sha256": checksum(out / "index.html")}
        audit["audit_id"] = execution.digest(audit)
        body = json_bytes(audit)
        signature = claim_signing.sign("watch", body, PRINCIPAL, key)
        claim_signing.verify("watch", body, PRINCIPAL, allowed, signature)
        (out / (name + ".html")).write_bytes(render(audit, public, signature))
    sums = out / "SHA256SUMS"
    sums.write_bytes("".join(f"{checksum(p)}  {p.name}\n" for p in sorted(out.iterdir())).encode("ascii"))
    subprocess.run(["ssh-keygen", "-Y", "sign", "-n", "file", "-f", str(key), str(sums)], check=True)
    subprocess.run(["ssh-keygen", "-Y", "verify", "-n", "file", "-f", str(allowed), "-I", PRINCIPAL,
                    "-s", str(sums) + ".sig"], input=sums.read_bytes(), check=True)


def build(inputs, output, archives=None):
    if output.exists():
        raise FileExistsError(output)
    with tempfile.TemporaryDirectory(dir=output.parent) as folder:
        tmp = Path(folder).resolve()
        out = tmp / "issue"
        out.mkdir()
        with runtime(RuntimeConfig(mode="offline", data_dir=tmp / "data", reference_dir=str(tmp / "ref"))):
            result = panel(inputs, out, archives)
            scans, counts = scan(inputs / "bundle", tmp)
            template = (HERE / "issue.html.in").read_text(encoding="utf-8")
            (out / "index.html").write_bytes(template.format(**result, **counts, sample=SAMPLE).encode())
            sign(out, tmp, scans)
        out.rename(output)


if __name__ == "__main__":
    build(*map(Path, sys.argv[1:]))
