"""Build a reviewable range catalog from one verified Observatory delta and two CIViC exports."""

import argparse
from collections import defaultdict
from datetime import date, timedelta
import hashlib
import json
from pathlib import Path
import tempfile

from biomount import observatory as obs, observatory_sources as source, radar_records
from scripts import build_shards, observatory_inputs, publisher_updates


def civic_urls(day):
    now = date.fromisoformat(day).replace(day=1)
    previous = (now - timedelta(days=1)).replace(day=1)
    months = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()
    for stamp in (previous, now):
        label = f"01-{months[stamp.month - 1]}-{stamp.year}"
        yield f"https://civicdb.org/downloads/{label}/{label}-ClinicalEvidenceSummaries.tsv"


def _civic(day, directory, local):
    paths, inputs = [], {}
    for i, url in enumerate(civic_urls(day)):
        if local:
            data = local[i].read_bytes()
        else:
            with observatory_inputs._open(url) as response:
                data = response.read((64 << 20) + 1)
                if response.status != 200 or int(response.headers.get("Content-Length", len(data))) != len(data):
                    raise ValueError("incomplete CIViC export")
        if not data or len(data) > 64 << 20:
            raise ValueError("invalid CIViC export size")
        path = directory / url.rsplit("/", 1)[1]
        path.write_bytes(data)
        inputs[path.name] = dict(url=url, sha256=hashlib.sha256(data).hexdigest(), bytes=len(data))
        paths.append(path)
    return paths, inputs


def _clinical(row):
    a, b = row["before"], row["after"]
    active = b or a
    old, new = (v and v.get("classification") for v in (a, b))
    if old is None and new is None:
        # A version or submitter change on an unclassified VCV cannot
        # establish a change in classification or an allele-level match.
        return
    kind = radar_records.clinical_change(old, new)
    if kind in ("stable", "same_band", "terminology_only", "persistent_conflict"):
        return
    vcv = row["key"]
    keys = [vcv]
    # A VCV can be present in both releases but lack one germline label.
    # Retain the missing comparison only under the accession in that case.
    if old and new and a.get("allele_id") and a["allele_id"] == b.get("allele_id"):
        def coords(item):
            return {radar_records.allele_key(c["assembly"], c["chrom"], str(c["pos_vcf"]), c["ref_vcf"], c["alt_vcf"])
                    for c in item.get("coordinates", ())
                    if c["ref_vcf"] != c["alt_vcf"] and max(len(c["ref_vcf"]), len(c["alt_vcf"])) <= 200}
        keys.extend(sorted(coords(a) & coords(b)))
    yield keys, dict(source="clinvar", id=vcv, kind=kind, before=old, after=new, allele_id=active.get("allele_id"))


def _other(row, mane):
    s, key, a, b = (row[k] for k in ("source", "key", "before", "after"))
    if s == "hgnc" and a and (not b or b["status"] != "Approved" or a["symbol"] != b["symbol"]):
        kind = "symbol_absent" if not b else "withdrawn" if b["status"] != "Approved" else "renamed"
        yield [key, "gene:" + a["symbol"]], dict(source=s, id=key, kind=kind, before=a["symbol"],
                                                after=b["symbol"] if b else None)
    if s == "mane":
        for i, record in enumerate((a, b)):
            if record and record["mane_status"] == "MANE Select" and source.HGNC.fullmatch(record["hgnc_id"] or ""):
                items = mane[record["hgnc_id"]]
                if items[i]:
                    raise ValueError("ambiguous MANE Select identity")
                items[i] = [record["refseq_nuc"], record["ensembl_nuc"]]
    if s == "retractions" and b and b["nature"].casefold() in source.EVENTS:
        # Only associate an active notice with its current original-work identifiers.
        keys = list(obs._aliases(dict(row, before=None)))
        if keys:
            yield keys, dict(source=s, id=key, kind=b["nature"].lower().replace(" ", "_"),
                             date=b["notice_date"], notice=b["notice_doi"])


def events(folder, manifest, paths):
    mane = defaultdict(lambda: [[], []])
    with obs._window_evidence(manifest["scope"]) as observe:
        for name, info in manifest["sources"].items():
            for row in obs._verified_rows(folder, name, info, decode=True, observe=observe):
                if name == "clinvar":
                    yield from _clinical(row)
                else:
                    yield from _other(row, mane)
    for gene, (a, b) in sorted(mane.items()):
        aliases = sorted({token.partition(".")[0] for token in a + b})
        yield aliases, dict(source="mane", id=gene, kind="select", before=a, after=b)
    yield from radar_records.civic_delta(*paths)


def prepare(folder, out, expect, *, civic=None, allow_sample=False):
    manifest, _ = obs._open_release(folder, expect, not allow_sample, None)
    day = manifest["observed"]
    if not expect:
        raise ValueError("supply the reviewed Observatory release ID")
    # Historical observation bundles can verify successfully without carrying
    # the fields required for a coordinate and current-notice screen.
    required = {key: manifest["sources"][source].get(key) for source, key in
                (("clinvar", "allele_projection"), ("retractions", "current_events"))}
    if not all(flag is True for flag in required.values()):
        raise ValueError("rebuild the Observatory with ClinVar allele projections and retained current notices")
    with tempfile.TemporaryDirectory() as tmp:
        paths, inputs = _civic(day, Path(tmp), civic)
        counts = [len(radar_records.civic_table(p)) for p in paths]
        if not allow_sample and (min(counts) < 4000 or counts[1] < counts[0] * .9):
            raise ValueError("unexpected CIViC coverage")
        inputs["observatory"] = {"release_id": expect, "scope": manifest["scope"], **required}
        coverage = {k: {"scope": manifest["scope"] + " Observatory delta", "counts": v["counts"]}
                    for k, v in manifest["sources"].items()}
        coverage["clinvar"]["scope"] += ". Shared literal GRCh37/38 locations up to 200 bases and changed VCVs."
        coverage["retractions"]["scope"] += ". Includes retained active notices for original works."
        if "temporary_removals" in manifest["sources"]["retractions"]:
            removals = manifest["sources"]["retractions"]["temporary_removals"]
            inputs["observatory"]["temporary_removals"] = removals
            coverage["retractions"]["temporary_removals"] = len(removals)
        coverage["civic"] = {"scope": "Accepted evidence fields over two monthly exports", "counts": counts}
        rows = publisher_updates.include(events(folder, manifest, paths), day, inputs, coverage)
        return build_shards.build(rows, out, day, inputs, coverage)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--expect", required=True, help="confirmed Observatory release ID")
    parser.add_argument("--civic", nargs=2, type=Path, metavar=("PRIOR", "CURRENT"),
                        help="local copies of the two monthly exports, otherwise fetch the fixed public URLs")
    parser.add_argument("--allow-sample", action="store_true", help="local rehearsal only")
    args = parser.parse_args()
    result = prepare(args.folder, args.out, args.expect, civic=args.civic, allow_sample=args.allow_sample)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
