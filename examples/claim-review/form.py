"""Build a standalone, blank review sheet from one ClinVar VCV blind panel."""

import argparse
import base64
import csv
from datetime import date
from hashlib import sha256
import io
import json
from pathlib import Path
import re


SOURCE = ("claim", "gene", "a_accession", "a_class", "a_review", "b_accession", "b_class", "b_review")
HEADER = ("panel_id", "claim", "reviewer", "decision")
SLOTS = {"first.tsv": "first", "second.tsv": "second", "arbitrate.tsv": "arbitrate"}
CODES = ("B", "LB", "B/LB", "VUS", "LP", "P", "P/LP", "conflicting")


def _unique(pairs):
    data = dict(pairs)
    if len(data) != len(pairs):
        raise ValueError("duplicate JSON field")
    return data


def _digest(value):
    raw = json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return sha256(raw.encode()).hexdigest()


def _table(raw, header):
    reader = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t", strict=True)
    if tuple(next(reader, [])) != header:
        raise ValueError("unexpected TSV header")
    rows = {}
    for line in reader:
        if len(line) != len(header):
            raise ValueError("unexpected TSV columns")
        row = dict(zip(header, line))
        key = row["claim"]
        if key in rows or not re.fullmatch(r"VCV[0-9]{9}", key):
            raise ValueError("duplicate or invalid VCV identifier")
        rows[key] = row
    if not rows:
        raise ValueError("empty TSV")
    return rows


def _case(row, source):
    """Allow only the two original comparisons, the VCV text and the observed values."""
    key, gene = source["claim"], source["gene"]
    if set(row) != {"claim", "observations"} or set(row["claim"]) != {"id", "all"}:
        raise ValueError("expected blinded cases")
    if not re.fullmatch("[A-Z0-9][A-Z0-9.-]*", gene):
        raise ValueError("invalid gene")
    cls, stars = row["claim"]["all"]
    for term in (cls, stars):
        if (term["record"] != f"gene/{gene}/record.json" or term["variation_id"] != int(key[3:])
                or set(term) != {"record", "variation_id", "field", "op", "value"}):
            raise ValueError("rule and source differ")
    if (cls["field"] != "clinvar.classification" or cls["op"] != "==" or cls["value"] not in CODES
            or stars["field"] != "clinvar.review_status" or stars["op"] not in ("<", ">=") or stars["value"] != 2):
        raise ValueError("expected the two VCV comparison predicates")
    result = {"id": key, "gene": gene, "classification": cls["value"], "review": stars["op"]}
    class_values, star_values = row["observations"]
    for pair in (class_values, star_values):
        if (set(pair) != {"baseline", "current"} or any(
            value is not None and not {"actual", "receipt"} <= value.keys() <= {"actual", "pointer", "receipt"}
            for value in pair.values()
        )):
            raise ValueError("unexpected data in a blinded observation")
    for field, side in (("a", "baseline"), ("b", "current")):
        accession, label, review = (source[field + "_" + k] for k in ("accession", "class", "review"))
        released = re.fullmatch(key + r" \[([0-9]{4}-[0-9]{2}-[0-9]{2})\]", accession)
        if released:
            date.fromisoformat(released[1])
        elif not re.fullmatch(key + r"\.[1-9][0-9]*", accession):
            raise ValueError("source accession does not identify this case")
        if any(s and (not s.isprintable() or len(s) > 512) for s in (label, review)):
            raise ValueError("invalid ClinVar text")
        code = class_values[side]["actual"] if class_values[side] is not None else None
        count = star_values[side]["actual"] if star_values[side] is not None else None
        if ((code is not None and code not in CODES)
                or (count is not None and (type(count) is not int or count not in range(5)))):
            raise ValueError("unexpected ClinVar observation")
        result[field] = {"accession": accession, "classification": label, "review": review,
                         "code": code, "stars": count}
    return result


def prepare(panel, form):
    if form.name not in SLOTS:
        raise ValueError("choose first.tsv, second.tsv or arbitrate.tsv")
    raw = form.read_bytes()
    entries = _table(raw, HEADER)
    text = (panel / "source.tsv").read_bytes()
    source = _table(text, SOURCE)
    data = json.loads((panel / "cases.json").read_bytes(), object_pairs_hook=_unique)
    identifier = data.pop("panel_id")
    if (set(data) != {"format", "snapshots", "rules_sha256", "cases"}
            or data["format"] != "biomount.review-panel.v1" or identifier != _digest(data)
            or set(data["snapshots"]) != {"baseline", "current"}
            or not all(re.fullmatch("[0-9a-f]{64}", value) for value in data["snapshots"].values())
            or data["rules_sha256"] != _digest({"format": "biomount.claim.v2",
                                                "claims": [c["claim"] for c in data["cases"]]})):
        raise ValueError("invalid blind panel or panel digest")
    cases = {case["claim"]["id"]: case for case in data["cases"]}
    if len(cases) != len(data["cases"]) or cases.keys() != source.keys():
        raise ValueError("cases and source must match one to one")
    if entries.keys() - cases.keys() or (form.name != "arbitrate.tsv" and entries.keys() != cases.keys()):
        raise ValueError("expected the full panel or an arbitration subset")
    if any(r["panel_id"] != identifier or r["reviewer"] or r["decision"] for r in entries.values()):
        raise ValueError("use a blank TSV for this panel")
    # Do not include cases outside the requested form, even in the page source.
    return {"panel": identifier, "slot": SLOTS[form.name], "form": sha256(raw).hexdigest(),
            "source": sha256(text).hexdigest(), "rows": [_case(cases[k], source[k]) for k in entries]}


def render(data):
    template = Path(__file__).with_name("form.html").read_text(encoding="utf-8")
    script = template.split("<script>", 1)[1].split("</script>", 1)[0]
    signature = base64.b64encode(sha256(script.encode()).digest()).decode("ascii")
    # A JSON script element is still parsed by HTML, so escape every opening angle bracket.
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c")
    return template.replace("SCRIPT_DIGEST", signature).replace("FORM_DATA", payload).encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for key in ("panel", "form", "out"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    try:
        if args.out.suffix.lower() != ".html":
            raise ValueError("choose a new .html file")
        data = prepare(args.panel, args.form)
        page = render(data)
        args.out.parent.mkdir(exist_ok=True, parents=True)
        with args.out.open("xb") as out:
            out.write(page)
    except (OSError, ValueError, csv.Error, KeyError, TypeError, AttributeError) as exc:
        parser.error(str(exc))
    print(json.dumps({"panel_id": data["panel"], "slot": data["slot"], "cases": len(data["rows"]),
                      "html_sha256": sha256(page).hexdigest(), "form_sha256": data["form"],
                      "source_sha256": data["source"]}, indent=2))


if __name__ == "__main__":
    main()
