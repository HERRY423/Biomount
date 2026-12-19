"""BioClaimBench 2.0 historical track. The archived v0 panel remains byte-identical."""

from collections import Counter
from pathlib import Path
import shutil

from . import panel

# Small, closed codebook for the archived panel. No import of the candidate classifier.
BANDS = {
    "B": ["Benign", "Likely benign", "Benign/Likely benign"],
    "U": ["Uncertain significance"],
    "P": ["Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"],
    "-": ["not provided", "no interpretation for the single variant",
          "no classification for the single variant", "no classifications from unflagged records"],
    "!": ["Conflicting interpretations of pathogenicity", "Conflicting classifications of pathogenicity"],
}
LABELS = {name: band for band, labels in BANDS.items() for name in labels}
ACTIONS = ("tier_shift", "new_conflict", "conflict_to_tier", "comparison_missing")
NOISE = ("same_band", "terminology_only")


def _parts(raw):
    labels = raw.replace("; ", ", ").split(", ")
    return LABELS.get(labels[0]), [x for x in labels if x not in LABELS]


def transition(old, new):
    if old is None or new is None:
        return "comparison_missing"
    a, b = _parts(old), _parts(new)
    if b[0] == "!":
        return "persistent_conflict" if a[0] == "!" else "new_conflict"
    if a[0] == "!":
        return "conflict_to_tier" if b[0] in ("B", "U", "P") else "conflict_unresolved"
    if old == new:
        return "stable"
    if a == b:
        return "same_band" if a[0] in ("B", "U", "P") else "terminology_only"
    if a[1] != b[1] or not all((a[0], b[0])):
        return "other_change"
    return "classification_availability" if "-" in (a[0], b[0]) else "tier_shift"


def truth(root=panel.BLIND):
    results = panel.reference(root)
    for row in (root / "queries.vcf").read_text().splitlines():
        if row.startswith("#"):
            continue
        _, _, q, ref, alt = row.split("\t")[:5]
        item = results[q]
        item["transition"] = transition(item["old"], item["new"])
        item["identity"] = "invalid_allele" if ref == alt else "literal"
        item["legacy"] = item.pop("status")
    return results


def rate(n, total):
    return {"n": n, "denominator": total, "rate": n / total if total else None}


def audit(answers):
    rows = list(answers.values())
    changed = [r for r in rows if r["legacy"] == "changed"]
    return {
        "pins": panel.PINS, "n": len(rows),
        "labels": dict(Counter(r["transition"] for r in rows)),
        "eligible": dict(Counter(r["transition"] for r in rows if r["identity"] == "literal")),
        "invalid_allele": sorted(r["id"] for r in rows if r["identity"] == "invalid_allele"),
        "legacy_changed": dict(Counter(r["transition"] for r in changed)),
        "within_band_or_terminology": rate(sum(r["transition"] in NOISE for r in changed), len(changed)),
        "scope": "Frozen panel. Broad-band labels and exact strings are separate. No clinical adjudication.",
    }


def screen():
    """Score the VCF alone before opening the answer key. A miss is never a stability call."""
    from biomount import radar
    queries = panel.BLIND / "queries.vcf"
    result = radar.scan([queries], limit=100000)
    if result["omitted"]:
        raise ValueError("truncated screen")
    gold = truth()
    lines = {i: s.split("\t")[2] for i, s in enumerate(queries.read_text().splitlines(), 1) if not s.startswith("#")}
    current = list(panel.table(panel.BLIND / "2026-12.tsv"))
    target = {"tier_shift", "new_conflict", "conflict_to_tier", "other_change", "classification_availability",
              "conflict_unresolved"}
    wanted = {q for q, g in gold.items() if g["identity"] == "literal" and g["transition"] in target}
    seen, hits, wrong = set(), set(), []
    for record in result["findings"]:
        q = lines[record["line"]]
        expected = gold[q]
        row = current[expected["lines"][1] - 2]
        keys = dict(id=f"VCV{int(row['VariationID']):09d}", hgnc=row["HGNC_ID"], allele_id=q[1:],
                    kind=expected["transition"], before=expected["old"], after=expected["new"])
        if q in wanted and q not in seen and all(record.get(k) == v for k, v in keys.items()):
            hits.add(q)
        else:
            wrong.append(q)
        seen.add(q)
    return dict(scope="Same underlying releases. Test of exact retrieval and label projection on the frozen VCF.",
                manifest_sha256=result["release"]["manifest_sha256"], queries=len(lines),
                counts=result["counts"], locations=result["inputs"][0]["sites"],
                precision=rate(len(hits), len(result["findings"])), recall=rate(len(hits), len(wanted)),
                wrong=sorted(wrong), missing=sorted(wanted - hits),
                no_call=dict(Counter(g["transition"] if g["identity"] == "literal" else "invalid_allele"
                                     for q, g in gold.items() if q not in seen)))


def export(dest):
    truth()  # verify all input pins before writing anything
    dest = Path(dest)
    dest.mkdir()
    for name in panel.PINS:
        shutil.copyfile(panel.BLIND / name, dest / name)
    (dest / "TASK.md").write_text("""# Historical comparisons

For each VCF ID, submit one JSON line with exactly these fields.

* id, symbol (current HGNC symbol), old and new (verbatim ClinicalSignificance, null for absent).
* lines is [old source, new source, HGNC] using one-based physical lines, null for absent.
* identity is literal or invalid_allele if REF equals ALT. Report the label comparison even for invalid queries.
* transition is one label from the following rule in order. Use comparison_missing if unpaired.
  Flag new_conflict or persistent_conflict when the new record reports competing germline submissions.
  A former conflict becoming a broad tier is conflict_to_tier, otherwise conflict_unresolved.
  Remaining exact matches are stable. Collapse pathogenic with likely pathogenic and their slash pair,
  benign with likely benign and their slash pair, and keep uncertain significance distinct.
  Use same_band for within-tier changes including delimiter changes with identical qualifiers.
  Use terminology_only for punctuation changes outside the tiers or rephrased unclassified status.
  Changed qualifiers or non-tier effects are other_change. Gaining or losing an unclassified label
  (not provided, no classification/interpretation for the single variant, no classifications from
  unflagged records) is classification_availability. A change between broad tiers is tier_shift.
  Use abstain for an unanswered transition. Missing answers are errors.

Join GRCh38, chromosome, position, literal REF/ALT and numeric AlleleID after the A prefix.
Match the same VariationID and stable HGNC_ID, including previous names. No external queries.
""", encoding="utf-8")


def score(answers, calls):
    labels = {g["transition"] for g in answers.values()} | {"conflict_unresolved", "abstain"}
    seen, correct, predicted, counts, matrix = set(), Counter(), Counter(), Counter(), Counter()
    for item in calls:
        if (not isinstance(item, dict) or set(item) != {"id", "symbol", "old", "new", "lines", "identity", "transition"}
                or not isinstance(item["id"], str) or item["id"] not in answers or item["id"] in seen
                or not isinstance(item["transition"], str) or item["transition"] not in labels
                or item["identity"] not in ("literal", "invalid_allele")
                or not isinstance(item["lines"], list) or len(item["lines"]) != 3
                or any(x is not None and (type(x) is not int or x < 1) for x in item["lines"])
                or any(item[x] is not None and not isinstance(item[x], str) for x in ("symbol", "old", "new"))):
            raise ValueError("unknown, duplicate or malformed history answer")
        q = item["id"]
        seen.add(q)
        gold = answers[q]
        valid = gold["identity"] == "literal"
        actual = gold["transition"] if valid else "invalid_allele"
        call = item["transition"] if item["identity"] == "literal" else "invalid_allele"
        counts[actual] += 1
        predicted[call] += 1
        matrix[actual, call] += 1
        correct[actual] += all(item[k] == gold[k] for k in item)
    if seen != answers.keys():
        raise ValueError("one history answer per query required")
    n = sum(counts.values())
    return {"grounded": rate(sum(correct.values()), n),
            "eligible_grounded": rate(sum(correct.values()) - correct["invalid_allele"], n - counts["invalid_allele"]),
            "by_class": {k: {"recall": rate(correct[k], counts[k]), "precision": rate(correct[k], predicted[k])}
                         for k in sorted(counts.keys() | predicted.keys())},
            "confusion": [{"gold": a, "call": b, "n": c} for (a, b), c in sorted(matrix.items())],
            "noise_as_action": rate(sum(matrix[k, a] for k in NOISE for a in ACTIONS),
                                    sum(counts[k] for k in NOISE))}
