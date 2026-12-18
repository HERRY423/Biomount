"""Compile plain text from fully cited fields of a replayed public comparison."""

import argparse
import gzip
from html import escape
from importlib import resources
from itertools import islice
import json
from pathlib import Path
import re
import sys
import unicodedata
import xml.etree.ElementTree as ET
import zlib

from . import claim_fields, claim_signing, claim_v3, claims, drift, execution, policy, report_memo
from .local.pubmed import pmid
from .projects import json_bytes
from .snapshots import Snapshot, digest, safe_path
from .tool_views import INTEGER, STRING, array_of, record_schema, workspace_tool
from .workspace import SIDES, Workspace

LIMIT = 65536
SLOT = re.compile(r"\{\{bio:(?:pmid:(?P<pmid>[1-9][0-9]{0,8})|"
                  r"(?P<claim>[a-zA-Z0-9][a-zA-Z0-9_.-]{0,95}):(?:status|"
                  r"(?P<index>[1-9][0-9]{0,5})\.(?P<part>baseline|current|entity|field|record)"
                  r"(?:\|(?P<fmt>f2|sci2))?))\}\}")
NOTICE = "Only the inserted fields were checked. The surrounding prose and scientific interpretation require review."
ANCHORED_NOTICE = ("Machine-checked measurements against declared predicates. "
                   "A failed predicate is a valid result. No human endorsement is recorded.")
ANCHOR = re.compile(r"\{\{bio:(?P<claim>[a-zA-Z0-9][a-zA-Z0-9_.-]{0,95})#(?P<index>[1-9][0-9]{0,5}):"
                    r"(?:(?P<kind>entity|direction)|(?P<field>[a-zA-Z][a-zA-Z0-9_.]{0,63}):"
                    r"(?:(?P<part>baseline|current)(?:\|(?P<fmt>f2|sci2))?|pmid:(?P<pmid>[1-9][0-9]{0,8})))\}\}")
V2 = "biomount.report.v2"
SEPARATOR = re.compile(r"(?:[ \t\n]|\r\n)*")
GENES = {line.split("\t", 1)[0] for line in resources.files("biomount").joinpath(
    "data").joinpath("genes.tsv").read_text(encoding="utf-8").splitlines()[1:]}
LABEL = re.compile(r"(?<![\w.-])(?:Figure [1-9][0-9]{0,2}|Table [1-9][0-9]{0,2}|CD[48]\+ T cells|"
                   r"log2 fold change|" + "|".join(map(re.escape, sorted(GENES))) + r")(?!\w|\.\d)")
POLARITY = re.compile(r"\b(?:not|no|never|without|neither|false|benign|pathogenic|unsupported|supported|"
                     r"decreas(?:e|ed|ing)|increas(?:e|ed|ing)|upregulated|downregulated|disproved|confirmed|"
                     r"fell|fallen|fall(?:s|ing)?|rose|risen|rises?|rising|higher|lower|dropped|declined|grew|"
                     r"absent|negative|positive|refuted|unchanged)\b|不支持|否定|并非|未发现|降低|升高|良性|致病", re.I)
FIELD_LABELS = {
    "clinvar.review_status": "review stars", "clinvar.classification": "classification",
    "clinvar.submitters": "submitter count", "gnomad.af": "allele frequency",
    "gnomad.an": "allele number", "gnomad.ac": "allele count", "gnomad.popmax": "population maximum",
    "gnomad.faf95_popmax": "maximum population filtering allele frequency (FAF95)",
    "constraint.LOEUF": "LOEUF", "constraint.pLI": "pLI", "constraint.mis_z": "missense Z score",
    "gene.symbol": "gene symbol", "mane.select": "MANE Select transcript",
    "vep.consequence": "VEP consequence", "vep.transcript_version": "transcript version",
    "vep.hgvsc": "coding HGVS", "vep.hgvsp": "protein HGVS", "vep.polyphen": "PolyPhen prediction",
    "vep.sift": "SIFT prediction", "literature.retraction": "archived retraction flag",
    "rna.differential.log2fc": "log2 fold change", "rna.differential.q": "adjusted p-value",
    "rna.differential.delta_log2_cpm": "change in log2 CPM", "rna.differential": "differential expression",
    "rna.enrichment": "enrichment", "rna.gsea": "GSEA", "rna.sensitivity": "sensitivity",
    "rna.interactions": "interaction", "rna.interaction_gsea": "interaction GSEA",
    "spatial.expression": "spatial expression", "spatial.regional_expression": "regional expression",
    "spatial.registration": "spatial registration", "criterion.PP3": "PP3", "criterion.PS4": "PS4",
}
CLAUSE_BREAK = re.compile(r"(?:(?<=\}\})|(?<=\}\}\)))[.;][ \t]+(?=\S)")
FREQUENCIES = claim_fields.FREQUENCY_FIELDS | {claims.AF}


def _field_label(term):
    field = term["field"]
    if field == "workflow.cell":
        return term["column"]
    label = FIELD_LABELS[field]
    if field in claim_fields.TABLES:
        return label + " " + term["predicate"]["column"]
    if field in claim_fields.TX:
        return label + " for " + term["transcript"]
    if "stratum" in term:
        return term["stratum"] + " " + label
    return label


def _literal_subjects(term):
    # Match only the operator-selected identity, even for symbols outside the bundled examples.
    gene = term["record"].startswith("gene/")
    name = term["record"].split("/")[1] if gene else term.get("feature_id")
    pattern = r"[A-Z][A-Z0-9._-]{0,63}@?" if gene else r"[A-Z][A-Z0-9.-]{0,63}"
    if not name or not re.fullmatch(pattern, name) or POLARITY.search(name):
        return ()
    # Preserve official C11orf16 spelling while resolving only C11ORF16.
    if gene and "ORF" in name:
        display = re.sub(r"((?:^|-)C(?:[0-9]{1,2}|[XY]))ORF(?=[0-9])", r"\1orf", name)
        if display != name:
            return name, display
    return (name,)


class Refusal(ValueError):
    def __init__(self, code, offset=0, **details):
        super().__init__(code)
        self.issue = {"code": code, "offset": offset, "unit": "unicode_codepoint", **details}


def _literal(text, offset, *, strict=False, bound=None):
    # Only complete, recognized labels can contain digits. Mask without
    # changing source offsets or exempting any neighbouring measurements.
    masked = text
    if bound:
        # This only permits digits in a known label. _sentence still checks the
        # full grammar and the exact premise of every slot in that clause.
        for label in (_field_label(bound), *_literal_subjects(bound)):
            if label:
                masked = masked.replace(label, " " * len(label))
    if strict and "@" in masked:
        raise Refusal("free_prose", offset)
    # A sample symbol such as BRCA1 can be the prefix of a different
    # selected symbol such as BRCA1-AS1. Match the exact bound label first.
    masked = LABEL.sub(lambda m: " " * len(m[0]), masked)
    for i, char in enumerate(masked, offset):
        if char in "{}":
            raise Refusal("invalid_slot", i)
        if char.isnumeric() or char in "%％‰‱":
            raise Refusal("unbound_number_or_id", i)
        if char == "\r" and text[i - offset + 1:i - offset + 2] != "\n":
            raise Refusal("control_character", i)
        if char not in "\t\n\r" and not char.isprintable():
            raise Refusal("control_character", i)
    if re.search(r"\b(?:PMID|VCV|ENST|ga4gh:VA)\b", text, re.I):
        raise Refusal("unbound_identifier", offset)
    if not strict and POLARITY.search(unicodedata.normalize("NFKC", text)):
        raise Refusal("unbound_interpretation", offset)


def _value(term, part, fmt, offset):
    if part in ("field", "record"):
        value = term[part]
    elif part == "entity":
        if term["field"] == "workflow.cell":
            value = term["row_id"]
        elif "variation_id" in term:
            value = f'VCV{term["variation_id"]:09d}'
        elif "feature_id" in term:
            value = term["feature_id"]
        elif "vrs_id" in term:
            value = term["vrs_id"]
        elif term["record"].startswith("gene/"):
            value = term["record"].split("/")[1]
        elif term["record"].startswith("variant/"):
            value = term["record"].split("/")[2]
        elif term.get("pmid"):
            value = "PMID:" + term["pmid"]
        elif isinstance(term.get("row"), dict):
            value = json.dumps(term["row"], sort_keys=True, ensure_ascii=False)
        else:
            raise Refusal("no_entity_id", offset)
    elif part == "direction":
        old, new = (term[side]["actual"] for side in SIDES)
        if new == old:
            return "remained unchanged"
        if type(old) in (int, float) and type(new) in (int, float):
            return "increased" if new > old else "decreased"
        return "changed"
    else:
        value = term[part]["actual"]
    if not fmt:
        return str(value)
    if type(value) not in (int, float):
        raise Refusal("format_requires_number", offset)
    rendered = format(value, ".2f" if fmt == "f2" else ".2e")
    if value != 0 and float(rendered) == 0:
        raise Refusal("rounding_to_zero", offset)
    if claim_fields.truth(term, float(rendered)) != term[part]["pass"]:
        raise Refusal("rounding_changes_predicate", offset)
    return rendered


def _paper_index(snapshot):
    references = {}
    for path in snapshot.manifest["evidence"]:
        if not path.startswith(("paper/", "literature/")):
            continue
        record = json.loads(snapshot.read(path)[1])
        for i, row in enumerate(record.get("papers") or ()):
            if not row.get("pmid"):
                continue
            ident = pmid(row["pmid"])
            references.setdefault(ident, []).append((path, f"/papers/{i}", row))
    return references


def _cite_paper(ident, entries, reads, offset, claim=None):
    # Never select one convenient version from a disagreement between sources.
    if any(row.get("is_retracted") is True for _, _, row in entries):
        raise Refusal("retracted_paper", offset)
    if len(entries) != 1 or entries[0][2].get("is_retracted") is not False:
        raise Refusal("unknown_or_ambiguous_paper", offset)
    path, pointer, row = entries[0]
    accepted, receipt = reads.measure(path, pointer, claim or "PMID" + ident)
    if accepted != row:
        raise Refusal("paper_changed", offset)
    return receipt


def _page(rendered, bindings, rows, files, evaluation, notice=NOTICE, *, narrative=None):
    """Escape all prose and source values. This page never asserts signature validity."""
    summary = evaluation["summary"]
    body = ["""<!doctype html><html lang="en"><meta charset="utf-8">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Biomount | Evidence review</title>
<style>
body{margin:3rem auto;padding:0 5%;max-width:64rem;font:1rem/1.55 system-ui;color:#142a38}
small,summary{color:#12685c} summary{cursor:pointer;font-weight:600}
pre,code{overflow-wrap:anywhere;white-space:pre-wrap;font-size:.95em}
pre{padding:1rem;background:#edf4f4;border-left:4px solid #12685c}
.counts{display:flex;flex-wrap:wrap;gap:1rem 2rem;padding:.8rem 0;border-block:1px solid #d0dddc}
.counts b{font-size:1.5rem;color:#12685c} .counts b.warn{color:#90360a}
details{padding:.8rem 0;border-bottom:1px solid #d0dddc} b{font-weight:600}
</style><small>BIOMOUNT / OFFLINE REVIEW</small><h1>Evidence report</h1>""",
            f'<div class="counts"><span><b>{len(rows)}</b> rules cited</span>'
            f'<span><b>{summary["still_holds"]}</b> still hold</span>'
            f'<span><b class="warn">{summary["now_false"]}</b> now false</span>'
            f'<span><b>{summary["baseline_false"]}</b> false at baseline</span></div>',
            f"<p>{notice}</p><pre><code>{escape(rendered)}</code></pre><h2>Source checks</h2>"]
    if narrative is not None:
        panel = report_memo.section(narrative, digest(narrative.encode()))
        body[0] = body[0].replace("</style>", report_memo.CSS + "</style>").replace(
            "<h1>Evidence report</h1>", "<h1>Research memo</h1>" + panel + "<h2>Checked evidence</h2>")
    seen = set()
    provenance = {s: json.loads(files[s + ".reads.json"])["reads"] for s in SIDES}
    for binding in bindings:
        key = binding.get("claim"), binding.get("paper")
        if key in seen:
            continue
        seen.add(key)
        if "paper" in binding:
            body.append(f'<p>PMID {binding["paper"]} · Neither archived record has a retraction flag set.</p>')
            continue
        row = rows[binding["claim"]]
        body.append(f'<details><summary>{escape(row["id"])} · {row["status"]}</summary>')
        for i, term in enumerate(row["premises"], 1):
            spec = {k: v for k, v in term.items() if k not in (*SIDES, "drift_item")}
            body.append(f'<p><b>{i}. {escape(term["field"])}</b></p><code>{escape(json.dumps(spec, sort_keys=True))}</code>')
            for side in SIDES:
                leaf = term[side]
                selection = provenance[side][leaf["receipt"]]["selection"]
                locator = {k: selection[k] for k in ("path", "pointer", "selector", "family_size") if k in selection}
                body.append(f'<p>{side.title()} · <b>{escape(str(leaf["actual"]))}</b> · '
                            f'{"met" if leaf["pass"] else "failed"}<br><code>{escape(json.dumps(locator, sort_keys=True))}'
                            f'<br>Receipt {leaf["receipt"]}</code></p>')
        body.append("</details>")
    for side in SIDES:
        body.append(f'<p>{side.title()} snapshot <code>{evaluation["snapshots"][side]}</code></p>')
    body.append(f'<p>Evaluation <code>{evaluation["evaluation_id"]}</code></p>'
                "<p>Use the CLI with the original snapshots to replay the evidence and check any signature.</p></html>")
    return "".join(body).encode()


def _sentence(line, rule, offset):
    """A controlled sentence binds each subject, field and direction to one premise."""
    label = re.escape(_field_label(rule))
    if rule["field"] == claims.AF:
        label = "(?:" + label + "|allele frequency)"  # Original v2 sentence.
    subject = "@entity"
    if names := _literal_subjects(rule):
        subject = "(?:@entity|" + "|".join(map(re.escape, names)) + ")"
    cell = re.escape(rule["cell_type"]) + ", " if rule.get("cell_type") in ("CD8+ T cells", "CD4+ T cells") else None
    prefix = r"(?:(?:Figure|Table) [1-9][0-9]{0,2}[:.] )?"
    if cell:
        prefix += "(?:In " + cell + ")?"
    body = (rf"(?:For {subject}, the {label} |{subject} {label} |{subject}: {label} )"
            r"(?:@direction from @baseline to @current|(?:was |is )?@current|@baseline → @current)")
    if not re.fullmatch(prefix + body + r"(?: \(@pmid\))?\.?", line):
        raise Refusal("free_prose", offset, repair="use_controlled_sentence_or_typed_slots")


def _anchored_slots(text, rules, assembly):
    tokens = list(ANCHOR.finditer(text))
    if len(tokens) > 8192:
        raise Refusal("too_many_slots", tokens[8192].start())
    end, prose = 0, False
    for token in [*tokens, None]:
        pos = token.start() if token else len(text)
        literal = text[end:pos]
        if not SEPARATOR.fullmatch(literal):
            if "{{" in literal:
                raise Refusal("invalid_anchor", end + literal.index("{{"), expected="claim#premise:field:side")
            bound = None
            if token and token["claim"] in rules:
                group = rules[token["claim"]]["all"]
                if int(token["index"]) <= len(group):
                    bound = group[int(token["index"]) - 1]
            _literal(literal, end, strict=True, bound=bound)
            prose = True
        if not token:
            break
        if end and pos == end:
            raise Refusal("ambiguous_slot_boundary", pos)
        name, number = token["claim"], int(token["index"])
        if name not in rules:
            raise Refusal("unknown_claim", pos)
        terms = rules[name]["all"]
        if number > len(terms):
            raise Refusal("unknown_premise", pos)
        term = terms[number - 1]
        if token["field"] and term["field"] != token["field"]:
            raise Refusal("field_mismatch", pos, expected=term["field"], premise=number)
        path = term["record"]
        if path.startswith("sha256:"):
            raise Refusal("masked_record", pos)
        if path.startswith("variant/") and path.split("/")[1] != assembly:
            raise Refusal("assembly_mismatch", pos, expected=assembly)
        end = token.end()
    if not tokens:
        raise Refusal("no_slots")
    if prose:
        offset = 0
        for line in text.splitlines(keepends=True):
            if line.strip() not in ("Results", "## Results") and not SEPARATOR.fullmatch(ANCHOR.sub("", line)):
                start = 0
                for end in [*CLAUSE_BREAK.finditer(line), None]:
                    clause = line[start:end.start() if end else len(line)]
                    refs = list(ANCHOR.finditer(clause))
                    if len({(t["claim"], t["index"]) for t in refs}) != 1:
                        raise Refusal("free_prose", offset + start)
                    term = rules[refs[0]["claim"]]["all"][int(refs[0]["index"]) - 1]
                    shape = ANCHOR.sub(lambda t: "@" + (t["kind"] or t["part"] or "pmid"), clause)
                    _sentence(" ".join(shape.split()), term, offset + start)
                    if end:
                        start = end.end()
            offset += len(line)

    shown = {(t["claim"], int(t["index"])) for t in tokens if t["part"] == "current"}
    required = {(name, i) for name, rule in rules.items() for i in range(1, len(rule["all"]) + 1)}
    if shown != required:
        raise Refusal("incomplete_scope", omitted=len(required - shown), required=len(required),
                      repair="include_current_for_every_declared_premise")
    return tokens, prose


def _coverage(rules, rows):
    return [{"claim": name, "status": rows[name]["status"],
             "predicates": [execution.digest(t) for t in rule["all"]]} for name, rule in rules.items()]


def _render_text(text, bindings, prose):
    # Standalone anchors retain their subject, reference and side even
    # alongside controlled sentences. A bare measurement loses its scope.
    def line(b):
        keys = ("claim_id", "premise", "predicate", "assembly", "status", "paper",
                "kind", "side", "passed", "rendered")
        return json.dumps({k: b[k] for k in keys if k in b}, allow_nan=False, sort_keys=True)
    if not prose:
        return "".join(line(b) + "\n" for b in bindings)
    values, parts = iter(bindings), []
    previous = None

    def insert(token):
        nonlocal previous
        binding = next(values)
        # Controlled comparisons always place the baseline immediately
        # before the current value. Rounding can preserve both predicates
        # yet erase, invent or reverse the difference shown to the reader.
        if previous and previous.get("side") == "baseline" and binding.get("side") == "current":
            old, new = previous["actual"], binding["actual"]
            if type(old) in (int, float) and type(new) in (int, float):
                left = old if previous["format"] == "raw" else float(previous["rendered"])
                right = new if binding["format"] == "raw" else float(binding["rendered"])
                if (old < new, old == new) != (left < right, left == right):
                    raise Refusal("rounding_changes_direction", binding["offset"])
        previous = binding
        return binding["rendered"]

    for row in text.splitlines(keepends=True):
        if SEPARATOR.fullmatch(ANCHOR.sub("", row)) and ANCHOR.search(row):
            parts.extend(line(next(values)) + "\n" for _ in ANCHOR.finditer(row))
        else:
            parts.append(ANCHOR.sub(insert, row))
    return "".join(parts)


def _evidence(batch, claim, keys, snapshot_id, offset):
    """Copy the precise verified locators, never promote uncited or partial observations."""
    evidence = []
    for key in keys:
        entry = batch["reads"].get(key)
        if (not entry or batch["snapshot_id"] != snapshot_id or key not in batch["citations"].get(claim, [])
                or not entry["delivered"]):
            raise Refusal("incomplete_citation", offset)
        desc = entry["selection"]
        if (desc["byte_range"] != [0, desc["selection_size"]] or
                (not desc.get("pointer") and not desc.get("selector"))):
            raise Refusal("incomplete_citation", offset)
        fields = ("path", "assembly", "pointer", "selector", "table", "table_sha256", "family_sha256",
                  "family_size", "row_sha256", "record_sha256", "payload_sha256", "selection_size")
        evidence.append({"snapshot_id": snapshot_id, "receipt": key,
                         **{k: desc[k] for k in fields if k in desc}})
    return evidence


def _check_frequency(term, snapshot, selection, offset):
    """A callable non-observation and an unknown site are both outside numeric AF."""
    data = json.loads(snapshot.read(selection["path"])[1])["population_frequency"]
    for key in ("reference_assembly", "reference_genome"):
        if data.get(key) and data[key] != snapshot.manifest["assembly"]:
            raise Refusal("assembly_mismatch", offset)
    stratum = term["stratum"]
    coverage = (data.get("coverage") or {}).get(stratum)
    if coverage != "observed" and not (stratum == "joint" and (coverage or "").startswith("reported_in_")):
        raise Refusal("frequency_unknown", offset, reason="no_measured_frequency")
    if reason := claims._frequency_guard(data, term):
        raise Refusal("frequency_unknown", offset, reason=reason)


def _association(snapshot, term, ident, directory):
    """Use a versioned assertion on the selected allele. Co-occurrence is insufficient."""
    if term.get("pmid") == ident and term["field"] == claim_fields.RETRACTION:
        return {"paper": ident, "record": term["record"]}
    path = snapshot.evidence_path(term["record"])
    if not path or not path.startswith(("gene/", "variant/")):
        return None
    record = json.loads(snapshot.read(path)[1])
    clinical = record.get("clinvar_variants") or {}
    selected = []
    for row in clinical.get("rows", []):
        if row.get("source_rows") or row.get("assembly") != snapshot.manifest["assembly"]:
            continue
        if term.get("variation_id") is not None:
            if row["variation_id"] != term["variation_id"]:
                continue
        elif term.get("vrs_id"):
            if row.get("vrs_id") != term["vrs_id"]:
                continue
        elif path.startswith("variant/"):
            if not row.get("vrs_id") or not any(r.get("vrs_id") == row["vrs_id"] for r in record.get("results", [])):
                continue
        else:
            continue
        selected.append(row)
    if len(selected) != 1:
        return None
    row, = selected
    key = f"VCV{row['variation_id']:09d}"
    vcv = row.get("vcv") or clinical.get("release")
    if not isinstance(vcv, str) or not re.fullmatch(key + r"\.[1-9][0-9]{0,10}", vcv):
        return None
    file = directory.joinpath(vcv + ".xml.gz")
    if not file.is_file() or (isinstance(file, Path) and file.is_symlink()):
        return None
    try:
        with file.open("rb") as src, gzip.GzipFile(fileobj=src) as f:
            xml = f.read((16 << 20) + 1)
        if len(xml) > 16 << 20 or b"<!DOCTYPE" in xml or b"<!ENTITY" in xml or b"\x00" in xml:
            return None
        root = ET.fromstring(xml)
    except (OSError, EOFError, ET.ParseError, zlib.error):
        return None
    archives = list(root.iter("VariationArchive"))
    if len(archives) != 1:
        return None
    archive, = archives
    allele = archive.find("./ClassifiedRecord/SimpleAllele")
    if (archive.get("Accession") != key or archive.get("Version") != vcv.partition(".")[2] or
            archive.get("VariationID") != str(row["variation_id"]) or allele is None or
            allele.get("VariationID") != str(row["variation_id"]) or allele.get("AlleleID") != str(row["allele_id"])):
        return None
    fields = {"Assembly": "assembly", "Chr": "chrom", "positionVCF": "pos_vcf",
              "referenceAlleleVCF": "ref_vcf", "alternateAlleleVCF": "alt_vcf"}
    if not any(all(loc.get(k) == str(row[v]) for k, v in fields.items())
               for loc in allele.findall("./Location/SequenceLocation")):
        return None
    if path.startswith("gene/") and not any(
            gene.get("Symbol") == path.split("/")[1] for gene in allele.findall("./GeneList/Gene")):
        return None
    if any(x.text == ident for x in archive.findall("./ClassifiedRecord//Citation/ID[@Source='PubMed']")):
        return {"vcv": vcv, "allele_id": row["allele_id"], "pmid": ident, "xml_sha256": digest(xml),
                "row_sha256": execution.digest(row), "record": path}
    return None


def _package_strict(files, rendered, bindings, rows, evaluation, coverage, signer, narrative=None, aliases=None):
    """Bind a memo to the exact unsigned ledger anyone can independently reproduce."""
    files["report.html"] = _page(rendered, bindings, rows, files, evaluation, ANCHORED_NOTICE)
    info = {"format": V2, "scope": "machine_grounded_fields", "machine_grounded": True, "human_endorsed": False,
            "evaluation_id": evaluation["evaluation_id"], "snapshots": evaluation["snapshots"],
            "coverage": coverage, "rules_sha256": evaluation["rules_sha256"],
            "signer": signer, "bindings": bindings, "files": {name: digest(data) for name, data in files.items()}}
    if narrative is not None:
        report_memo.check(narrative, bindings, aliases, FIELD_LABELS, Refusal)
        evidence_id = execution.digest(dict(info, signer=None))
        files["narrative.txt"] = narrative.encode()
        files["report.html"] = _page(rendered, bindings, rows, files, evaluation, ANCHORED_NOTICE, narrative=narrative)
        info.update(profile=report_memo.PROFILE, scope=report_memo.SCOPE, machine_grounded=False,
                    verified_evidence_sha256=evidence_id, narrative_sha256=digest(files["narrative.txt"]),
                    narrative_verified=False, guarded_symbols=aliases)
        for filename in ("report.html", "narrative.txt"):
            info["files"][filename] = digest(files[filename])
    info["report_id"] = execution.digest(info)
    files["proof.json"] = json_bytes(info)
    return info, files


class ReportCompiler:
    """Hold operator-selected rules and verify every premise of a strict report."""

    def __init__(self, rules, *, baseline=None, current=None, workspace=None, citations=None):
        if workspace is not None:
            if not isinstance(workspace, Workspace) or baseline is not None or current is not None:
                raise Refusal("expected_comparison_workspace")
            comparison = workspace.verify(replay=True)
            snapshots = workspace.snapshots
        else:
            if baseline is None or current is None:
                raise Refusal("expected_baseline_and_current")
            snapshots = {"baseline": Snapshot(baseline), "current": Snapshot(current)}
            if snapshots["baseline"].manifest["assembly"] != snapshots["current"].manifest["assembly"]:
                raise Refusal("assembly_mismatch")
            comparison = drift.compare(**snapshots)
        self.snapshots = snapshots
        if len({s.manifest["assembly"] for s in snapshots.values()}) != 1:
            raise Refusal("assembly_mismatch")
        try:
            spec = claims.load_rules(rules, snapshots["baseline"].root, legacy=True)
        except claims.OversizedRules as exc:
            raise Refusal("oversized_rules") from exc
        # Only the explicit legacy slot renderer can use flat premises.
        # Retain its original order (including duplicates) and declared digest.
        self._configure(spec, snapshots, comparison, citations)

    @classmethod
    def from_verified(cls, snapshots, comparison, spec):
        obj = cls.__new__(cls)
        obj._configure(spec, snapshots, comparison, None)
        return obj

    def _configure(self, spec, snapshots, comparison, citations):
        self.snapshots = snapshots
        self._legacy = spec if spec["format"] == claims.FORMAT else None
        self.spec = claim_v3._migrate(spec) if self._legacy else spec
        self.rules_sha256 = execution.digest(self.spec)
        self.graph = self.spec["format"] == claim_v3.FORMAT
        self.citations = Path(citations) if citations else resources.files("biomount").joinpath("data").joinpath("citations")
        for snapshot in snapshots.values():
            if not claims.public_snapshot(snapshot, legacy=True):
                raise Refusal("private_comparison")
        self.comparison = comparison
        self.rules = {name: {"id": name, "all": terms} for name, terms in claims.predicates(self.spec).items()}
        self.refs = {side: _paper_index(snap) for side, snap in snapshots.items()}

    def _paper_binding(self, ident, terms, pos):
        links = {}
        for term in terms:
            evidence = {side: _association(snapshot, term, ident, self.citations)
                        for side, snapshot in self.snapshots.items()}
            if all(evidence.values()):
                links[execution.digest(evidence)] = evidence
        if len(links) != 1:
            raise Refusal("unlinked_or_ambiguous_paper", pos)
        return next(iter(links.values()))

    def table(self):
        """Use a canonical layout when no user-authored interpretation is wanted."""
        if not self._legacy:
            return self.anchored_table()
        lines = ["Source | Field | Baseline | Current | Rule status\n"]
        for rule in self._legacy["claims"]:
            prefix = "{{bio:" + rule["id"] + ":"
            for i, term in enumerate(rule["all"], 1):
                source = "entity" if {"variation_id", "vrs_id", "feature_id"} & term.keys() else "record"
                slots = [prefix + str(i) + "." + part + "}}" for part in (source, "field", *SIDES)]
                lines.append(" | ".join(slots + [prefix + "status}}"]) + "\n")
        return "".join(lines)

    def anchored_table(self):
        """Full operator-selected scope, including both sides of every predicate."""
        return "".join("{{bio:" + name + "#" + str(i) + ":" + term["field"] + ":" + side + "}}\n"
                       for name, rule in self.rules.items() for i, term in enumerate(rule["all"], 1)
                       for side in SIDES)

    def _anchored(self, text, signer, narrative):
        assembly = self.snapshots["baseline"].manifest["assembly"]
        tokens, prose = _anchored_slots(text, self.rules, assembly)
        spec = self.spec
        try:
            _, files = claims.evaluate(self.snapshots, self.comparison, spec)
        except ValueError as exc:
            if str(exc) == "inconsistent BH adjustment in tested family":
                raise Refusal("inconsistent_bh_family", repair="recheck_frozen_family") from None
            raise
        evaluation = json.loads(files["claims.json"])
        if evaluation["redacted"] or evaluation["contains_sample_data"]:
            raise Refusal("private_comparison")
        rows = {row["id"]: row for row in claim_v3.presentation(evaluation)}
        batches = {s: json.loads(files[s + ".reads.json"]) for s in SIDES}
        papers = {s: claims._Reads(self.snapshots[s], False) for s in SIDES}
        bindings = []
        for token in tokens:
            name, i, pos = token["claim"], int(token["index"]), token.start()
            row = rows[name]
            if row["status"] == "undetermined":
                gap = row["unresolved_premises"][0]
                unresolved = row["premises"][gap - 1]
                code = ("frequency_unknown" if unresolved["field"] in FREQUENCIES
                        else "incomplete_citation")
                raise Refusal(code, pos, premise=gap, reason=unresolved["reason"])
            premise = row["premises"][i - 1]
            predicate = self.rules[name]["all"][i - 1]
            keys = {s: sorted(claim_v3._receipts(premise[s])) for s in SIDES}
            proof = {s: _evidence(batches[s], name, keys[s], snapshot.id, pos)
                     for s, snapshot in self.snapshots.items()}
            if predicate["field"] in FREQUENCIES:
                for s, snapshot in self.snapshots.items():
                    _check_frequency(predicate, snapshot, proof[s][0], pos)
            subject = {"claim_id": name, "premise": i, "predicate": predicate, "assembly": assembly,
                       "status": row["status"]}
            if token["pmid"]:
                ident = token["pmid"]
                citations = {s: _cite_paper(ident, self.refs[s].get(ident, []), papers[s], pos, name) for s in SIDES}
                subject.update(paper=ident, rendered="PMID:" + ident)
                extra = {"paper_receipts": citations, "association": self._paper_binding(ident, [predicate], pos)}
            elif token["kind"]:
                kind = token["kind"]
                subject.update(kind=kind, rendered=_value(premise, kind, None, pos))
                extra = {"values": {s: premise[s]["actual"] for s in SIDES}}
            else:
                side = token["part"]
                value = _value(premise, side, token["fmt"], pos)
                subject.update(side=side, rendered=value, passed=premise[side]["pass"])
                extra = {"actual": premise[side]["actual"], "format": token["fmt"] or "raw"}
            bindings.append({**subject, **extra, "claim": name, "field": predicate["field"], "slot": token[0],
                             "offset": pos, "receipts": keys, "evidence": proof,
                             "predicate_sha256": execution.digest(predicate)})
        for side, reads in papers.items():
            if reads.batch["reads"]:
                raw = reads.finish({name: set(keys) for name, keys in reads.batch["citations"].items()})
                files[side + ".papers.json"] = raw
                batch = json.loads(raw)
                for binding in bindings:
                    if "paper_receipts" in binding:
                        key = binding["paper_receipts"][side]
                        binding.setdefault("paper_evidence", {})[side] = _evidence(
                            batch, binding["claim"], [key], self.snapshots[side].id, binding["offset"])
        coverage = _coverage(self.rules, rows)
        rendered = _render_text(text, bindings, prose)
        files.update({"template.txt": text.encode(), "report.txt": rendered.encode()})
        aliases = report_memo.symbols(self.snapshots, bindings) if narrative is not None else None
        return _package_strict(files, rendered, bindings, rows, evaluation, coverage, signer, narrative, aliases)

    def render(self, text, *, signer=None, anchored=True, narrative=None):
        """Require complete evidence by default. Only explicit False opts into local v1 slots."""
        if type(anchored) is not bool or (narrative is not None and not anchored):
            raise Refusal("invalid_report_mode")
        if not isinstance(text, str) or len(text.encode()) > LIMIT:
            raise Refusal("invalid_template_size")
        if anchored or not self._legacy or ANCHOR.search(text):
            return self._anchored(text, signer, narrative)
        tokens = list(SLOT.finditer(text))
        if len(tokens) > 512:
            raise Refusal("too_many_slots", tokens[512].start())
        selected = {m["claim"] for m in tokens if m["claim"] in self.rules}
        rules = [r for r in self._legacy["claims"] if r["id"] in selected]
        if any(t["record"].startswith("sha256:") for rule in rules for t in rule["all"]):
            raise Refusal("masked_record")
        rows, files = {}, {}
        if selected:
            spec = {"format": claims.FORMAT, "claims": rules}
            summary, files = claims.evaluate(self.snapshots, self.comparison, spec)
            evaluation = json.loads(files["claims.json"])
            if evaluation["redacted"] or evaluation["contains_sample_data"]:
                raise Refusal("private_comparison")
            rows = {row["id"]: row for row in evaluation["claims"]}
        reads = {s: claims._Reads(self.snapshots[s], False) for s in SIDES}
        parts, bindings, end = [], [], 0
        for token in tokens:
            offset = token.start()
            _literal(text[end:offset], end)
            parts.append(text[end:offset])
            previous = unicodedata.normalize("NFKC", parts[-1].rstrip()[-1:])
            if (end == offset and bindings or
                    previous in {"+", "-", "−", "±"} or offset and text[offset - 1] in "._" or
                    offset and text[offset - 1].isascii() and text[offset - 1].isalnum() or
                    token.end() < len(text) and (text[token.end()] == "_" or
                    text[token.end()].isascii() and text[token.end()].isalnum())):
                raise Refusal("ambiguous_slot_boundary", offset)
            if token["pmid"]:
                ident = token["pmid"]
                citations = {s: _cite_paper(ident, self.refs[s].get(ident, []), reads[s], offset) for s in SIDES}
                value = "PMID:" + ident
                cited = [rows[t["claim"]]["premises"][int(t["index"]) - 1] for t in tokens
                         if t["claim"] in rows and t["index"] and int(t["index"]) <= len(rows[t["claim"]]["premises"])]
                binding = {"paper": ident, "receipts": citations, "association": self._paper_binding(ident, cited, offset)}
            else:
                row = rows.get(token["claim"])
                if not row:
                    raise Refusal("unknown_claim", offset)
                if row["status"] == "undetermined":
                    raise Refusal("incomplete_citation", offset)
                binding = {"claim": row["id"], "status": row["status"]}
                value = row["status"]
                if token["index"]:
                    index = int(token["index"]) - 1
                    if index >= len(row["premises"]):
                        raise Refusal("unknown_premise", offset)
                    term = row["premises"][index]
                    value = _value(term, token["part"], token["fmt"], offset)
                    binding.update(premise=index + 1, field=term["field"],
                                   receipts={s: sorted(claims.receipt_keys(term[s])) for s in SIDES})
            end = token.end()
            bindings.append({**binding, "slot": token[0], "offset": offset, "rendered": value})
            parts.append(value)
        _literal(text[end:], end)
        if not bindings:
            raise Refusal("no_slots")
        if not selected:
            raise Refusal("no_claim_slots")
        rendered = "".join(parts) + text[end:]
        files.update({"template.txt": text.encode(), "report.txt": rendered.encode()})
        for s in SIDES:
            if reads[s].batch["reads"]:
                files[s + ".papers.json"] = reads[s].finish(
                    {name: set(keys) for name, keys in reads[s].batch["citations"].items()})
        files["report.html"] = _page(rendered, bindings, rows, files, evaluation)
        info = {"format": "biomount.report.v1", "evaluation_id": summary["evaluation_id"],
                "snapshots": {s: snap.id for s, snap in self.snapshots.items()},
                "scope": "machine_grounded_slots_only", "signer": signer, "bindings": bindings,
                "declared_rules_sha256": execution.digest(self._legacy), "omitted_rules": len(self.rules) - len(selected),
                "files": {name: digest(data) for name, data in files.items()}}
        info["report_id"] = execution.digest(info)
        files["proof.json"] = json_bytes(info)
        return info, files

    @staticmethod
    def tool_schema():
        row = record_schema(claim=STRING, status={"enum": list(claims.STATUSES)}, predicates=array_of(STRING))
        return workspace_tool(
            "verify_report", "Check every declared premise using the output of report_template. "
            "A failed predicate is a valid result.",
            {"template": {"type": "string", "maxLength": LIMIT},
             "anchored": {"type": "boolean", "const": True, "default": True}},
            record_schema(report_id=STRING, evaluation_id=STRING, text=STRING,
                          scope={"const": "machine_grounded_fields"}, coverage=array_of(row), notice=STRING),
            required=("template",))

    @classmethod
    def tool_schemas(cls):
        common = {"rules_sha256": STRING, "total_premises": INTEGER}
        premise = record_schema(id=STRING, premise=INTEGER, field=STRING, label=STRING, current=STRING)
        return [
            workspace_tool(
                "list_claims", "List fixed premises and slots without evaluating them. Follow nextCursor for more.",
                {"cursor": {"type": "string", "pattern": "^[1-9][0-9]{0,5}$"}},
                record_schema(**common, claims=array_of(premise), nextCursor=STRING, optional=("nextCursor",))),
            workspace_tool(
                "report_template", "Generate a complete template for verify_report. Choose current for compact values.",
                {"layout": {"type": "string", "enum": ["sentences", "current"], "default": "sentences"}},
                record_schema(**common, template=STRING, layout={"enum": ["sentences", "current"]})),
            cls.tool_schema(),
        ]

    def _discovery(self, name, args):
        # Return only operator-selected identities and slots. The caller cannot
        # replace the rules, load a path or request a narrower evaluation.
        if not isinstance(args, dict):
            raise Refusal("expected_arguments")
        total = sum(len(rule["all"]) for rule in self.rules.values())
        result = {"rules_sha256": self.rules_sha256, "total_premises": total}
        terms = ((key, i, term) for key, rule in self.rules.items() for i, term in enumerate(rule["all"], 1))
        if name == "list_claims":
            cursor = args.get("cursor", "0")
            if (set(args) - {"cursor"} or not isinstance(cursor, str)
                    or "cursor" in args and not re.fullmatch("[1-9][0-9]{0,5}", cursor)
                    or int(cursor) >= total):
                raise Refusal("invalid_cursor")
            start = int(cursor)
            page = []
            for key, i, term in islice(terms, start, start + 48):
                page.append({"id": key, "premise": i, "field": term["field"], "label": _field_label(term),
                             "current": "{{bio:" + key + "#" + str(i) + ":" + term["field"] + ":current}}"})
            if start + len(page) < total:
                result["nextCursor"] = str(start + len(page))
            return {**result, "claims": page}
        layout = args.get("layout", "sentences")
        if set(args) - {"layout"} or layout not in ("sentences", "current"):
            raise Refusal("invalid_layout")
        lines, size = [], 0
        for key, i, term in terms:
            prefix = "{{bio:" + key + "#" + str(i) + ":"
            field = prefix + term["field"] + ":"
            current = field + "current}}"
            line = current + "\n"
            if layout == "sentences":
                line = prefix + "entity}} " + _field_label(term) + " " + field + "baseline}} → " + current + ".\n"
            size += len(line.encode())
            if size > LIMIT:
                raise Refusal("invalid_template_size", limit_bytes=LIMIT)
            lines.append(line)
        template = "".join(lines)
        _anchored_slots(template, self.rules, self.snapshots["baseline"].manifest["assembly"])
        return {**result, "template": template, "layout": layout}

    def call(self, args, *, name="verify_report"):
        try:
            if name in ("list_claims", "report_template"):
                result = self._discovery(name, args)
            else:
                if (name != "verify_report" or not isinstance(args, dict) or set(args) - {"template", "anchored"}
                        or "template" not in args or type(args.get("anchored", True)) is not bool):
                    raise Refusal("expected_template_only")
                if args.get("anchored") is False:
                    raise Refusal("strict_mode_required")
                info, files = self.render(args["template"], anchored=True)
                result = {"report_id": info["report_id"], "evaluation_id": info["evaluation_id"],
                          "text": files["report.txt"].decode(), "scope": info["scope"], "coverage": info["coverage"],
                          "notice": ANCHORED_NOTICE if info["format"] == V2 else NOTICE}
            return {"content": [{"type": "text", "text": json.dumps(result)}], "structuredContent": result}
        except Refusal as exc:
            issue = exc.issue
        except (ValueError, OSError, KeyError, TypeError):
            issue = {"code": "evidence_unavailable"}
        return {"isError": True, "content": [{"type": "text", "text": json.dumps(issue)}]}


def _run(args):
    if bool(args.baseline) != bool(args.current):
        raise Refusal("expected_baseline_and_current")
    if ((args.identity is not None) != bool(args.key or args.allowed_signers) or
            args.key and not args.out or args.allowed_signers and not args.verify):
        raise Refusal("expected_signing_or_verification_credentials")
    if args.verify and args.allowed_signers:
        root = args.verify.resolve()
        if root in args.allowed_signers.resolve().parents:
            raise Refusal("trust_root_inside_report")
    if ((args.anchored or args.legacy_slots or args.memo) and args.table) or (args.legacy_slots and args.memo):
        raise Refusal("conflicting_layouts")
    if args.legacy_slots and not (args.template or args.verify):
        raise Refusal("legacy_template_required")
    compiler = ReportCompiler(args.rules, baseline=args.baseline, current=args.current, citations=args.citations,
                              workspace=Workspace(args.workspace) if args.workspace else None)
    if args.table:
        text = compiler.table()
    elif not args.template and not args.legacy_slots:
        text = compiler.anchored_table()
    else:
        path = args.template or safe_path(args.verify.resolve(), "template.txt")
        if not path.is_file():
            raise Refusal("expected_regular_template")
        with path.open("rb") as source:
            text = source.read(LIMIT + 1).decode("utf-8")
    narrative = None
    if args.memo is not None:
        if not args.memo.is_file():
            raise Refusal("expected_regular_narrative")
        with args.memo.open("rb") as source:
            narrative = source.read(report_memo.LIMIT + 1).decode("utf-8")
    info, files = compiler.render(text, signer=args.identity, anchored=not (args.legacy_slots or args.table),
                                  narrative=narrative)
    if args.expect is not None and args.expect != info["report_id"]:
        raise Refusal("unexpected_report_id")
    if args.key:
        files["proof.sig"] = claim_signing.sign("report", files["proof.json"], args.identity, args.key)
    if args.allowed_signers:
        signature = safe_path(root, "proof.sig")
        if not signature.is_file():
            raise Refusal("expected_regular_signature")
        with signature.open("rb") as stream:
            files["proof.sig"] = stream.read(65537)
        claim_signing.verify("report", files["proof.json"], args.identity, args.allowed_signers, files["proof.sig"])
    claims.publish(files, args.out, args.verify)
    print(json.dumps({**{k: info[k] for k in ("profile", "verified_evidence_sha256", "narrative_sha256",
                                            "narrative_verified") if k in info},
                      "report_id": info["report_id"], "slots": len(info["bindings"]), "scope": info["scope"],
                      "signature": "verified" if args.allowed_signers else "created" if args.key else "unsigned"}))
    return 0


def command(argv):
    parser = argparse.ArgumentParser(prog="bm report verify", allow_abbrev=False, description=__doc__)
    sources = parser.add_mutually_exclusive_group(required=True)
    sources.add_argument("--workspace", type=Path)
    sources.add_argument("--baseline", type=Path)
    parser.add_argument("--current", type=Path)
    parser.add_argument("--rules", type=Path, required=True, help="UTF-8 .claim source or previously compiled JSON")
    parser.add_argument("--citations", type=Path, help="trusted local directory of VCV-accession.version.xml.gz files")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--anchored", action="store_true", help="require complete typed evidence (default)")
    parser.add_argument("--memo", type=Path, help="bind separate, explicitly unverified UTF-8 research notes to a strict report")
    mode.add_argument("--legacy-slots", action="store_true",
                      help="opt into local v1 templates. Only inserted fields are checked. Prose and omissions are not.")
    layout = parser.add_mutually_exclusive_group()
    layout.add_argument("--template", type=Path, help="plain UTF-8 text with explicit claim slots")
    layout.add_argument("--table", action="store_true", help="require the fixed layout for all declared premises")
    targets = parser.add_mutually_exclusive_group(required=True)
    targets.add_argument("--out", type=Path, help="new private output directory")
    targets.add_argument("--verify", type=Path, help="recompute and compare every file")
    parser.add_argument("--expect", help="independently pinned report ID")
    parser.add_argument("--identity", help="artifact signer principal")
    keys = parser.add_mutually_exclusive_group()
    keys.add_argument("--key", type=Path, help="sign the proof on creation")
    keys.add_argument("--allowed-signers", type=Path, help="require a trusted OpenSSH signature during replay")
    args = parser.parse_args(argv)
    try:
        with policy.mount("offline"):
            return _run(args)
    except Refusal as exc:
        error = exc.issue
    except (OSError, ValueError, TypeError, KeyError, OverflowError, IndexError, AttributeError, RecursionError):
        error = {"code": "invalid_evidence_or_artifact"}
    print(json.dumps({"error": error}), file=sys.stderr)
    return 2
