"""Explicit research notes. The strict ledger is the only source of checked measurements."""

from html import escape
import json
import re
import unicodedata

PROFILE = "annotated_memo"
SCOPE = "verified_evidence_only"
LIMIT = 65536
_SYMBOL = re.compile(r"(?:[A-Za-z0-9][A-Za-z0-9._-]{0,79}@?|HGNC:[1-9][0-9]{0,11})")
# Treat decisions and measurements about selected entities as evidence-only,
# even when the author seems to have copied a true number or classification.
_DECISION = re.compile(
    r"(?<![a-z])(?:likely[ -]?)?(?:benign|pathogenic|oncogenic|deleterious|vus|"
    r"uncertain significance|conflicting|retracted|reinstated|(?:un)?supported|refuted|confirmed|"
    r"still[ _-]holds|false|true|passed|failed|significant|(?:un)?changed|(?:in|de)creas(?:e|ed|es|ing)|"
    r"(?:up|down)[ _-]?regulat(?:ed|ion)|(?:is|was|went|moved) (?:up|down)|"
    r"higher|lower|rose|risen|fell|fallen|dropped|declined|"
    r"positive|negative|absent|not detected|tolerated|(?:probably |possibly )?damaging)(?![a-z])"
    r"|[↑↓↗↘]|良性|致病|致癌|意[义義]未明|撤稿|撤回|[显顯]著|[上下][调調]|升高|降低|下降|上升|"
    r"增加|[减減]少|不[变變]|支持|[证證][实實]|[阳陽阴陰]性")
_METRIC = re.compile(
    r"(?<![a-z])(?:stars?|submitters?|allele (?:frequency|number|count)|af|faf95|popmax|"
    r"log2(?:fc| fold change| cpm)|fold change|[pq][ _-]?value|loeuf|pli|sift|polyphen|clnsig)(?![a-z])"
    r"|(?<![a-z])[pq]\s*[=:<>≤≥]|[★☆⭐]|星[级級]|等位基因[频頻]率|倍数变化|提交者")
_FIGURE = re.compile(r"(?<![a-z0-9])(?:fig(?:ure)?\.?|table|图|表)\s*[1-9][0-9]{0,2}[a-z]?(?![a-z0-9]|[.,]\d)")
_ID = re.compile(r"(?<![a-zA-Z0-9])(?:(?:VCV|ENST|N[MR]_)\d+\.\d+|[a-zA-Z][a-zA-Z0-9]*)(?![a-zA-Z0-9])")
_EMPHASIS = re.compile(r"[*_`~]+")
_DASHES = str.maketrans("‐‑–—−", "-----")
_COUNTS = re.compile(r"\b(?:AC|AN)(?:\s*(?:[=:<>≤≥]|\d)|\s+(?:was|is|of)\s+\d)")
_SPACED = re.compile(r"(?<![a-z0-9])(?:[a-z] )+[a-z](?![a-z0-9])|(?<=[\u3400-\u9fff]) (?=[\u3400-\u9fff])")
_COUNT = r"(?:zero|one|two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|hundred|thousand)"
_NUMBER = re.compile(
    r"[\d%‰‱★☆⭐]|(?<![a-z])" + _COUNT + r"[ -]*(?:stars?|fold|submitters?|submissions?|percent|votes?)"
    r"|(?:[=:]|\bstars? )\s*" + _COUNT + r"(?![a-z])"
    r"|\b(?:is|was|had|has|of|to|at) " + _COUNT + r"(?=$|[.,)%])"
    r"|[零〇一二三四五六七八九十百千万两兩]+(?:星|倍|名提交者)|(?:星[级級]|为|為|是|至|=|:)\s*[零〇一二三四五六七八九十两兩]")
_GRADE = re.compile(r"(?:clnsig|class(?:ified)? as|classification|[=:→])\s*(?:[=:]\s*)?(?:p|b|lp|lb)(?![a-z])"
                    r"|\b(?:is|was) (?:p|b|lp|lb)(?=$|[.,)])")
_ACCESSION = re.compile(r"(?<![a-z0-9])(?P<kind>pmid|vcv|variation[ _-]?id|hgnc)\s*[:#-]?\s*0*(?P<id>[1-9]\d*)")
_LOCUS = re.compile(
    r"(?<![a-z0-9])(?:chr)?([0-9]{1,2}|x|y|mt)[:-](\d+)[ :_-]([acgt]+)\s*[-:>]\s*([acgt]+)(?![a-z])")


def symbols(snapshots, bindings):
    """Read aliases only from the selected public records on both frozen sides."""
    ids = {}
    for binding in bindings:
        term = binding["predicate"]
        if term["record"].startswith(("variant/", "gene/")):
            ids.setdefault(term["record"], set()).add(term.get("variation_id"))
    result = set()
    for path, selected in ids.items():
        for snap in snapshots.values():
            record = json.loads(snap.read(path)[1])
            gene = record.get("gene")
            if isinstance(gene, dict):
                names = (gene.get("symbol"), gene.get("hgnc_id"), gene.get("ensembl_gene_id"))
                for key in ("aliases", "prev_symbol"):
                    if isinstance(gene.get(key), list):
                        names += tuple(gene[key])
                result.update(g for g in names if isinstance(g, str) and _SYMBOL.fullmatch(g))
            if not path.startswith("variant/"):
                continue
            # VEP-only annotations may not have a ClinVar row at all.
            results = record.get("results")
            if isinstance(results, list) and results and isinstance(results[0], dict):
                for transcript in results[0].get("transcripts") or ():
                    if not isinstance(transcript, dict):
                        continue
                    name = transcript.get("gene_symbol")
                    if isinstance(name, str) and _SYMBOL.fullmatch(name):
                        result.add(name)
            for row in (record.get("clinvar_variants") or {}).get("rows", []):
                if isinstance(row.get("genes"), list) and (None in selected or row.get("variation_id") in selected):
                    result.update(g for g in row["genes"] if isinstance(g, str) and _SYMBOL.fullmatch(g))
    return sorted(result)


def _terms(bindings, aliases, labels):
    entities = set(aliases)
    metrics = set()
    for binding in bindings:
        term = binding["predicate"]
        path = term["record"].split("/")
        if path[0] == "gene":
            entities.add(path[1])
        elif path[0] == "variant":
            entities.add(path[2])
        if "variation_id" in term:
            entities.update((f'VCV{term["variation_id"]:09d}', "VCV" + str(term["variation_id"])))
        for ident in (binding.get("paper"), term.get("pmid")):
            if ident:
                entities.update((str(ident), "PMID" + str(ident)))
        for k in ("feature_id", "transcript", "vrs_id"):
            if term.get(k):
                entities.add(str(term[k]))
        if isinstance(term.get("row"), dict):
            entities.update(v for v in term["row"].values() if isinstance(v, str))
        entities.add(binding["claim_id"])
        metrics.update([term["field"], labels[term["field"]]])
        if "predicate" in term:
            metrics.add(term["predicate"]["column"])
    return {_fold(s) for s in entities if s}, {_fold(s) for s in metrics if s}


def _fold(text):
    # Match the displayed words even with non-breaking whitespace, fullwidth
    # forms, combining marks or a typographic hyphen. Keep the source intact.
    folded = unicodedata.normalize("NFKD", text).casefold()
    folded = "".join(c for c in folded if unicodedata.category(c) != "Mn")
    return " ".join(folded.translate(_DASHES).split())


def _tokens(forms):
    tokens = set()
    for form in forms:
        tokens.update(re.findall(r"[a-z0-9]+(?:[._:-][a-z0-9]+)*", form))
        tokens.update(re.findall(r"[a-z0-9]+(?:-[a-z0-9]+)*", form))
        tokens.update(re.findall(r"[a-z0-9]+", form))
        for match in _ACCESSION.finditer(form):
            prefix = {"pmid": "pmid", "hgnc": "hgnc:"}.get(match["kind"], "vcv")
            tokens.add(prefix + match["id"])
        tokens.update("-".join(m.groups()) for m in _LOCUS.finditer(form))
    return tokens


def check(note, bindings, aliases, labels, refuse):
    """A bounded lexical guard, not a factual or semantic endorsement of prose."""
    if (not isinstance(note, str) or len(note) > LIMIT or not note.strip()
            or len(note.encode(errors="surrogatepass")) > LIMIT):
        raise refuse("invalid_narrative_size")
    if not (isinstance(aliases, list) and len(aliases) <= 65536
            and all(isinstance(s, str) and _SYMBOL.fullmatch(s) for s in aliases)
            and aliases == sorted(set(aliases))):
        raise refuse("invalid_memo_symbols")
    for i, char in enumerate(note):
        if (char == "\r" and note[i:i+2] == "\r\n") or char in "\n\t":
            continue
        if not char.isprintable() and unicodedata.category(char) != "Zs":
            raise refuse("control_character", i, source="narrative")
    visible = unicodedata.normalize("NFKC", note)
    text = _fold(visible)
    if "{{" in text or "}}" in text:
        raise refuse("slot_in_narrative", source="narrative")
    # Emphasis and line breaks must not split an identifier from its conclusion.
    entities, metrics = _terms(bindings, aliases, labels)
    normalized = {text, _EMPHASIS.sub("", text), " ".join(_EMPHASIS.sub(" ", text).split())}
    joined = _fold(re.sub(r"[\r\n]+", "", visible))
    normalized.add(_SPACED.sub(lambda m: m[0].replace(" ", ""), _EMPHASIS.sub("", joined)))
    tokens = _tokens(normalized)
    # Some selectors (e.g. VRS IDs, names with punctuation, non-Latin
    # features) are not sequences of the ASCII tokens above.
    bound = bool(entities & tokens or any(
        alias in form and re.search(r"(?<![a-z0-9])" + re.escape(alias) + r"(?![a-z0-9])", form)
        for alias in entities if not (alias.isascii() and alias.isalnum()) for form in normalized))
    measured = bool(metrics & tokens or any(_METRIC.search(form) for form in normalized)
                    or _COUNTS.search(visible) or any(label in text for label in metrics if " " in label))
    if not (bound or measured):
        return
    # Gene symbols, figure references and field labels may contain digits.
    # Apply the same emphasis removal to approved symbols such as C4A_2.
    identifiers = {_EMPHASIS.sub("", name) for name in entities}

    def mask(match):
        token = match[0].casefold()
        if token in identifiers or token in ("log2", "log2fc", "faf95"):
            return " "
        symbol = re.fullmatch(r"([A-Z]{2,})[0-9]+[A-Z0-9]*", match[0])
        if (symbol and not _METRIC.match(token)
                and symbol[1] not in {"AN", "AC", "STAR", "SCORE", "GRADE", "RANK", "COUNT", "STATUS"}):
            return " "
        return match[0]

    # Recognize a compound symbol as a whole. Never exempt an adjacent
    # measurement merely because its prefix matches a selected gene.
    plain = _EMPHASIS.sub("", visible).translate(_DASHES)
    plain = re.sub(r"(?<![A-Za-z0-9])[A-Za-z][A-Za-z0-9]*(?:[.-][A-Za-z0-9]+)+@?",
                   lambda m: " " if m[0].casefold() in identifiers else m[0], plain)
    raw = _fold(_ID.sub(mask, plain))
    if (any(_DECISION.search(form) or _GRADE.search(form) for form in normalized)
            or _NUMBER.search(_FIGURE.sub(" ", raw)) or any(unicodedata.category(c) == "Nl" for c in note)):
        raise refuse("contradiction_in_narrative", source="narrative", repair="use_strict_evidence_slots")


CSS = """
.prose{margin:1.2rem 0 1.8rem;padding:1rem 1.25rem;border-left:5px solid #aa5400;
background:#fff3d2;color:#653500;overflow-wrap:anywhere}
.prose strong{letter-spacing:.08em;font-size:.85rem;color:#753600}
.prose p{margin:.5rem 0;color:inherit}.prose .notes{white-space:pre-wrap;line-height:1.6}
.prose code{display:block;font-size:.76rem;margin-top:.75rem}
.ledger{background:#e7f4ee;color:#154f3f;border-left:5px solid #28745c;margin-bottom:1.3rem}
"""


def section(note, digest):
    # Keep Markdown as literal text. Never interpret links, embedded HTML or scripts.
    text = escape(note.replace("\r\n", "\n"))
    return (f'<section class="prose"><strong>UNVERIFIED PROSE</strong>'
            f'<p>Author notes require independent review. Hashes and signatures authenticate bytes only.</p>'
            f'<div class="notes" id="narrative" dir="auto">{text}</div>'
            f'<code>Narrative SHA-256 · {digest}</code></section>')
