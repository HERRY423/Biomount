"""Measure source in the checkout, enforce release freezes and check the generated inventory."""

import argparse
import ast
import csv
import hashlib
from pathlib import Path
import posixpath
import re
import subprocess
import sys
import tempfile
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/maintenance.md"
CODE = {".py", ".rs", ".R", ".pl", ".sh"}
FROZEN = re.compile(r"^(?:sandbox|omics(?:_.*)?|spatial(?:_.*)?|rna(?:_.*)?|pathways|tenx|domain_evidence|fragility)\.(?:py|R)$")
FROZEN_DIGEST = "b3d7547c46c885ba1e25deaccc0939ecce7764320b0a55b90d9b77635d310be5"
FORMAT = re.compile(rb"\bbiomount\.[A-Za-z0-9_.-]+\.v[0-9]+\b")


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def paths():
    # Include new files locally, exclude ignored build products and deleted paths.
    raw = git("ls-files", "-co", "--exclude-standard", "-z").decode().split("\0")
    return sorted({p for p in raw if p and (ROOT / p).is_file()})


def assignment(data, name):
    node, = [n.value for n in ast.parse(data).body if isinstance(n, ast.Assign)
             and any(isinstance(t, ast.Name) and t.id == name for t in n.targets)]
    return ast.literal_eval(node)


def commands(data):
    names = set()
    for n in ast.walk(ast.parse(data)):
        if isinstance(n, ast.Compare) and isinstance(n.left, ast.Name) and n.left.id == "cmd":
            names.update(s.value for s in ast.walk(n.comparators[0]) if isinstance(s, ast.Constant)
                         and isinstance(s.value, str) and not s.value.startswith("-"))
    return names


def metrics(files):
    runtime = [p for p in files if p.startswith(("biomount/", "rust/", "biomount_reference_stats/"))]
    code = {p: (ROOT / p).read_bytes().replace(b"\r\n", b"\n") for p in files if Path(p).suffix in CODE}
    formats = {v for p in runtime if p in code for v in FORMAT.findall(code[p])}
    modules = [p for p in runtime if re.fullmatch(r"biomount/[^/]+\.py", p)]
    cmds = commands(code["biomount/__main__.py"])
    routes = assignment(code["biomount/brief_cli.py"], "ROUTES")
    operations = assignment(code["biomount/claim_operations.py"], "OPERATIONS")
    support = assignment(code["biomount/brief_cli.py"], "SUPPORT")
    if (tuple(routes) != ("init", "lock", "cite", "claim", "verify", "watch", "trace", "publish")
            or set(support) != {"serve", "pack", "report", "data"} or len(operations) > 5):
        raise SystemExit("Use only the eight study routes and keep experiments opt-in")
    patches = [p for p in files if p.startswith("scripts/mcpfs-patches/") and p.endswith(".patch")]
    if patches:
        raise SystemExit("Review runtime changes in the Cargo workspace")
    digest = hashlib.sha256()
    for name, data in sorted((Path(p).name, code[p]) for p in runtime if p in code and FROZEN.fullmatch(Path(p).name)):
        digest.update(name.encode() + b"\0" + hashlib.sha256(data).digest())
    if digest.hexdigest() != FROZEN_DIGEST:
        raise SystemExit("Frozen experimental sources changed: " + digest.hexdigest())
    if any(b"pyo3" in (ROOT / p).read_bytes().lower() for p in files if p.endswith(("Cargo.toml", ".rs"))):
        raise SystemExit("PyO3 is frozen")
    if len(formats) > 76 or len(modules) > 25 or len(cmds) > 34:
        raise SystemExit(f"Freeze exceeded ({len(formats)} formats, {len(modules)} modules, {len(cmds)} commands)")
    if len((ROOT / "README.md").read_bytes().splitlines()) >= 150:
        raise SystemExit("Keep README.md under 150 lines")
    lines = {p: len(data.splitlines()) for p, data in code.items()}
    return {"Repository files": len(files), "Runtime source lines": sum(lines.get(p, 0) for p in runtime),
            "Core Python lines": sum(n for p, n in lines.items() if p.startswith("biomount/") and p.endswith(".py")),
            "Optional statistics lines": sum(n for p, n in lines.items() if p.startswith("biomount_reference_stats/")),
            "All source lines": sum(lines.values()), "Top-level package modules": len(modules),
            "Runtime versioned identifiers": len(formats), "Long CLI commands": len(cmds),
            "Public bm routes": len(routes), "Claim operations": len(operations),
            "mcpfs workspace files": sum(p.startswith("rust/mcpfs/") for p in files),
            "mcpfs patches": len(patches), "mcpfs patch lines": sum(len((ROOT / p).read_bytes().splitlines()) for p in patches)}


def upstream_tests(data):
    """Return pytest names for selection and executable test fingerprints for review."""
    if b"upstream" not in data:
        return
    for fn in ast.parse(data).body:
        if not isinstance(fn, ast.FunctionDef) or not fn.name.startswith("test_"):
            continue
        if "upstream" not in {arg.arg for arg in fn.args.args}:
            continue
        if any(isinstance(call, ast.Call) and isinstance(call.func, ast.Name)
               and call.func.id == "upstream" and call.args for call in ast.walk(fn)):
            name, fn.name = fn.name, "_"
            if ast.get_docstring(fn, clean=False) is not None:
                del fn.body[0]
            yield name, ast.dump(fn)


def verify_cases(tests, cases, pins):
    # A parametrized test can contribute many rows. Row counts alone cannot
    # tell whether an unrelated adapter was silently deselected.
    found, opened = set(), set()
    for case in cases:
        path = case.get("classname", "").replace(".", "/") + ".py"
        name = case.get("name", "").split("[", 1)[0]
        found.add(f"{path}::{name}")
        hashes = {p.get("value") for p in case.findall("properties/property[@name='upstream_sha256']")}
        if (not hashes or hashes - pins or
                any(case.find(k) is not None for k in ("skipped", "failure", "error"))):
            raise SystemExit(f"{path}::{name} must pass and read a pinned upstream sample")
        opened.update(hashes)
    if set(tests) != found or opened != pins:
        raise SystemExit(f"Upstream coverage differs. Tests: {sorted(set(tests) ^ found)}, "
                         f"unread samples: {sorted(pins - opened)}")


def exercise_samples(files, pins):
    tests = [f"{p}::{name}" for p in files if re.fullmatch(r"tests/(?:.*/)?test_\w+\.py", p)
             for name, _ in upstream_tests((ROOT / p).read_bytes())]
    if not tests:
        raise SystemExit("No upstream tests found")
    with tempfile.TemporaryDirectory() as temp:
        log = Path(temp) / "upstream.xml"
        subprocess.run([sys.executable, "-m", "pytest", "-q", "--junitxml", str(log), *tests],
                       cwd=ROOT, check=True)
        verify_cases(tests, ElementTree.parse(log).findall(".//testcase"), pins)


def check_samples():
    root = ROOT / "tests/upstream"
    with (root / "sources.tsv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows or len(set(r["file"] for r in rows)) != len(rows):
        raise SystemExit("Missing or duplicate upstream sample manifest entries")
    for r in rows:
        folder = ROOT / "biomount/data/citations" if r["file"].endswith(".xml.gz") else root
        path, license_path = folder / r["file"], root / r["license"]
        if (not r["source"].startswith("https://") or
                path.parent != folder or license_path.parent != root or
                any(p.is_symlink() or not p.is_file() for p in (path, license_path)) or
                hashlib.sha256(path.read_bytes()).hexdigest() != r["sha256"]):
            raise SystemExit(f"Missing, changed or unlicensed upstream sample: {path.name}")
    return {r["sha256"] for r in rows}


def relocated_links(markdown, source, destination, moves):
    """Allow only the relative path changes needed to preserve the same targets."""
    def rebase(match):
        href = match.group(1)
        target = posixpath.normpath(posixpath.join(posixpath.dirname(source), href))
        relative = posixpath.relpath(moves.get(target, target), posixpath.dirname(destination))
        return "](" + relative

    return re.sub(r"\]\(((?!/)[^\s#:)]+)(?=[#)])", rebase, markdown)


def check_new_docs(base, original, files):
    added = {f for f in set(files) - original if f.startswith("docs/") and f.endswith(".md")}
    # Only unchanged moves qualify. Copies and additions under internal/
    # still go through the same language check as other new documentation.
    removed = original - set(files)
    moves = {}
    for path in sorted(added):
        if posixpath.dirname(path) in {"docs/internal", "docs/zh"}:
            name = posixpath.basename(path)
            source = name if name == "PRODUCT_ANALYSIS.md" else "docs/" + name
            if source in removed:
                moves[source] = path
    prior = {dest: old for old, dest in moves.items()}
    for path in sorted(added - {"docs/zh/manual.md"}):
        body = (ROOT / path).read_text(encoding="utf-8")
        if not re.search("[\u4e00-\u9fff]{8,}", body):
            continue
        if path in prior:
            old = git("show", f"{base}:{prior[path]}").decode().replace("\r\n", "\n")
            if relocated_links(old, prior[path], path, moves) == body:
                continue
        raise SystemExit(f"Keep new documentation in English: {path}")


def compare(base, files):
    original = set(git("ls-tree", "-r", "--name-only", base).decode().splitlines())
    check_new_docs(base, original, files)
    changed = set(git("diff", "--name-only", base, "--").decode().splitlines()) | (set(files) - original)
    parser = re.compile(
        r"(?:biomount|scripts)/(?:[^/]+/)*(?:(?:adapters|parsers|providers)/.+|\w*(?:adapter|parser|provider)\w*|"
        r"radar\w*|delta_shards|study_tables|native_packs|unified|linked_study|observed_facts|evidence_session|session_review|watch_vcf|advisory_audit|capture|(?:workflow|nextflow|nfcore|snakemake)\w*|variants|reference|domain_evidence|omics\w*|"
        r"rna\w*|pathways|tenx|sites|spatial\w*|observatory(?:_sources|_inputs)?|columnar|clinvar_\w*|"
        r"vcv_\w*|mane|hgnc|gnomad|vep|assemblies|local_knowledge|sources|pubmed|indexes|callability|"
        r"selected_reader|review_tables|review_workbook|review_mapping|review_suggest|review_import|report_sources|report_rules|report_extract|report_coverage|report_language|report_semantics|report_revision|report_symbols|report_scope|report_proposals|report_delivery|vcf_projection|arrays|catalog|inciteful_capture|literature|projections|updates|vep_worker)\.(?:py|R|pl)")
    test = re.compile(r"tests/(?:.*/)?test_\w+\.py")
    # Moving an unchanged reader into a different source group is safe.
    def changed_parser(p):
        if p not in files or not parser.fullmatch(p):
            return False
        old = [f for f in original if parser.fullmatch(f) and Path(f).name == Path(p).name]
        return len(old) != 1 or git("show", f"{base}:{old[0]}").replace(b"\r\n", b"\n") != (
            ROOT / p).read_bytes().replace(b"\r\n", b"\n")
    if any(changed_parser(p) for p in changed):
        # Compare across files so that copying or renaming an old test cannot
        # satisfy this check. Keep parametrization, which can add real inputs.
        prior = {sig for p in original if test.fullmatch(p)
                 for _, sig in upstream_tests(git("show", f"{base}:{p}"))}
        if not any(sig not in prior for p in changed if p in files and test.fullmatch(p)
                   for _, sig in upstream_tests((ROOT / p).read_bytes())):
            raise SystemExit("Exercise a pinned, unedited upstream sample in a changed test")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--test-samples", action="store_true", help="run and check every upstream fixture case")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--base", help="trusted pull-request base commit")
    args = parser.parse_args()
    files = paths()
    pins = check_samples()
    if args.base:
        compare(args.base, files)
    if args.test_samples:
        exercise_samples(files, pins)
    table = "\n".join(f"| {key} | {value:,} |" for key, value in metrics(files).items())
    original = DOC.read_text(encoding="utf-8")
    start, end = "<!-- inventory -->", "<!-- /inventory -->"
    before, tail = original.split(start)
    _, after = tail.split(end)
    expected = before + start + "\n\n| Measure | Count |\n| --- | ---: |\n" + table + "\n\n" + end + after
    print(table)
    if args.write:
        DOC.write_text(expected, encoding="utf-8")
    elif expected != original:
        raise SystemExit("Inventory drift. Run python scripts/check_surface.py --write and review the diff.")


if __name__ == "__main__":
    main()
