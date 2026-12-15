"""Measure source in the checkout, enforce release freezes and check the generated inventory."""

import argparse
import ast
import csv
import hashlib
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "docs/maintenance.md"
CODE = {".py", ".rs", ".R", ".pl", ".sh"}
FROZEN = re.compile(r"^(?:sandbox|omics(?:_.*)?|spatial(?:_.*)?|rna_seurat|domain_evidence|fragility)\.(?:py|R)$")
FROZEN_DIGEST = "f3fb5b93a7d02eab74dee651b2b356eaa8ec8ea57fbb594d0393b01b69df04a0"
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
    runtime = [p for p in files if p.startswith(("biomount/", "rust/"))]
    code = {p: (ROOT / p).read_bytes().replace(b"\r\n", b"\n") for p in files if Path(p).suffix in CODE}
    formats = {v for p, data in code.items() if p.startswith("biomount/") for v in FORMAT.findall(data)}
    modules = [p for p in runtime if re.fullmatch(r"biomount/[^/]+\.py", p)]
    cmds = commands(code["biomount/__main__.py"])
    routes = assignment(code["biomount/brief_cli.py"], "ROUTES")
    operations = assignment(code["biomount/claim_operations.py"], "OPERATIONS")
    if set(routes) != {"watch", "claim", "report", "serve", "data"} or len(operations) > 5:
        raise SystemExit("Use only the five public bm routes and keep experiments opt-in")
    patches = [p for p in files if p.startswith("scripts/mcpfs-patches/") and p.endswith(".patch")]
    if patches:
        raise SystemExit("Review runtime changes in the Cargo workspace")
    digest = hashlib.sha256()
    for name, data in sorted((Path(p).name, code[p]) for p in runtime if p in code and FROZEN.fullmatch(Path(p).name)):
        digest.update(name.encode() + b"\0" + hashlib.sha256(data).digest())
    if digest.hexdigest() != FROZEN_DIGEST:
        raise SystemExit("Frozen experimental sources changed: " + digest.hexdigest())
    if any(b"pyo3" in (ROOT / p).read_bytes().lower() for p in runtime if p.endswith(("Cargo.toml", ".rs"))):
        raise SystemExit("PyO3 is frozen")
    if len(formats) > 76 or len(modules) > 25 or len(cmds) > 34:
        raise SystemExit(f"Freeze exceeded ({len(formats)} formats, {len(modules)} modules, {len(cmds)} commands)")
    if len((ROOT / "README.md").read_bytes().splitlines()) >= 150:
        raise SystemExit("Keep README.md under 150 lines")
    lines = {p: len(data.splitlines()) for p, data in code.items()}
    return {"Repository files": len(files), "Runtime source lines": sum(lines.get(p, 0) for p in runtime),
            "All source lines": sum(lines.values()), "Top-level package modules": len(modules),
            "Runtime versioned identifiers": len(formats), "Long CLI commands": len(cmds),
            "Public bm routes": len(routes), "Claim operations": len(operations),
            "mcpfs patches": len(patches), "mcpfs patch lines": sum(len((ROOT / p).read_bytes().splitlines()) for p in patches)}


def upstream_tests(path):
    """Require a real fixture call in a collected test, not a comment or import."""
    for fn in ast.walk(ast.parse(path.read_bytes())):
        if not isinstance(fn, ast.FunctionDef) or not fn.name.startswith("test_"):
            continue
        if "upstream" not in {arg.arg for arg in fn.args.args}:
            continue
        if any(isinstance(call, ast.Call) and isinstance(call.func, ast.Name)
               and call.func.id == "upstream" and call.args for call in ast.walk(fn)):
            yield fn.name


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


def compare(base, files):
    original = set(git("ls-tree", "-r", "--name-only", base).decode().splitlines())
    for path in set(files) - original:
        if path.startswith("docs/") and path.endswith(".md") and path != "docs/zh/manual.md":
            if re.search("[\u4e00-\u9fff]{8,}", (ROOT / path).read_text(encoding="utf-8")):
                raise SystemExit(f"Keep new documentation in English: {path}")
    changed = set(git("diff", "--name-only", base, "--").decode().splitlines()) | (set(files) - original)
    parser = re.compile(r"biomount/(?:[^/]+/)*(?:watch_vcf|advisory_audit|clinvar_variants|capture|workflow\w*|"
                        r"variants|reference|domain_evidence|omics\w*|rna|pathways|tenx|sites|spatial\w*|"
                        r"observatory_sources|clinvar_\w*|vcv_\w*|mane|hgnc|gnomad|vep)\.py$")
    # A byte-identical move has no parser change. A renamed AND edited
    # adapter still requires a test against pinned upstream bytes.
    def changed_parser(p):
        if p not in files or not parser.fullmatch(p):
            return False
        old = [f for f in original if f.startswith("biomount/") and Path(f).name == Path(p).name]
        return len(old) != 1 or git("show", f"{base}:{old[0]}").replace(b"\r\n", b"\n") != (
            ROOT / p).read_bytes().replace(b"\r\n", b"\n")
    if any(changed_parser(p) for p in changed):
        if not any(p.startswith("tests/") and p.endswith(".py") and p in files
                   and any(upstream_tests(ROOT / p)) for p in changed):
            raise SystemExit("Exercise a pinned, unedited upstream sample in a changed test")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--base", help="trusted pull-request base commit")
    args = parser.parse_args()
    files = paths()
    check_samples()
    if args.base:
        compare(args.base, files)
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
