"""Portable action entry point. All public addresses and the wheel pin come from the action."""
from datetime import date
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tempfile
from urllib.parse import urlsplit
from urllib.request import urlopen
import zipfile

REPO = "HERRY423/Biomount"
VERSION = "0.4.1"
WHEEL = f"biomount-{VERSION}-py3-none-any.whl"
LIMIT = 1536 << 20
HEX = re.compile("[a-f0-9]{64}")


def check(ok):
    if not ok:
        raise ValueError("validation failed")


def get(url, target, limit):
    with urlopen(url, timeout=120) as response, target.open("xb") as out:
        check(response.status == 200 and urlsplit(response.url).scheme == "https")
        while chunk := response.read(1 << 20):
            check(out.tell() + len(chunk) <= limit)
            out.write(chunk)
        check(out.tell() and int(response.headers.get("Content-Length", out.tell())) == out.tell())


def unpack(archive, target):
    with zipfile.ZipFile(archive) as z:
        sizes = {"manifest.json": 4 << 20, "manifest.sigstore.json": 2 << 20}
        names = set(z.namelist())
        check(sizes.keys() <= names and len(z.infolist()) == len(names) <= 8192)
        check(sum(i.file_size for i in z.infolist()) <= LIMIT)
        (target / "objects").mkdir(parents=True)
        for item in z.infolist():
            name = item.filename
            check(name in sizes or re.fullmatch(r"objects/[a-f0-9]{64}\.parquet", name))
            check(stat.S_IFMT(item.external_attr >> 16) in (0, stat.S_IFREG))
            check(item.file_size <= sizes.get(name, 32 << 20))
            with z.open(item) as src, (target / name).open("xb") as dest:
                shutil.copyfileobj(src, dest)


def weekly(work, env):
    catalog = work / "releases.json"
    get(f"https://api.github.com/repos/{REPO}/releases?per_page=100", catalog, 8 << 20)
    tags = [r["tag_name"] for r in json.loads(catalog.read_bytes()) if not r["draft"] and not r["prerelease"]
            and re.fullmatch(r"observatory-\d{4}-\d\d-\d\d", r["tag_name"])]
    tag = max(tags)
    archive = work / "release.zip"
    get(f"https://github.com/{REPO}/releases/download/{tag}/observatory.zip", archive, LIMIT)
    target = work / "release"
    unpack(archive, target)
    check(date.fromisoformat(json.loads((target / "manifest.json").read_bytes())["observed"]).isoformat() == tag[12:])
    # Bootstrap from Cosign's embedded TUF root, independent of the release.
    execute(["cosign", "initialize"], work, dict(env, HOME=str(work)))
    root, = (work / ".sigstore/root").glob("*/targets/trusted_root.json")
    return ["--observatory", str(target), "--trusted-root", str(root), "--max-age-days", "14"]


def execute(argv, cwd, env, codes=(0,)):
    result = subprocess.run(argv, env=env, cwd=cwd, stdin=subprocess.DEVNULL, capture_output=True, timeout=600)
    check(result.returncode in codes)
    return result


def cli(work, env, public, local, wheelhouse, columnar):
    if not public and not local:
        return [sys.executable, "-I", "-m", "biomount.brief_cli"]
    expected = Path(__file__).with_name("wheel.sha256").read_text().strip()
    check(HEX.fullmatch(expected))
    wheel = work / WHEEL
    if public:
        info = work / "package.json"
        get(f"https://pypi.org/pypi/biomount/{VERSION}/json", info, 2 << 20)
        asset, = [u for u in json.loads(info.read_bytes())["urls"] if u["filename"] == WHEEL and not u["yanked"]]
        check(asset["url"].startswith("https://files.pythonhosted.org/") and asset["digests"]["sha256"] == expected)
        get(asset["url"], wheel, 16 << 20)
    else:
        shutil.copyfile(local, wheel)
    check(hashlib.sha256(wheel.read_bytes()).hexdigest() == expected)
    uvx = shutil.which("uvx")
    if public and not uvx:
        # The temporary environment is never added to the job PATH.
        install = work / "uv"
        execute([sys.executable, "-I", "-m", "pip", "--isolated", "install", "--only-binary=:all:",
                 "--no-deps", "--target", str(install), "uv==0.9.18"], work, env)
        uvx = str(install / "bin" / ("uvx.exe" if os.name == "nt" else "uvx"))
    check(uvx)
    cmd = [uvx, "--no-config", "--no-python-downloads", "--python", sys.executable, "--from", str(wheel)]
    if columnar:
        cmd.extend(["--with", "pyarrow==21.0.0", "--with", "duckdb==1.4.4"])
    if not public:
        cmd.append("--no-index")
        if wheelhouse:
            cmd.extend(["--find-links", str(Path(wheelhouse).resolve())])
    env.update(UV_CACHE_DIR=str(work / "cache"), UV_NO_BUILD="1", UV_NO_ENV_FILE="1")
    # Resolve only public software here. Never pass a study path to an online command.
    if public:
        execute([*cmd, "bm", "--help"], work, env)
    return [*cmd, "--offline", "bm"]


def main():
    def read(k):
        return os.environ.get("BM_" + k, "")

    stream, directory, pin = read("STREAM"), read("OBSERVATORY"), read("EXPECT")
    check(not (stream and directory))
    public = not (stream or directory)
    signer, private = read("REPORT_IDENTITY"), read("REPORT_KEY")
    check(bool(signer) == bool(private))
    check(not private or re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9@._+-]{0,253}", signer))
    check(not pin or HEX.fullmatch(pin))
    check(read("GATE") in ("matches", "review", "incomplete", "any"))
    check(read("PATH").lower().endswith((".vcf", ".vcf.gz", ".txt", ".md", ".markdown")))
    check(read("ASSEMBLY") in ("", "GRCh37", "GRCh38"))
    check(not public or not any(map(read, ("WHEEL", "WHEELHOUSE", "ROOT", "SIGNATURE", "IDENTITY", "ALLOWED"))))
    keep = ("PATH", "HOME", "SystemRoot", "TMPDIR", "TEMP", "TMP", "USERPROFILE", "LANG", "LOCALAPPDATA")
    env = {k: os.environ[k] for k in keep if k in os.environ}
    runner = Path(os.environ["RUNNER_TEMP"]).resolve()
    with tempfile.TemporaryDirectory(dir=runner) as tmp:
        work = Path(tmp)
        if public:
            trust = weekly(work, env)
        elif stream:
            check(pin and not any(map(read, ("ROOT", "SIGNATURE", "IDENTITY", "ALLOWED"))))
            trust = ["--stream=" + stream, "--revision=" + pin]
        else:
            trust = ["--observatory", str(Path(directory).resolve())]
            for key, flag in (("ROOT", "trusted-root"), ("ALLOWED", "allowed-signers"), ("SIGNATURE", "signature")):
                if read(key):
                    trust += ["--" + flag, str(Path(read(key)).resolve())]
            if read("IDENTITY"):
                trust += ["--identity=" + read("IDENTITY")]
        command = cli(work, env, public, read("WHEEL"), read("WHEELHOUSE"), not stream)
        if pin:
            trust += ["--expect", pin]
        env.update({k: v for k, v in os.environ.items() if k in (
            "BIOMOUNT_REFERENCE_DIR", "BIOMOUNT_DATA_DIR", "BIOMOUNT_CACHE_DIR")})
        env.update(BIOMOUNT_MODE="offline", UV_OFFLINE="1")
        cmd = [*command, "--mode", "offline"]
        audit = work / "audit"
        args = [str(Path(read("PATH")).resolve()), *trust, "--out", str(audit), "--fail-on", read("GATE")]
        if read("ASSEMBLY"):
            args.extend(["--assembly", read("ASSEMBLY")])
        if read("CLAIMS") or read("LOCK_ID"):
            check(read("CLAIMS") and HEX.fullmatch(read("LOCK_ID")))
            args += ["--claims", str(Path(read("CLAIMS")).resolve()), "--expect-lock", read("LOCK_ID")]
        result = execute([*cmd, "watch", *args], work, env, (0, 1))
        doc = json.loads(result.stdout)
        audit_id = doc["audit_id"]
        check(HEX.fullmatch(audit_id))
        report = Path(tempfile.mkdtemp(dir=runner)) / "review.html"
        build = [*cmd, "report", "build", str(audit), "--out", str(report), "--expect", audit_id]
        if private:
            # Only a local report builder receives the private key path, never the scanner.
            key = str(Path(private).resolve(strict=True))
            pub = execute(["ssh-keygen", "-y", "-f", key], work, env)
            check(pub.stdout.startswith(b"ssh-ed25519 "))
            build.extend(["--key", key, "--identity", signer])
        page = json.loads(execute(build, work, env).stdout)
        check(page["id"] == audit_id and page["signature"] == ("created" if private else "unsigned"))
        with report.open("rb") as f:
            digest = hashlib.sha256()
            while chunk := f.read(1 << 20):
                digest.update(chunk)
        check(page["sha256"] == digest.hexdigest())
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as summary:
            summary.write("### Biomount evidence check\n\n| Measure | Count |\n| --- | ---: |\n")
            for k in ("matches", "review", "uncovered", "unassessed_records", "unresolved_dependencies"):
                summary.write(f"| {k.replace('_', ' ')} | {int(doc['summary'][k])} |\n")
            if "partial_records" in doc.get("normalization", {}):
                summary.write(f"| partially assessed records | {int(doc['normalization']['partial_records'])} |\n")
            summary.write("\nUncovered identifiers require follow-up. The HTML stays on the runner.\n")
        with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as outputs:
            outputs.write(f"report-signed={str(bool(private)).lower()}\n")
            outputs.write(f"report={report}\naudit-id={audit_id}\n")
        return result.returncode


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        sys.exit("Biomount could not verify the software, feed, local input or report. Check these privately.")
