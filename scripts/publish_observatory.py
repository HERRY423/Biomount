"""Publish one reviewed weekly artifact from the protected GitHub workflow only."""

import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import zipfile

from biomount.feed_signature import ISSUER, LIMIT, OBSERVATORY_IDENTITY
from biomount.observatory import MAX_MANIFEST, MAX_SIZE

REPO = "HERRY423/Biomount"
GIT_REF = "refs/heads/observatory"
REGISTRY = "ghcr.io/herry423/biomount-observatory"
SIGNATURE = "manifest.sigstore.json"
OBJECT = re.compile(r"objects/[0-9a-f]{64}\.parquet")
MAX_PACK = 1536 * 1024 * 1024  # Keep the Git transfer below the hosting service's 2 GiB push limit.


def command(*args, cwd=None, stdout=subprocess.PIPE):
    env = os.environ.copy()
    if args[0] not in ("gh", "git"):
        env.pop("GH_TOKEN", None)
    if args[:2] != ("cosign", "sign-blob"):
        env.pop("ACTIONS_ID_TOKEN_REQUEST_TOKEN", None)
    return subprocess.run(args, check=True, cwd=cwd, stdout=stdout, env=env, text=True).stdout


def candidate_origin(meta, run):
    source = meta["workflow_run"]
    if not (
        run["path"] == ".github/workflows/observatory.yml"
        and run["event"] in ("schedule", "workflow_dispatch")
        and run["head_branch"] == "main" and run["head_repository"]["full_name"] == REPO
        and run["status"] == "completed" and run["conclusion"] == "success"
        and run["id"] == source["id"] and run["head_sha"] == source["head_sha"]
        and meta["name"] == f'observatory-{run["id"]}-{run["run_attempt"]}'
        and not meta["expired"] and 0 < meta["size_in_bytes"] <= MAX_PACK
    ):
        raise ValueError("expected a successful official main-branch observatory artifact")


def unpack(archive, target):
    """Accept no paths, signatures, source dumps or review files beyond the public package."""
    (target / "objects").mkdir(parents=True)
    with zipfile.ZipFile(archive) as z:
        names = z.namelist()
        if len(names) != len(set(names)) or "manifest.json" not in names:
            raise ValueError("duplicate entries or missing manifest")
        total = 0
        for item in z.infolist():
            name = item.filename
            manifest = name == "manifest.json"
            total += item.file_size
            if name == "objects/" and not item.file_size and stat.S_IFMT(item.external_attr >> 16) in (0, stat.S_IFDIR):
                continue
            if (
                (not manifest and not OBJECT.fullmatch(name))
                or stat.S_IFMT(item.external_attr >> 16) not in (0, stat.S_IFREG)
                or item.file_size > (MAX_MANIFEST if manifest else MAX_SIZE) or total > MAX_PACK
            ):
                raise ValueError("unexpected or oversized observatory artifact entry")
            with z.open(item) as src, (target / name).open("xb") as dest:
                shutil.copyfileobj(src, dest)


def download(artifact_id, release_id, target):
    def api(path):
        return json.loads(command("gh", "api", f"repos/{REPO}{path}"))

    if api("")["visibility"] != "public":
        raise ValueError("the mirror needs a public repository")
    path = f"/actions/artifacts/{artifact_id}"
    meta = api(path)
    candidate_origin(meta, api(f'/actions/runs/{meta["workflow_run"]["id"]}'))
    with tempfile.TemporaryFile() as archive:
        command("gh", "api", f"repos/{REPO}{path}/zip", stdout=archive)
        unpack(archive, target)
    # Full semantic validation is shared with recipients. Do this before keyless signing.
    command(sys.executable, "-m", "biomount.brief_cli", "--mode", "offline", "admin", "observatory",
            "verify", target, "--expect", release_id, "--require-full", stdout=None)
    manifest = json.loads((target / "manifest.json").read_bytes())
    if manifest["scope"] != "full" or set(manifest["sources"]) != {"clinvar", "mane", "hgnc", "retractions"}:
        raise ValueError("only the full public four-source projection can be released")
    return manifest["observed"]


def sign_or_check(target):
    if not (target / SIGNATURE).exists():
        command("cosign", "sign-blob", "--yes", "--oidc-provider", "github-actions",
                "--bundle", SIGNATURE, "manifest.json", cwd=target)
    bundle = json.loads((target / SIGNATURE).read_bytes())
    entries = bundle["verificationMaterial"]["tlogEntries"]
    if not entries or not all(entry["inclusionProof"]["checkpoint"]["envelope"] for entry in entries):
        raise ValueError("missing Rekor inclusion proof")
    command("cosign", "verify-blob", "--bundle", SIGNATURE, "--certificate-identity", OBSERVATORY_IDENTITY,
            "--certificate-oidc-issuer", ISSUER, "manifest.json", cwd=target)


def files(target):
    return ["manifest.json", *(f"objects/{p.name}" for p in sorted((target / "objects").iterdir()))]


def publish_git(target, release_id, repo):
    # A bare, single-branch repository. Never check out or execute anything in the data branch.
    remote = f"https://github.com/{REPO}.git"
    command("git", "init", "--bare", "--quiet", repo)

    def git(*args):
        return command("git", "-c", "credential.helper=!gh auth git-credential", *args, cwd=repo).strip()

    git("remote", "add", "origin", remote)
    git("config", "remote.origin.promisor", "true")
    git("config", "remote.origin.partialclonefilter", "blob:none")
    parent = []
    if git("ls-remote", "--heads", "origin", GIT_REF):
        git("fetch", "-q", "--depth=1", "--no-tags", "--filter=blob:none", "origin", GIT_REF)
        git("read-tree", "FETCH_HEAD")
        parent = ["-p", "FETCH_HEAD"]
    prefix = f"releases/{release_id}/"
    blobs = {name: git("hash-object", "-w", "--no-filters", target / name) for name in files(target)}
    existing = {}
    for line in git("ls-files", "--stage", "--", prefix).splitlines():
        info, path = line.split("\t")
        mode, oid, _ = info.split()
        if mode != "100644":
            raise ValueError("unexpected Git entry mode")
        existing[path[len(prefix):]] = oid
    if existing:
        # A previous attempt may have committed before the registry became available.
        # Reuse its signature only after checking the exact bytes and publisher identity.
        proof = existing.pop(SIGNATURE, None)
        if existing != blobs or not proof or int(git("cat-file", "-s", proof)) > LIMIT:
            raise ValueError("conflicting release on the observatory branch")
        with (target / SIGNATURE).open("xb") as out:
            command("git", "-c", "credential.helper=!gh auth git-credential", "cat-file", "blob", proof,
                    cwd=repo, stdout=out)
        sign_or_check(target)
        return
    sign_or_check(target)
    blobs[SIGNATURE] = git("hash-object", "-w", "--no-filters", target / SIGNATURE)
    for name, oid in blobs.items():
        git("update-index", "--add", "--cacheinfo", f"100644,{oid},{prefix}{name}")
    commit = git("-c", "user.name=github-actions[bot]", "-c", "user.email=41898282+github-actions[bot]@users.noreply.github.com",
                 "commit-tree", git("write-tree"), *parent, "-m", f"Publish observatory {release_id}")
    git("push", "origin", f"{commit}:{GIT_REF}")


def publish_registry(target, release_id, observed, layout):
    # One layer per object and a stable timestamp keep the OCI digest reproducible.
    layers = [f"{name}:application/vnd.apache.parquet" for name in files(target) if name.startswith("objects/")]
    command("oras", "push", "--oci-layout", f"{layout}:release",
            "--artifact-type", "application/vnd.biomount.observatory.v1",
            "--annotation", f"org.opencontainers.image.created={observed}T00:00:00Z",
            "--annotation", f"org.opencontainers.image.source=https://github.com/{REPO}",
            "manifest.json:application/json", f"{SIGNATURE}:application/json", *layers, cwd=target)
    digest = command("oras", "resolve", "--oci-layout", f"{layout}:release").strip()
    # Copy by digest first. This creates a repository on first use without guessing
    # whether a failed tag lookup means absence or a registry outage.
    command("oras", "cp", "--from-oci-layout", f"{layout}@{digest}", REGISTRY)
    if release_id not in command("oras", "repo", "tags", REGISTRY).splitlines():
        command("oras", "tag", f"{REGISTRY}@{digest}", release_id)
    if command("oras", "resolve", f"{REGISTRY}:{release_id}").strip() != digest:
        raise ValueError("conflicting registry release")
    anonymous = layout.parent / "anonymous.json"
    anonymous.write_text('{"auths":{}}')
    if command("oras", "resolve", "--registry-config", anonymous, f"{REGISTRY}:{release_id}").strip() != digest:
        raise ValueError("public registry digest mismatch")
    print(f"{REGISTRY}@{digest}")


def release_archive(target, archive):
    """Reproducible GitHub asset. Keep provider receipts and all local inputs out."""
    with zipfile.ZipFile(archive, "x") as z:
        for name in [*files(target), SIGNATURE]:
            if name not in ("manifest.json", SIGNATURE) and not OBJECT.fullmatch(name):
                raise ValueError("unexpected asset name")
            path = target / name
            if not path.is_file() or path.is_symlink():
                raise ValueError("expected regular verified files")
            entry = zipfile.ZipInfo(name)
            entry.external_attr = (stat.S_IFREG | 0o644) << 16
            with path.open("rb") as src, z.open(entry, "w") as dst:
                shutil.copyfileobj(src, dst)
    if archive.stat().st_size > MAX_PACK:
        raise ValueError("oversized observatory asset")


def publish_release(target, release_id, observed):
    import filecmp
    tag = "observatory-" + observed
    archive = target.parent / "observatory.zip"
    release_archive(target, archive)
    # Never replace an existing asset, even on retry.
    tags = json.loads(command("gh", "release", "list", "--repo", REPO, "--limit", "100", "--json", "tagName"))
    if not any(row["tagName"] == tag for row in tags):
        command("gh", "release", "create", tag, "--repo", REPO, "--target", os.environ["GITHUB_SHA"],
                "--latest=false", "--title", tag, "--notes", f"Signed public observation {release_id}", archive)
    downloaded = target.parent / "received.zip"
    command("gh", "release", "download", tag, "--repo", REPO, "--pattern", archive.name, "--output", downloaded)
    if not filecmp.cmp(archive, downloaded, shallow=False):
        raise ValueError("conflicting observatory release asset")


def main():
    artifact, ident = os.environ["ARTIFACT_ID"], os.environ["RELEASE_ID"]
    if not (os.environ.get("GITHUB_EVENT_NAME") == "workflow_dispatch"
            and "https://github.com/" + os.environ.get("GITHUB_WORKFLOW_REF", "") == OBSERVATORY_IDENTITY
            and re.fullmatch("[1-9][0-9]*", artifact) and re.fullmatch("[0-9a-f]{64}", ident)):
        raise ValueError("expected a reviewed release ID and artifact in the official publishing workflow")
    with tempfile.TemporaryDirectory() as work:
        root = Path(work).resolve()
        target = root / "candidate"
        observed = download(artifact, ident, target)
        publish_git(target, ident, root / "mirror.git")
        publish_registry(target, ident, observed, root / "layout")
        publish_release(target, ident, observed)


if __name__ == "__main__":
    main()
