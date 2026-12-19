"""Publish one reviewed weekly artifact from the protected GitHub workflow only."""

from datetime import date, datetime, timezone
import filecmp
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
import zipfile

from biomount.execution import digest
from biomount.feed_signature import ISSUER, LIMIT, OBSERVATORY_IDENTITY
from biomount.feed_sync import MAX_FILES, MAX_PACK, MAX_ROLLING, SIGNATURE, rolling_bytes
from biomount.observatory import FORMAT, INPUTS, MAX_MANIFEST, MAX_SIZE, _continuity
from biomount.projects import json_bytes
from scripts.observatory_inputs import MAX_CANDIDATE

REPO = "HERRY423/Biomount"
GIT_REF = "refs/heads/observatory"
REGISTRY = "ghcr.io/herry423/biomount-observatory"
OBJECT = re.compile(r"objects/[0-9a-f]{64}\.parquet")
INDEX = "rolling.json"
ASSET = "observatory.zip"
RADAR_PROOF = "radar.sigstore.json"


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
        if (len(names) != len(set(names)) or "manifest.json" not in names
                or len(names) - names.count("objects/") + 1 > MAX_FILES):
            raise ValueError("duplicate entries, missing manifest or too many shards for signed sync")
        total = 0
        for item in z.infolist():
            name = item.filename
            if item.orig_filename != name or item.flag_bits & 1:
                raise ValueError("invalid artifact name or encrypted entry")
            manifest = name == "manifest.json"
            total += item.file_size
            if name == "objects/" and not item.file_size and stat.S_IFMT(item.external_attr >> 16) in (0, stat.S_IFDIR):
                continue
            if (
                (not manifest and not OBJECT.fullmatch(name))
                or stat.S_IFMT(item.external_attr >> 16) not in (0, stat.S_IFREG)
                or not 0 < item.file_size <= (MAX_MANIFEST if manifest else MAX_SIZE) or total > MAX_PACK
            ):
                raise ValueError("unexpected or oversized observatory artifact entry")
            with z.open(item) as src, (target / name).open("xb") as dest:
                shutil.copyfileobj(src, dest)


def _sha256(stream):
    checksum = hashlib.sha256()
    for block in iter(lambda: stream.read(1 << 20), b""):
        checksum.update(block)
    return checksum.hexdigest()


def download(artifact_id, release_id, target, *, require_digest=False):
    def api(path):
        return json.loads(command("gh", "api", f"repos/{REPO}{path}"))

    if api("")["visibility"] != "public":
        raise ValueError("the mirror needs a public repository")
    path = f"/actions/artifacts/{artifact_id}"
    meta = api(path)
    candidate_origin(meta, api(f'/actions/runs/{meta["workflow_run"]["id"]}'))
    with tempfile.TemporaryFile() as archive:
        command("gh", "api", f"repos/{REPO}{path}/zip", stdout=archive)
        size = archive.seek(0, 2)
        archive.seek(0)
        if (not 0 < size <= MAX_PACK or ((require_digest or "digest" in meta) and
                (size != meta["size_in_bytes"] or meta.get("digest") != "sha256:" + _sha256(archive)))):
            raise ValueError("downloaded artifact size or SHA-256 differs from the official Actions receipt")
        unpack(archive, target)
    # Full semantic validation is shared with recipients. Do this before keyless signing.
    command(sys.executable, "-m", "biomount.brief_cli", "--mode", "offline", "data", "observatory",
            "verify", target, "--expect", release_id, "--require-full", stdout=None)
    manifest = json.loads((target / "manifest.json").read_bytes())
    if manifest["scope"] != "full" or set(manifest["sources"]) != set(INPUTS):
        raise ValueError("only the full public four-source projection can be released")
    return manifest["observed"]


def check_signature(target, proof=SIGNATURE, document="manifest.json"):
    if not 0 < (target / proof).stat().st_size <= LIMIT:
        raise ValueError("invalid Sigstore bundle size")
    bundle = json.loads((target / proof).read_bytes())
    entries = bundle["verificationMaterial"]["tlogEntries"]
    if (not bundle.get("messageSignature") or not isinstance(entries, list) or not entries
            or not all(entry["inclusionProof"]["checkpoint"]["envelope"] for entry in entries)):
        raise ValueError("missing Rekor inclusion proof")
    command("cosign", "verify-blob", "--bundle", proof, "--certificate-identity", OBSERVATORY_IDENTITY,
            "--certificate-oidc-issuer", ISSUER, document, cwd=target)


def sign_or_check(target):
    if not (target / SIGNATURE).exists():
        command("cosign", "sign-blob", "--yes", "--oidc-provider", "github-actions",
                "--bundle", SIGNATURE, "manifest.json", cwd=target)
    check_signature(target)


def files(target):
    return ["manifest.json", *(f"objects/{p.name}" for p in sorted((target / "objects").iterdir()))]


def release_catalog():
    """List all dated assets, including drafts from interrupted uploads."""
    query = ('.[] | select(.tag_name | startswith("observatory-")) | '
             '{tag_name, draft, prerelease, body: (.body // ""), '
             'assets: [.assets[] | {name, size, state}]} | @json')
    raw = command("gh", "api", "--paginate", "--jq", query, f"repos/{REPO}/releases?per_page=100")
    catalog = {}
    for line in raw.splitlines():
        row = json.loads(line)
        tag = re.fullmatch(r"observatory-(\d{4}-\d\d-\d\d)", row["tag_name"])
        if not tag:
            continue
        if tag[1] in catalog:
            raise ValueError("ambiguous dated observatory release")
        catalog[tag[1]] = row
    return catalog


def rolling_history(observed, release_id, catalog):
    """Bracket the earliest queryable month. Never invent weeks across a gap."""
    latest = date.fromisoformat(observed)
    start = date(latest.year - int(latest.month < 12), latest.month % 12 + 1, 1)
    entries = [{"observed": observed, "release_id": release_id}]
    for label in sorted(catalog, reverse=True):
        prior = date.fromisoformat(label)
        row = catalog[label]
        if prior > latest:
            raise ValueError("refusing to publish behind a newer observation")
        # Advancing past an interrupted publication would make that draft
        # impossible to resume, even when more than a week has elapsed.
        if row["draft"] and label != observed:
            raise ValueError("complete the previous weekly publication before continuing")
        if (latest - prior).days > 7:
            print(f"Weekly gap after {label}. Historical coverage starts at {latest.isoformat()}.")
            break
        # The original notes line is a locator only. The signed Git manifest
        # must independently authenticate both the date and the digest.
        match = re.fullmatch(r"Signed public observation ([a-f0-9]{64})", row["body"].partition("\n")[0].strip())
        if not match or row["prerelease"]:
            raise ValueError("unexpected weekly release identity or status")
        if label == observed:
            if match[1] != release_id:
                raise ValueError("conflicting release for this date")
            continue
        archives = [a for a in row["assets"] if a["name"] == ASSET]
        if (len(archives) != 1 or archives[0]["state"] != "uploaded"
                or not 0 < archives[0]["size"] <= MAX_PACK):
            raise ValueError("complete the previous weekly publication before continuing")
        entries.append({"observed": label, "release_id": match[1]})
        latest = prior
        if latest <= start or len(entries) == MAX_ROLLING:
            break
    return list(reversed(entries))


def prepare_index(target, release_id, observed, catalog):
    """Reject unpublishable candidates before requesting any signature or writing a mirror."""
    if date.fromisoformat(observed) > datetime.now(timezone.utc).date():
        raise ValueError("future observation")
    sources = json.loads((target / "manifest.json").read_bytes())["sources"]
    if not (sources["clinvar"].get("allele_projection") and sources["retractions"].get("current_events")):
        raise ValueError("expected a current allele projection and current retraction events")
    names = files(target)
    size = sum((target / name).stat().st_size for name in names)
    # Allow for the signature and both ZIP headers per entry, including the directory trailer.
    if (len(names) + 1 > MAX_FILES or size > MAX_CANDIDATE
            or size + LIMIT + 256 * (len(names) + 1) > MAX_PACK):
        raise ValueError("candidate exceeds publication size budget")
    history = rolling_history(observed, release_id, catalog)
    (target.parent / INDEX).write_bytes(rolling_bytes(history))
    return history


def check_history(git, repo, entries, current):
    """Fetch only signed manifests, never materialize historical data trees."""
    for entry in reversed(entries[:-1]):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name, limit in (("manifest.json", MAX_MANIFEST), (SIGNATURE, LIMIT)):
                obj = f'FETCH_HEAD:releases/{entry["release_id"]}/{name}'
                if not 0 < int(git("cat-file", "-s", obj)) <= limit:
                    raise ValueError("unexpected history object size")
                with (root / name).open("xb") as out:
                    command("git", "-c", "credential.helper=!gh auth git-credential",
                            "cat-file", "blob", obj, cwd=repo, stdout=out)
            check_signature(root)  # Verification only, never re-sign a historical manifest.
            raw = (root / "manifest.json").read_bytes()
            prior = json.loads(raw)
            if (raw != json_bytes(prior) or prior["scope"] != "full" or prior["format"] != FORMAT
                    or prior["observed"] != entry["observed"] or set(prior["sources"]) != set(INPUTS)
                    or prior["release_id"] != entry["release_id"]
                    or digest({k: v for k, v in prior.items() if k != "release_id"}) != entry["release_id"]):
                raise ValueError("mismatched historical release identity")
            _continuity(prior, current)
            current = prior


def _check_publications(catalog, git_ids, release_id):
    # A Git push precedes GHCR and the public release. Even without a draft,
    # an interrupted run must finish with the same ID before another can sign.
    public = set()
    for row in catalog.values():
        first = row["body"].partition("\n")[0].strip()
        match = re.fullmatch(r"Signed public observation ([a-f0-9]{64})", first)
        if not match or row["prerelease"] or match[1] in public:
            raise ValueError("ambiguous publication history")
        if row["draft"]:
            if match[1] != release_id:
                raise ValueError("complete the previous weekly publication before continuing")
        else:
            public.add(match[1])
    if not public <= git_ids or git_ids - public - {release_id}:
        raise ValueError("incomplete observatory publication. Reconcile Git and public releases before signing")


def publish_git(target, release_id, repo, *, history=(), catalog=None):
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
    ids = set(git("ls-tree", "-d", "--name-only", "FETCH_HEAD:releases").splitlines()) if parent else set()
    _check_publications(catalog or {}, ids, release_id)
    if history:
        check_history(git, repo, history, json.loads((target / "manifest.json").read_bytes()))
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


def _client_replay(out, release_id, observed, expected):
    """Require the offline client and its shipped trust root to accept every signed page."""
    from biomount.delta_shards import SOURCES, Shards
    with Shards(out, expect=expected, signature=out / RADAR_PROOF) as reader:
        report = reader.verify_all()
        parent = reader.inputs.get("observatory")
        if (report["trust"] != "sigstore" or report["observed"] != observed
                or report["codec"] != "parquet" or report["coverage"].keys() != SOURCES
                or not isinstance(parent, dict) or parent.get("release_id") != release_id
                or parent.get("scope") != "full" or parent.get("allele_projection") is not True
                or parent.get("current_events") is not True):
            raise ValueError("signed radar does not cover the reviewed Observatory release")


def reviewed_radar(target, release_id, observed, existing, expected):
    """Rebuild only from the reviewed Observatory and fixed monthly CIViC URLs."""
    from scripts.radar_weekly import prepare
    if not re.fullmatch(r"[0-9a-f]{64}", expected):
        raise ValueError("missing independent radar manifest digest")
    out = target.parent / "ranges"
    result = prepare(target, out, release_id)
    if result["manifest_sha256"] != expected or result["observed"] != observed:
        raise ValueError("radar inputs changed since the independent review")
    proof = out / RADAR_PROOF
    if existing and any(a["name"] == RADAR_PROOF for a in existing["assets"]):
        command("gh", "release", "download", "observatory-" + observed, "--repo", REPO,
                "--pattern", RADAR_PROOF, "--output", proof)
    else:
        command("cosign", "sign-blob", "--yes", "--oidc-provider", "github-actions",
                "--bundle", RADAR_PROOF, "radar.json", cwd=out)
    check_signature(out, RADAR_PROOF, "radar.json")
    # An online verifier can accept newer trust material than installed clients.
    # Check both newly issued and resumed signatures before writing any mirror.
    _client_replay(out, release_id, observed, expected)
    return out


def publish_release(target, release_id, observed, history, existing, *, radar=None):
    """Finish a matching draft after an interrupted upload. Never overwrite a public asset."""
    tag = "observatory-" + observed
    archive, index = target.parent / ASSET, target.parent / INDEX
    raw = rolling_bytes(history)
    if history[-1] != {"observed": observed, "release_id": release_id} or index.read_bytes() != raw:
        raise ValueError("rolling index differs from verified publication history")
    release_archive(target, archive)
    pin = hashlib.sha256(raw).hexdigest()
    clinvar = json.loads((target / "manifest.json").read_bytes())["sources"]["clinvar"]
    windows = "included" if clinvar.get("reference_windows") else "absent"
    count = len(history)
    noun = "observation" if count == 1 else "observations"
    month = observed[:7]
    if history[0]["observed"] <= month + "-01":
        guidance = f"Use the rolling index with `--since {month}` to check this month's observations."
    else:
        guidance = ("Use observatory.zip for the current observation. "
                    "The index does not yet cover the first day of a month for `--since`.")
    notes = (f"Signed public observation {release_id}\n\n"
             f"The rolling.json index covers {count} {noun} from {history[0]['observed']} to {observed}.\n\n"
             f"ClinVar reference windows for the current observation are {windows}.\n\n"
             f"Verify both pins independently. Index pins are `--expect {release_id} --history-sha256 {pin}`.\n\n"
             f"{guidance}")
    assets = [archive, index]
    if radar:
        assets.extend(radar / name for name in ["radar.json", "radar.idx", "radar.blocks", RADAR_PROOF])
        digest = hashlib.sha256((radar / "radar.json").read_bytes()).hexdigest()
        notes += f"\n\nRadar manifest SHA-256 {digest}. Use the dated public release for selective queries."
    if existing is None:
        command("gh", "release", "create", tag, "--repo", REPO, "--target", os.environ["GITHUB_SHA"],
                "--draft", "--title", tag, "--notes", notes)
        existing = {"draft": True, "assets": [], "body": notes}
    present = {a["name"]: a for a in existing["assets"]}
    if (len(present) != len(existing["assets"]) or not present.keys() <= {asset.name for asset in assets}
            or existing["body"].replace("\r\n", "\n").strip() != notes):
        raise ValueError("conflicting observatory release metadata")
    # Check what is already there before adding anything to a draft.
    for asset in sorted(assets, key=lambda p: p.name not in present):
        if asset.name not in present:
            if not existing["draft"]:
                raise ValueError("incomplete public observatory release")
            command("gh", "release", "upload", tag, "--repo", REPO, asset)
        elif present[asset.name]["state"] != "uploaded" or present[asset.name]["size"] != asset.stat().st_size:
            raise ValueError("conflicting observatory release asset")
        downloaded = target.parent / ("received-" + asset.name)
        command("gh", "release", "download", tag, "--repo", REPO, "--pattern", asset.name, "--output", downloaded)
        if not filecmp.cmp(asset, downloaded, shallow=False):
            raise ValueError("conflicting observatory release asset")
        downloaded.unlink()
    if existing["draft"]:
        command("gh", "release", "edit", tag, "--repo", REPO, "--draft=false", "--latest=false")
    print(notes)
    if summary := os.environ.get("GITHUB_STEP_SUMMARY"):
        with Path(summary).open("a", encoding="utf-8") as out:
            print(notes, file=out)


def main():
    artifact, ident = os.environ["ARTIFACT_ID"], os.environ["RELEASE_ID"]
    if not (os.environ.get("GITHUB_EVENT_NAME") == "workflow_dispatch"
            and "https://github.com/" + os.environ.get("GITHUB_WORKFLOW_REF", "") == OBSERVATORY_IDENTITY
            and re.fullmatch("[1-9][0-9]*", artifact) and re.fullmatch("[0-9a-f]{64}", ident)):
        raise ValueError("expected a reviewed release ID and artifact in the official publishing workflow")
    with tempfile.TemporaryDirectory() as work:
        root = Path(work).resolve()
        target = root / "candidate"
        observed = download(artifact, ident, target, require_digest=True)
        catalog = release_catalog()
        history = prepare_index(target, ident, observed, catalog)
        expected = os.environ.get("RADAR_SHA256")
        radar = reviewed_radar(target, ident, observed, catalog.get(observed), expected) if expected else None
        publish_git(target, ident, root / "mirror.git", history=history, catalog=catalog)
        publish_registry(target, ident, observed, root / "layout")
        publish_release(target, ident, observed, history, catalog.get(observed), radar=radar)


if __name__ == "__main__":
    main()
