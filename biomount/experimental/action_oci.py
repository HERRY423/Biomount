"""A local OCI image layout for fixed, non-executable claim result layers."""

import json
import re

from ..projects import json_bytes
from ..recheck import _atomic
from ..snapshots import digest, safe_path

REF = "org.opencontainers.image.ref.name"
TITLE = "org.opencontainers.image.title"
MANIFEST = "application/vnd.oci.image.manifest.v1+json"
KIND = "application/vnd.biomount.claim-cache.v1"
EMPTY = "application/vnd.oci.empty.v1+json"
MAX = 64 * 1024**2
META = 8 * 1024**2


def read(path, limit=MAX):
    if not path.is_file() or path.is_symlink():
        raise ValueError("expected a regular cache file")
    with path.open("rb") as f:
        data = f.read(limit + 1)
    if len(data) > limit:
        raise ValueError("oversized cache object")
    return data


def _index(root):
    if json.loads(read(safe_path(root, "oci-layout"), META)) != {"imageLayoutVersion": "1.0.0"}:
        raise ValueError("unsupported OCI layout")
    index = json.loads(read(safe_path(root, "index.json"), META))
    if index["schemaVersion"] != 2 or not isinstance(index["manifests"], list):
        raise ValueError("invalid OCI index")
    return index


def _lookup(index, key):
    found = [m for m in index["manifests"] if m.get("annotations", {}).get(REF) == key]
    if len(found) > 1:
        raise ValueError("ambiguous OCI action key")
    return found[0] if found else None


def _blob(root, desc, media, limit=MAX):
    checksum = desc["digest"]
    if (desc["mediaType"] != media or not re.fullmatch("sha256:[0-9a-f]{64}", checksum)
            or "urls" in desc or "data" in desc):
        raise ValueError("unexpected OCI descriptor")
    data = read(safe_path(root, "blobs/sha256/" + checksum[7:]), limit)
    if type(desc["size"]) is not int or len(data) != desc["size"] or checksum != "sha256:" + digest(data):
        raise ValueError("OCI blob digest mismatch")
    return data


def _media(name):
    if name.endswith(".tsv"):
        return "text/tab-separated-values"
    return "application/octet-stream" if name == "engine.sig" else "application/json"


def get(root, key, names):
    if not root.exists() or not any(root.iterdir()):
        return None
    desc = _lookup(_index(root), key)
    if desc is None:
        return None
    doc = json.loads(_blob(root, desc, MANIFEST, META))
    if (doc["schemaVersion"] != 2 or doc["mediaType"] != MANIFEST or doc["artifactType"] != KIND
            or _blob(root, doc["config"], EMPTY, 2) != b"{}" or len(doc["layers"]) != len(names)):
        raise ValueError("unexpected OCI action manifest")
    # Never extract archives, execute an entrypoint or interpret titles as filesystem paths.
    files = {}
    for layer in doc["layers"]:
        name = layer["annotations"][TITLE]
        if name not in names or name in files:
            raise ValueError("unexpected or duplicate OCI result layer")
        files[name] = _blob(root, layer, _media(name))
    return files


def put(root, key, files):
    """Caller serializes writers. Publish the tag only after all content is durable."""
    if not root.exists() or not any(root.iterdir()):
        root.mkdir(mode=0o700, parents=True, exist_ok=True)
        _atomic(root / "oci-layout", json_bytes({"imageLayoutVersion": "1.0.0"}))
        _atomic(root / "index.json", json_bytes({"schemaVersion": 2, "manifests": []}))
    index = _index(root)
    if _lookup(index, key):
        raise ValueError("OCI action key already exists")
    safe_path(root, "blobs/sha256").mkdir(mode=0o700, parents=True, exist_ok=True)

    def blob(data, media):
        sha = digest(data)
        path = safe_path(root, "blobs/sha256/" + sha)
        if path.exists():
            if read(path) != data:
                raise ValueError("damaged existing OCI object")
        else:
            _atomic(path, data)
        return {"mediaType": media, "digest": "sha256:" + sha, "size": len(data)}

    layers = [{**blob(data, _media(name)), "annotations": {TITLE: name}} for name, data in sorted(files.items())]
    body = {"schemaVersion": 2, "mediaType": MANIFEST, "artifactType": KIND,
            "config": blob(b"{}", EMPTY), "layers": layers}
    index["manifests"].append({**blob(json_bytes(body), MANIFEST), "annotations": {REF: key}})
    raw = json_bytes(index)
    if len(raw) > META:
        raise ValueError("OCI index is full, choose a new layout")
    _atomic(root / "index.json", raw)
