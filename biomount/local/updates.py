"""Immutable activation journal. Only a head published in manifest.json is committed."""

import json
import re
from contextlib import contextmanager
from datetime import datetime, timezone

from . import DATASETS, _current_only, _pins, _release, active_versions, load, verify
from ..config import CONFIG
from ..execution import digest
from ..storage import atomic_json

FORMAT = "biomount.activation.v1"


def _tags(versions):
    if not isinstance(versions, dict) or versions.keys() - DATASETS:
        raise ValueError("invalid activation registry")
    return {name: _release(info["release"]) for name, info in versions.items()}


def _read(key):
    if not isinstance(key, str) or not re.fullmatch("[0-9a-f]{64}", key):
        raise ValueError("invalid activation ID")
    value = json.loads((CONFIG.data_dir / "updates" / (key + ".json")).read_bytes())
    return checked({**value, "event_id": key})


def checked(event):
    """Verify one activation without consulting the local registry."""
    value = dict(event)
    key = value.pop("event_id")
    if (digest(value) != key or value.get("format") != FORMAT or value["dataset"] not in DATASETS
            or type(value["sequence"]) is not int or value["sequence"] < 1
            or value["state"].get(value["dataset"]) != value["to"] or value["from"] == value["to"]):
        raise ValueError("invalid activation or digest mismatch")
    _tags(value["state"])
    return event


def current():
    try:
        manifest = json.loads((CONFIG.data_dir / "manifest.json").read_bytes())
    except FileNotFoundError:
        return None, {}
    key = manifest.get("activation")
    if key is None:
        # First activation after an upgrade from the unjournaled registry.
        return None, {k: load(k, tag).version for k, tag in active_versions().items()}
    event = _read(key)
    if _tags(event["state"]) != manifest["active"]:
        raise ValueError("registry disagrees with the committed activation")
    return event, event["state"]


def activate(name, dataset):
    """Called under the catalog writer lock. Same-tag reselection is idempotent."""
    previous, before = current()
    if name != dataset.meta["dataset"]:
        raise ValueError("dataset and selection disagree")
    if before.get(name) == dataset.version:
        return
    state = {**before, name: dataset.version}
    event = {"format": FORMAT, "sequence": previous["sequence"] + 1 if previous else 1,
             "previous": previous["event_id"] if previous else None, "dataset": name,
             "from": before.get(name), "to": dataset.version, "state": state,
             "activated_at": datetime.now(timezone.utc).isoformat()}
    key = digest(event)
    directory = CONFIG.data_dir / "updates"
    directory.mkdir(mode=0o700, exist_ok=True)
    atomic_json(directory / (key + ".json"), event)
    atomic_json(CONFIG.data_dir / "manifest.json", {"active": _tags(state), "activation": key})


def history():
    latest, _ = current()
    chain = []
    while latest:
        chain.append(latest)
        key = latest["previous"]
        if key is None:
            if latest["sequence"] != 1:
                raise ValueError("activation chain missing initial event")
            break
        prev = _read(key)
        name = latest["dataset"]
        if (latest["sequence"] != prev["sequence"] + 1 or prev["state"].get(name) != latest["from"]
                or latest["state"] != {**prev["state"], name: latest["to"]}):
            raise ValueError("activation chain is inconsistent")
        latest = prev
    return chain[::-1]


@contextmanager
def exact(state):
    """Pin the *entire* historical selection, excluding datasets installed later."""
    tags = _tags(state)
    for name, tag in tags.items():
        dataset = load(name, tag)
        if dataset.version != state[name]:
            raise ValueError("release differs from activation history")
        verify(dataset, rebuild=False)
    pins = _pins.set(tags)
    origin = _current_only.set(True)
    try:
        yield
    finally:
        _current_only.reset(origin)
        _pins.reset(pins)
