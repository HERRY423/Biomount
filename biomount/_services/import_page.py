"""Embed private preview data as inert JSON. Only the bundled, fixed editor can execute."""

import json
from base64 import b64encode
from hashlib import sha256
from importlib import resources

from . import review_mapping


def _earlier_editor_matches(actual, expected):
    """Accept only the first 0.5.0 editor shell with the exact replayed JSON inserted.

    The preview pin binds the data. For the old page the independent digest also
    covers the entire fixed HTML, including its script and CSP, around the payload.
    """
    marker = b'<script id="data" type="application/json">'
    payload, close, _ = expected.partition(marker)[2].partition(b"</script>")
    offset = actual.find(marker)
    if not payload or not close or offset < 0:
        return False
    start = offset + len(marker)
    if not actual.startswith(payload, start):
        return False
    shell = actual[:start] + actual[start + len(payload) :]
    return sha256(shell).hexdigest() == "393e6fe6d70d649fa904a39775c71b054a97771a2795c7d2bbd6c4b9f0e8c3f6"


def render(view, mapping):
    page = resources.files("biomount").joinpath("data").joinpath("review-import.html").read_text(encoding="utf-8")
    script = page.split("<script>")[1].split("</script>")[0]
    checksum = b64encode(sha256(script.encode()).digest()).decode("ascii")
    payload = json.dumps(
        {
            "view": view,
            "mapping": mapping,
            "scope": sorted(review_mapping.SCOPE),
            "reserved": sorted(review_mapping._RESERVED),
            "fields": review_mapping.MEASURES,
            "operators": review_mapping.OPS,
        },
        ensure_ascii=True,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    )
    return page.replace("@@SHA@@", checksum).replace("@@DATA@@", payload.replace("<", r"\u003c")).encode()
