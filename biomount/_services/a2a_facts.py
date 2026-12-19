"""A2A 1.0 Agent Card and DataPart profile. No implicit discovery or key fetching."""

import base64
from hashlib import sha256
import json
import re
from urllib.parse import urlsplit

from . import predicate_core

MEDIA = "application/vnd.biomount.fact+json"
_CARD = "application/a2a-agent-card+json"
_FACT = "biomount-fact+jws"
_DELIVERY = "biomount-delivery+jws"
MAX_PART = 16 << 10


def canonical(obj):
    try:
        import rfc8785
    except ImportError as exc:
        raise ValueError("install biomount[agents] for signed A2A facts") from exc
    try:
        return rfc8785.dumps(obj)
    except (RecursionError, TypeError, ValueError, OverflowError) as exc:
        raise ValueError("invalid canonical JSON") from exc


def pin(obj):
    return sha256(canonical(obj)).hexdigest()


def _crypto():
    try:
        from cryptography.hazmat.primitives.asymmetric import ed25519
    except ImportError as exc:
        raise ValueError("install biomount[agents] for signed A2A facts") from exc
    return ed25519


def _encode(data):
    return base64.urlsafe_b64encode(data).decode().rstrip("=")


def _bytes(value, size):
    if not isinstance(value, str) or len(value) != (size * 8 + 5) // 6 or not re.fullmatch("[A-Za-z0-9_-]+", value):
        raise ValueError("invalid base64url length")
    raw = base64.urlsafe_b64decode(value + "=" * (-len(value) % 4))
    if len(raw) != size or _encode(raw) != value:
        raise ValueError("noncanonical base64url")
    return raw


def public_key(text):
    """Decode an independently supplied raw Ed25519 key in base64url."""
    return _crypto().Ed25519PublicKey.from_public_bytes(_bytes(text, 32))


def public_text(key):
    if not isinstance(key, _crypto().Ed25519PublicKey):
        raise ValueError("expected a pinned Ed25519 public key")
    return _encode(key.public_bytes_raw())


def endpoint(issuer):
    if not isinstance(issuer, str) or not re.fullmatch(r"https://[a-z0-9.-]+(?::[0-9]+)?(?:/[A-Za-z0-9._~/-]*)?", issuer):
        raise ValueError("use a canonical HTTPS issuer endpoint")
    dest = urlsplit(issuer)
    if not dest.hostname or not (dest.port is None or 1 <= dest.port <= 65535) or set(dest.path.split("/")) & {".", ".."}:
        raise ValueError("invalid issuer endpoint")
    return issuer


def _header(key, typ):
    # The verifier reconstructs the sole permitted header, including algorithm and context.
    return _encode(canonical(dict(alg="EdDSA", typ=typ, kid=_encode(sha256(key.public_bytes_raw()).digest()))))


def _input(header, obj):
    return (header + "." + _encode(canonical(obj))).encode("ascii")


def _signature(key, typ, obj):
    protected = _header(key.public_key(), typ)
    return {"protected": protected, "signature": _encode(key.sign(_input(protected, obj)))}


def _verify(key, typ, obj, sig):
    from cryptography.exceptions import InvalidSignature
    header = _header(key, typ)
    if set(sig) != {"protected", "signature"} or header != sig["protected"]:
        raise ValueError("untrusted signature header or key")
    try:
        key.verify(_bytes(sig["signature"], 64), _input(header, obj))
    except InvalidSignature as exc:
        raise ValueError("invalid Ed25519 signature") from exc


def _card(issuer):
    return dict(name="Biomount", description="Exchange signed, replayable observations",
                supportedInterfaces=[dict(url=endpoint(issuer), protocolBinding="JSONRPC", protocolVersion="1.0")],
                version="1.0.0", capabilities={}, defaultInputModes=[MEDIA], defaultOutputModes=[MEDIA],
                skills=[dict(id="evidence", name="Evidence", description="Exchange signed facts", tags=["evidence"])])


def _card_payload(card):
    # A2A canonicalization omits signatures and empty capabilities.
    return {k: v for k, v in card.items() if k != "signatures" and v != {}}


def message(part):
    """A portable A2A Message. Send the card separately or reuse the resolved card."""
    return {"role": "ROLE_AGENT", "messageId": pin(part), "parts": [part]}


def parse(raw, limit=MAX_PART):
    if isinstance(raw, (bytes, str)):
        if len(raw) > limit:
            raise ValueError("oversized A2A document")
        raw = predicate_core._decode(raw)
    if not isinstance(raw, dict):
        raise ValueError("expected an A2A object")
    data = canonical(raw)
    if len(data) > limit:
        raise ValueError("oversized A2A document")
    # Take ownership and normalize protobuf Value doubles before signature checks.
    return json.loads(data)


class Signer:
    """Keep the private key in the host. Never give it to agents or MCP clients."""

    def __init__(self, issuer, key):
        if not isinstance(key, _crypto().Ed25519PrivateKey):
            raise ValueError("expected an Ed25519 private key")
        self._key, self._issuer = key, endpoint(issuer)
        card = _card(issuer)
        card["signatures"] = [_signature(key, _CARD, _card_payload(card))]
        self._card = canonical(card)

    @property
    def card(self):
        return json.loads(self._card)

    def delivery(self, recipient_card, recipient_key, parts):
        """Build an A2A SendMessage request bound to the receiving service and every part."""
        destination = verify_card(recipient_card, recipient_key)
        if not isinstance(parts, list) or not 1 <= len(parts) <= 8:
            raise ValueError("send one to eight signed parts")
        verified = [authenticate(self.card, part, {self._issuer: self._key.public_key()})[1] for part in parts]
        body = {"role": "ROLE_USER", "messageId": pin([pin(destination), verified]), "parts": verified}
        signature = _signature(self._key, _DELIVERY, [pin(destination), body])
        return {"message": body, "metadata": {"biomountCard": self.card, "biomountSignature": signature}}

    def issue(self, review, claim, *, entity, scope, pack, pointer=None):
        from . import portable_facts, session_review
        fresh = session_review.load(review.path, review.pin)
        payload = portable_facts.derive(fresh, claim, entity, scope, pack)
        if pointer is not None:
            payload["pointer"] = pointer
        payload.update(issuer=self._issuer, card=pin(self.card))
        payload = parse(payload)
        portable_facts.replay(payload)
        sig = _signature(self._key, _FACT, payload)
        return parse(dict(mediaType=MEDIA, data=dict(fact=payload, jws=sig["protected"] + ".." + sig["signature"])))


def verify_card(card, key):
    """Validate a supported A2A card with a pinned key before considering its endpoint."""
    card = parse(card, 4096)
    if isinstance(key, str):
        key = public_key(key)
    public_text(key)
    try:
        unsigned = _card(card["supportedInterfaces"][0]["url"])
        sig, = card["signatures"]
        if card != {**unsigned, "signatures": [sig]}:
            raise ValueError("unsupported card profile")
        _verify(key, _CARD, _card_payload(card), sig)
        return card
    except (KeyError, TypeError, IndexError, AttributeError) as exc:
        raise ValueError("invalid agent card") from exc


def authenticate(card, part, trusted):
    """Verify both JWSs and their binding against a host-owned issuer -> key map."""
    try:
        card, part = parse(card, 4096), parse(part)
        if set(part) != {"data", "mediaType"} or part["mediaType"] != MEDIA or set(part["data"]) != {"fact", "jws"}:
            raise ValueError("expected a signed A2A fact DataPart")
        data = part["data"]
        fact = data["fact"]
        issuer = endpoint(fact["issuer"])
        if issuer not in trusted:
            raise ValueError("unknown issuer")
        key = trusted[issuer]
        if isinstance(key, str):
            key = public_key(key)
        if (verify_card(card, key)["supportedInterfaces"][0]["url"] != issuer
                or fact["card"] != pin(card)):
            raise ValueError("unrecognized or substituted agent card")
        header, empty, signature = data["jws"].split(".")
        if empty:
            raise ValueError("expected detached JWS")
        _verify(key, _FACT, fact, dict(protected=header, signature=signature))
        return card, part
    except (TypeError, AttributeError, IndexError, KeyError, OverflowError, RecursionError) as exc:
        raise ValueError("malformed signed A2A data") from exc
