"""OAuth protected resource for one read-only MCP endpoint.

The administrator pins an issuer, audience and RSA public key. No token, key
identifier or client-supplied URL can trigger discovery or an outbound request.
"""

import re
from pathlib import Path
from urllib.parse import urlsplit


SCOPE = "biomount:read"
_BEARER = re.compile(r"Bearer +([\w-]+\.[\w-]+\.[\w-]+)", re.ASCII | re.I)
_SCOPE_TOKEN = re.compile(r"[\x21\x23-\x5b\x5d-\x7e]+")


def _url(value):
    # Only accept unambiguous HTTPS endpoints. These values also enter the
    # WWW-Authenticate challenge, so reject controls before URL parsing.
    if not isinstance(value, str) or not re.fullmatch(
            r"https://(?:[a-z0-9.-]+|\[[a-f0-9:]+\])(?::[1-9][0-9]{0,4})?(?:/[a-zA-Z0-9._~-]+)*/?", value):
        raise ValueError("expected an HTTPS URL without credentials, query or fragment")
    parts = urlsplit(value)
    if (not parts.hostname or not 0 < (parts.port or 443) <= 65535
            or any(component in (".", "..") for component in parts.path.split("/"))):
        raise ValueError("invalid HTTPS endpoint")
    return parts


class Resource:
    """Validate RFC 9068 access tokens locally and advertise RFC 9728 metadata."""

    def __init__(self, config: dict, base: Path):
        try:
            import jwt
            from cryptography.exceptions import UnsupportedAlgorithm
            from cryptography.hazmat.primitives.asymmetric.rsa import RSAPublicKey
            from cryptography.hazmat.primitives.serialization import load_pem_public_key
        except ImportError:
            raise ValueError("install biomount[http] for OAuth support") from None
        if not isinstance(config, dict) or config.keys() != {"resource", "issuer", "public_key", "origins"}:
            raise ValueError("expected resource, issuer, public_key and origins")
        endpoint = _url(config["resource"])
        if endpoint.path in ("", "/"):
            raise ValueError("resource requires an explicit MCP endpoint path")
        self.resource = endpoint.geturl()
        self.path = endpoint.path
        self.host = endpoint.netloc
        self.issuer = _url(config["issuer"]).geturl()
        origins = config["origins"]
        if not isinstance(origins, list) or any(_url(item).path for item in origins):
            raise ValueError("origins must be a list of exact HTTPS origins without paths")
        self.origins = frozenset(origins)

        name = config["public_key"]
        if not isinstance(name, str) or not name or Path(name).is_absolute():
            raise ValueError("public_key must name a relative PEM file")
        path = (base / name).resolve()
        if not path.is_relative_to(base.resolve()) or not path.is_file() or path.stat().st_size > 16384:
            raise ValueError("expected a public PEM file inside the configuration directory")
        try:
            self._key = load_pem_public_key(path.read_bytes())
        except (UnsupportedAlgorithm, ValueError) as exc:
            raise ValueError("expected an RSA public key in PEM format") from exc
        if not isinstance(self._key, RSAPublicKey) or self._key.key_size < 2048:
            raise ValueError("expected an RSA public key of at least 2048 bits")
        self._jwt = jwt
        self.metadata = {"resource": self.resource, "authorization_servers": [self.issuer],
                         "scopes_supported": [SCOPE], "bearer_methods_supported": ["header"]}
        self.metadata_path = "/.well-known/oauth-protected-resource" + self.path
        self._challenge = f'Bearer resource_metadata="https://{self.host}{self.metadata_path}", scope="{SCOPE}"'

    def allowed(self, headers: dict) -> bool:
        """Check the original Host and any browser Origin before dispatch."""
        return headers.get("host") == self.host and (
            "origin" not in headers or headers["origin"] in self.origins)

    def check(self, headers: dict):
        """Return an HTTP challenge or None. Never pass credentials to tools."""
        if "authorization" not in headers:
            return 401, {"WWW-Authenticate": self._challenge}
        invalid = 401, {"WWW-Authenticate": self._challenge + ', error="invalid_token"'}
        value = headers["authorization"]
        match = _BEARER.fullmatch(value) if isinstance(value, str) and len(value) <= 8192 else None
        if not match:
            return invalid
        try:
            token = self._jwt.decode_complete(
                match[1], self._key, algorithms=["RS256"], audience=self.resource, issuer=self.issuer,
                options={"strict_aud": True, "require": ["iss", "sub", "aud", "iat", "exp", "jti", "client_id"]},
            )
        except (self._jwt.InvalidTokenError, ValueError, TypeError, OverflowError, RecursionError):
            return invalid
        header, claims = token["header"], token["payload"]
        # This endpoint supports only unbound bearer access tokens, never ID
        # tokens or sender-constrained credentials that require proof of possession.
        kind = header.get("typ")
        if (not isinstance(kind, str) or kind.lower() not in ("at+jwt", "application/at+jwt")
                or "crit" in header or "cnf" in claims or claims["iss"] != self.issuer
                or any(type(claims[k]) is not int for k in ("iat", "exp", "nbf") if k in claims)
                or any(not isinstance(claims[k], str) or not claims[k].strip() for k in ("sub", "client_id", "jti"))):
            return invalid
        scope = claims.get("scope", "")
        if not isinstance(scope, str):
            return invalid
        scopes = scope.split(" ") if scope else []
        if not all(_SCOPE_TOKEN.fullmatch(s) for s in scopes):
            return invalid
        if SCOPE not in scopes:
            return 403, {"WWW-Authenticate": self._challenge + ', error="insufficient_scope"'}
        return None
