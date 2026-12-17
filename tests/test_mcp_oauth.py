"""Exercise the OAuth resource with local, throwaway signing keys."""

import socket
from time import time

import pytest

from biomount.mcp_oauth import Resource

jwt = pytest.importorskip("jwt")
pytest.importorskip("cryptography")
from cryptography.hazmat.primitives.asymmetric import rsa
from cryptography.hazmat.primitives.serialization import Encoding, PublicFormat


CONFIG = {"resource": "https://bio.example.org:8443/team/mcp", "issuer": "https://auth.example.org/team/",
          "public_key": "issuer.pem", "origins": ["https://client.example.org"]}


@pytest.fixture(scope="module")
def key():
    return rsa.generate_private_key(public_exponent=65537, key_size=2048)


@pytest.fixture
def resource(tmp_path, key):
    (tmp_path / CONFIG["public_key"]).write_bytes(
        key.public_key().public_bytes(Encoding.PEM, PublicFormat.SubjectPublicKeyInfo))
    return Resource(CONFIG, tmp_path)


@pytest.fixture
def claims():
    now = int(time())
    return {"iss": CONFIG["issuer"], "aud": CONFIG["resource"], "sub": "reader", "client_id": "team-client",
            "iat": now - 1, "exp": now + 90, "jti": "token-id", "scope": "openid biomount:read"}


def bearer(key, claims, typ="at+jwt", algorithm="RS256"):
    token = jwt.encode(claims, key, algorithm=algorithm, headers={"typ": typ})
    return {"authorization": "Bearer " + token}


def test_discovery_and_origin(resource):
    assert resource.metadata_path == "/.well-known/oauth-protected-resource/team/mcp"
    assert resource.metadata == {"resource": CONFIG["resource"], "authorization_servers": [CONFIG["issuer"]],
                                 "scopes_supported": ["biomount:read"], "bearer_methods_supported": ["header"]}
    host = {"host": "bio.example.org:8443"}
    assert resource.allowed(host)
    assert resource.allowed({**host, "origin": CONFIG["origins"][0]})
    assert not resource.allowed({"x-forwarded-host": host["host"]})
    assert not resource.allowed({"host": "bio.example.org"})
    for origin in ("https://client.example.org.evil", "null", "", "http://client.example.org"):
        assert not resource.allowed({**host, "origin": origin})
    status, headers = resource.check(host)
    assert status == 401
    challenge = headers["WWW-Authenticate"]
    assert challenge.startswith("Bearer ") and "error=" not in challenge
    assert 'resource_metadata="https://bio.example.org:8443/.well-known/oauth-protected-resource/team/mcp"' in challenge
    assert 'scope="biomount:read"' in challenge


def test_auth_is_local_and_requires_access_token(resource, key, claims, monkeypatch):
    monkeypatch.setattr(socket, "getaddrinfo", lambda *a: pytest.fail("unexpected discovery request"))
    monkeypatch.setattr(socket.socket, "connect", lambda *a: pytest.fail("unexpected outbound connection"))
    assert resource.check(bearer(key, claims)) is None
    assert resource.check(bearer(key, claims, "application/at+JWT")) is None
    other = rsa.generate_private_key(public_exponent=65537, key_size=2048)
    for bad in (bearer(key, claims, "JWT"), bearer(other, claims), bearer(key, claims, algorithm="RS384"),
                {"authorization": "Bearer bad.value"}, {"authorization": "Bearer " + "x" * 8192}):
        status, headers = resource.check(bad)
        assert status == 401 and 'error="invalid_token"' in headers["WWW-Authenticate"]
        assert bad["authorization"] not in str(headers)


def test_resource_bound_time_identity_and_scope(resource, key, claims):
    for missing in ("iss", "aud", "sub", "client_id", "iat", "exp", "jti"):
        partial = {k: v for k, v in claims.items() if k != missing}
        assert resource.check(bearer(key, partial))[0] == 401
    for bad in ({"iss": CONFIG["issuer"].rstrip("/")}, {"aud": "https://bio.example.org:8443"},
                {"aud": [CONFIG["resource"], "another"]}, {"sub": ""}, {"client_id": 7}, {"jti": " "},
                {"exp": claims["iat"]}, {"exp": str(claims["exp"])}, {"iat": claims["exp"]},
                {"nbf": claims["exp"]}, {"cnf": {}}, {"scope": ["biomount:read"]}, {"scope": "a\tbiomount:read"}):
        assert resource.check(bearer(key, {**claims, **bad}))[0] == 401
    unscoped = {k: v for k, v in claims.items() if k != "scope"}
    for payload in (unscoped, {**claims, "scope": "biomount:read-all"}):
        status, headers = resource.check(bearer(key, payload))
        assert status == 403 and 'error="insufficient_scope"' in headers["WWW-Authenticate"]


def test_bad_admin_configuration_fails_at_startup(resource, tmp_path):
    for bad in ({"resource": "http://bio.example.org/mcp"}, {"resource": "https://bio.example.org"},
                {"resource": "https://bio.example.org/mcp?q=1"}, {"resource": "https://bio.example.org/../mcp"},
                {"issuer": "https://user@auth.example.org"}, {"issuer": "https://auth.example.org\n"},
                {"origins": ["*"]}, {"origins": ["https://client.example.org/path"]}, {"origins": "null"},
                {"public_key": "../issuer.pem"}, {"public_key": "missing.pem"}, {"anonymous": True}):
        with pytest.raises(ValueError):
            Resource({**CONFIG, **bad}, tmp_path)
    weak = rsa.generate_private_key(public_exponent=65537, key_size=1024).public_key()
    (tmp_path / CONFIG["public_key"]).write_bytes(weak.public_bytes(Encoding.PEM, PublicFormat.SubjectPublicKeyInfo))
    with pytest.raises(ValueError, match="2048"):
        Resource(CONFIG, tmp_path)
