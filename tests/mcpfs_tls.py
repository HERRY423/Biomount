"""Check the built HTTP client's certificate policy against an isolated loopback peer."""

import os
from pathlib import Path
import socket
import ssl
import subprocess
import sys
import tempfile


def check(binary, folder, *, issuer, subject, accepted):
    context = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
    context.load_cert_chain(folder / f"{subject}.pem", folder / "leaf.key")
    env = {"PATH": os.environ["PATH"], "SSL_CERT_FILE": str(folder / f"{issuer}.pem")}
    with socket.socket() as server:
        server.bind(("127.0.0.1", 0))
        server.listen()
        server.settimeout(10)
        url = f"https://127.0.0.1:{server.getsockname()[1]}/mcp"
        # The peer ends discovery before mounting. Only a trusted and correctly
        # named certificate should receive the initial HTTP request.
        with subprocess.Popen([binary, "mount", url, folder, "--initialize-first"], env=env,
                              stdout=subprocess.DEVNULL, stderr=subprocess.PIPE) as child:
            try:
                with server.accept()[0] as conn:
                    conn.settimeout(10)
                    try:
                        with context.wrap_socket(conn, server_side=True) as peer:
                            assert accepted, "client trusted a certificate outside the pinned test CA or name"
                            with peer.makefile("rb") as request:
                                assert request.readline(4096).startswith(b"POST /mcp HTTP/")
                            peer.sendall(b"HTTP/1.1 403 Forbidden\r\nContent-Length: 0\r\nConnection: close\r\n\r\n")
                    except ssl.SSLError as exc:
                        assert not accepted and "ALERT" in str(exc.reason), exc
                assert child.wait(timeout=10) == 1, child.stderr.read()
            finally:
                if child.poll() is None:
                    child.kill()


def run(binary):
    with tempfile.TemporaryDirectory() as temp:
        folder = Path(temp)

        def openssl(*args):
            subprocess.run(["openssl", *args], cwd=folder, check=True, timeout=15, capture_output=True)

        # Only the test fixture needs the OpenSSL command line tool.
        for name in ("trusted", "other"):
            openssl("req", "-x509", "-newkey", "ec", "-pkeyopt", "ec_paramgen_curve:P-256",
                    "-nodes", "-days", "1", "-subj", "/CN=" + name,
                    "-addext", "basicConstraints=critical,CA:TRUE", "-keyout", name + ".key",
                    "-out", name + ".pem")
        openssl("req", "-new", "-newkey", "ec", "-pkeyopt", "ec_paramgen_curve:P-256",
                "-nodes", "-keyout", "leaf.key", "-subj", "/CN=local", "-out", "leaf.csr")
        for name, address in (("valid", "127.0.0.1"), ("mismatch", "127.0.0.2")):
            (folder / "extensions").write_text("subjectAltName=IP:" + address + "\n")
            openssl("x509", "-req", "-in", "leaf.csr", "-CA", "trusted.pem", "-CAkey", "trusted.key",
                    "-days", "1", "-CAcreateserial", "-extfile", "extensions", "-out", name + ".pem")
        check(binary, folder, issuer="trusted", subject="valid", accepted=True)
        check(binary, folder, issuer="other", subject="valid", accepted=False)
        check(binary, folder, issuer="trusted", subject="mismatch", accepted=False)
    print("System CA file honored. Unknown issuer and wrong host refused before the HTTP request.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    run(Path(sys.argv[1]).resolve())
