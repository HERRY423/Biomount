"""Offline integration check using the mcpfs VFS and Biomount stdio, without a kernel mount."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]


def serve():
    sys.path.insert(0, str(ROOT))
    from biomount import server

    def read(uri, *_):
        if uri != "bio://about/README.md":
            raise ValueError("unexpected resource")
        time.sleep(5.4)
        return "text/markdown", "slow resource"

    def call(name, args, *_):
        if name != "gene_lookup":
            raise ValueError("unexpected tool")
        # Both operations outlive the idle window. Only the second exceeds the total limit.
        time.sleep(2.4 if args["gene"] == "HBB" else 8)
        return {"content": [{"type": "text", "text": "slow tool"}]}

    with patch.object(server, "read_resource", read), patch.object(server, "_call_tool", call):
        server.serve_stdio()


def run(probe):
    with tempfile.TemporaryDirectory() as work:
        env = {"HOME": work, "PATH": os.environ["PATH"], "BIOMOUNT_MODE": "offline", "BIOMOUNT_GENES": "HBB",
               "MCPFS_REQUEST_IDLE_MS": "1800", "MCPFS_REQUEST_MAX_MS": "6600"}
        # Invalid limits must fail before spawning the server or starting discovery.
        invalid = subprocess.run([probe, sys.executable, "-c", "pass"],
                                 env={**env, "MCPFS_REQUEST_MAX_MS": "1000"}, capture_output=True, timeout=10)
        assert invalid.returncode != 0 and b"MCPFS_REQUEST_MAX_MS" in invalid.stderr
        subprocess.run([probe, sys.executable, str(Path(__file__).resolve()), "--serve"],
                       env=env, check=True, timeout=40)


if __name__ == "__main__":
    if sys.argv[1:] == ["--serve"]:
        serve()
    elif len(sys.argv) == 2:
        run(sys.argv[1])
    else:
        raise SystemExit("usage: python tests/mcpfs_deadlines.py PATH_TO_DEADLINES_PROBE")
