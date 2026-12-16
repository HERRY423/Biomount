"""Offline integration through the real mcpfs VFS, broker and Biomount stdio.
Use --parquet with PyArrow to replace the synthetic byte fixture with a real table.
"""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]


def install(directory):
    from biomount import clinvar_variants, local

    tsv = directory / "fixture.tsv"
    tsv.write_text("\t".join((*clinvar_variants.COLUMNS, "VCV", "VRS_ID")) + "\n"
                   "1\t44\tGRCh38\t11\t5227002\tT\tA\tBenign\t-\t1\t-\tHBB\tVCV000000001.3\tga4gh:VA."
                   + "a" * 32 + "\n")
    local._install("clinvar-variants", "fixture", tsv, "https://example.org/fixture", None, False)


def child():
    # Backing metadata and mount instrumentation must stay in the host VFS.
    assert not any(key in os.environ for key in (
        "MCPFS_BACKING_SOCKET", "MCPFS_BACKING_EXPECT", "MCPFS_BACKING_FILES", "MCPFS_OBSERVE",
        "MCPFS_DYNAMIC", "MCPFS_CTL_SOCK"))
    from biomount.__main__ import main
    return main(["--mode", "offline", "serve", "--dynamic"])


def run(probe, parquet, sparse):
    from mcpfs_backing_fixture import build
    with tempfile.TemporaryDirectory(dir="/tmp") as tmp:
        root = Path(tmp)
        panel = root / "projection"
        pin = build(panel, synthetic=not parquet, sparse_gib=sparse)
        endpoint = root / "backing"
        env = {"HOME": tmp, "PATH": os.environ["PATH"], "BIOMOUNT_MODE": "offline",
               "BIOMOUNT_GENES": "HBB", "BIOMOUNT_DATA_DIR": str(root / "data")}
        subprocess.run([sys.executable, __file__, "--install"], cwd=ROOT, env=env, timeout=15, check=True)
        prefix = [sys.executable, "-m", "biomount.brief_cli", "exp", "backing"]
        broker = subprocess.Popen([*prefix, panel, "--expect", pin, "--socket", endpoint],
                                  cwd=ROOT, env=env, stdout=subprocess.PIPE)
        try:
            deadline = time.monotonic() + 10
            while not endpoint.is_socket():
                assert broker.poll() is None and time.monotonic() < deadline, "backing broker failed to start"
                time.sleep(.01)
            env.update(MCPFS_BACKING_SOCKET=str(endpoint), MCPFS_BACKING_EXPECT=pin,
                       MCPFS_OBSERVE="1", MCPFS_DYNAMIC="1", MCPFS_CTL_SOCK="/unused")
            check = subprocess.run([probe, panel, sys.executable, __file__, "--serve"],
                                   cwd=ROOT, env=env, timeout=35, check=True, stdout=subprocess.PIPE)
            receipt = json.loads(broker.communicate(timeout=5)[0])
            assert not broker.returncode and not endpoint.exists()
            assert receipt == {"projection_id": pin, "descriptors_sent": 2}
            metrics = json.loads(check.stdout)
            print(json.dumps({**metrics, "payload": "Parquet" if parquet else "sparse bytes" if sparse else "synthetic bytes",
                              "broker": receipt, "kernel_mount": False}, sort_keys=True))
        finally:
            if broker.poll() is None:
                broker.kill()
                broker.wait()


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT))
    if sys.argv[1:] == ["--install"]:
        install(Path.home())
    elif sys.argv[1:] == ["--serve"]:
        raise SystemExit(child())
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("probe", type=Path)
        payload = parser.add_mutually_exclusive_group()
        payload.add_argument("--parquet", action="store_true")
        payload.add_argument("--sparse-gib", type=int, choices=(1, 10))
        args = parser.parse_args()
        run(args.probe.resolve(), args.parquet, args.sparse_gib)
