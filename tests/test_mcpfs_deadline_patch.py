"""Upgrade the pinned local mcpfs in disposable clones without altering a developer's work."""

from pathlib import Path
import shutil
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
UPSTREAM = ROOT / "third_party/mcpfs"
PIN = "48b359f59fb58b7d679594d42dadaa205fd2e62c"


def test_deadline_patch_upgrade_and_restore(tmp_path):
    if not (sys.platform == "linux" and (UPSTREAM / ".git").exists() and shutil.which("git") and shutil.which("flock")):
        pytest.skip("requires the local mcpfs checkout and Linux build utilities")
    if subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=UPSTREAM, text=True).strip() != PIN:
        pytest.skip("local mcpfs is not on the supported pin")
    repo = tmp_path / "third_party/mcpfs"
    repo.parent.mkdir()
    subprocess.run(["git", "clone", "--local", "--no-hardlinks", "-q", UPSTREAM, repo], check=True)
    scripts = tmp_path / "scripts"
    series = scripts / "mcpfs-patches"
    shutil.copytree(ROOT / "scripts/mcpfs-patches", series)
    wrapper = Path(shutil.copy(ROOT / "scripts/with_mcpfs_patches.sh", scripts))

    def git(*args):
        return subprocess.check_output(["git", *args], cwd=repo)

    def state():
        extra = {name: (repo / name).read_bytes() for name in git("ls-files", "-o", "--exclude-standard").decode().splitlines()}
        return git("diff", "HEAD"), git("diff", "--cached"), extra

    def check():
        before = state()
        # The command fails on purpose. Cleanup must still undo exactly the patches it added.
        command = ('grep -q "MCPFS_REQUEST_MAX_MS" vfs/src/mcp.rs && '
                   'test -f ioctl/src/control.rs && test -f vfs/src/observed.rs && '
                   'test -f vfs/src/paged.rs && test -f vfs/src/dynamic.rs && exit 42')
        run = subprocess.run(["bash", wrapper, "bash", "-c", command], cwd=repo)
        assert run.returncode == 42
        assert before == state()

    check()
    for name in ("preserve-readonly-cache", "initialize-first", "catalog-limits", "text-envelope"):
        git("apply", series / (name + ".patch"))
    git("add", "vfs/src/lib.rs")
    check()
    git("apply", series / "request-deadlines.patch")
    check()
    git("apply", series / "biomount-vfs.patch")
    check()
    git("apply", series / "control-bridge.patch")
    check()
    git("add", "ioctl/src/control.rs")
    check()
