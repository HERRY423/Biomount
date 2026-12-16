"""Fail closed when portable runtime packaging cannot establish its target."""

import subprocess
import zipfile

import pytest

from scripts import distribution


@pytest.mark.parametrize("arch,machine", [("x86_64", 62), ("aarch64", 183)])
def test_every_helper_must_target_the_local_cpu_without_dynamic_tls(tmp_path, monkeypatch, arch, machine):
    exe = tmp_path / "mcpfs"
    exe.write_bytes(b"\x7fELF\x02\x01" + b"\0" * 12 + machine.to_bytes(2, "little"))

    def needed(argv, *, text, env):
        assert argv == ["readelf", "-dW", exe] and text and env["LC_ALL"] == "C"
        return "".join(f"0x1 (NEEDED)   Shared library: [{lib}]\n" for lib in libs)

    monkeypatch.setattr(subprocess, "check_output", needed)
    libs = ["libc.so.6", "libgcc_s.so.1"]
    distribution._runtime_elf(exe, arch)
    for name in ("libssl.so.3", "libcrypto.so.3", "/opt/lib/libfuse3.so.3"):
        libs = ["libc.so.6", name]
        with pytest.raises(ValueError, match="shared libraries"):
            distribution._runtime_elf(exe, arch)
    with pytest.raises(ValueError, match="architecture"):
        distribution._runtime_elf(exe, "aarch64" if arch == "x86_64" else "x86_64")


@pytest.mark.parametrize("arch", ["x86_64", "aarch64"])
def test_portable_packaging_rejects_failed_audits_grafts_and_rewrites(tmp_path, monkeypatch, arch):
    prefix = "biomount_mcpfs-1.0.0"
    policy = "manylinux_2_28_" + arch
    source = tmp_path / f"{prefix}-py3-none-linux_{arch}.whl"
    tag = "py3-none-" + policy

    def make(path, label, content=b"binary", extra=False):
        with zipfile.ZipFile(path, "x") as z:
            z.writestr(prefix + ".dist-info/WHEEL", f"Root-Is-Purelib: false\nTag: {label}\n")
            z.writestr(prefix + ".data/scripts/mcpfs", content)
            if extra:
                z.writestr("runtime.libs/extra.so", b"unapproved")

    make(source, "py3-none-linux_" + arch)

    def audit(argv, **kwargs):
        assert argv[1:] == ["-m", "auditwheel", "repair", "--plat", policy, "--only-plat", "--patcher",
                            "none", "-w", dest, source]
        assert kwargs["check"]
        if mode == "failure":
            raise subprocess.CalledProcessError(2, argv)
        make(dest / f"{prefix}-{tag}.whl", "py3-none-linux_x86_64" if mode == "wrong" else tag,
             content=b"shim" if mode == "rewrite" else b"binary", extra=mode == "graft")

    monkeypatch.setattr(subprocess, "run", audit)
    for mode in ("failure", "wrong", "rewrite", "graft", "ok"):
        dest = tmp_path / mode
        dest.mkdir()
        if mode == "ok":
            wheel, actual = distribution._manylinux(source, dest, prefix, arch, {})
            assert actual == tag and wheel == dest / f"{prefix}-{tag}.whl"
        else:
            with pytest.raises(subprocess.CalledProcessError if mode == "failure" else ValueError):
                distribution._manylinux(source, dest, prefix, arch, {})
