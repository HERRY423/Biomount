"""Exit codes and publication boundaries of the shell VCF example."""
import gzip
import os
import shutil
import subprocess
from pathlib import Path

import pytest

pytestmark = pytest.mark.skipif(os.name != "posix" or not shutil.which("bash"), reason="Bash example")
SCRIPT = Path(__file__).resolve().parents[1] / "examples" / "annotate_vcf.sh"
HEADER = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
ROW = b"chr11\t5227002\t.\tT\tA,G,*\t.\tPASS\t.\n"


@pytest.fixture
def annotate(tmp_path):
    tool = tmp_path / "tools/variant_annotate"
    tool.parent.mkdir()
    tool.write_text("""#!/usr/bin/env bash
set -eu
echo "$2" >> "$BIO/calls"
if [[ ${FAIL_SECOND:-} && $(wc -l < "$BIO/calls") -gt 1 ]]; then exit 42; fi
printf 'variant\\n%s\\n' "$2"
""")
    tool.chmod(0o700)

    def run(data, gz=False, fail=False):
        path = tmp_path / ("input file.vcf.gz" if gz else "input file.vcf")
        if data is not None:
            path.write_bytes(data)
        return subprocess.run(["bash", str(SCRIPT), str(path)], input=b"", capture_output=True, timeout=10,
                              env={**os.environ, "BIO": str(tmp_path), "FAIL_SECOND": "1" if fail else ""})
    return run


@pytest.mark.parametrize("data,gz", [
    (None, False), (b"", False), (b"bad gzip", True), (gzip.compress(HEADER + ROW)[:-5], True),
    (ROW, False), (HEADER + ROW + b"1\t2\t.\n", False), (HEADER + ROW[:-2], False),
    (HEADER.replace(b"FILTER", b"GT"), False), (HEADER + ROW.replace(b"chr11", b"chr"), False),
    (HEADER + ROW.replace(b"A,G,*", b"<DEL>"), False),
])
def test_invalid_input_never_calls_tool_or_publishes(annotate, tmp_path, data, gz):
    result = annotate(data, gz)
    assert result.returncode != 0 and result.stdout == b"" and result.stderr
    assert not (tmp_path / "calls").exists()


def test_empty_header_multi_allelic_gzip_and_batch_failure(annotate, tmp_path):
    empty = annotate(HEADER)
    assert empty.returncode == 0 and not empty.stdout and b"0 variants" in empty.stderr
    assert not (tmp_path / "calls").exists()
    failed = annotate(HEADER + ROW * 101, fail=True)
    assert failed.returncode == 42 and failed.stdout == b""
    ok = annotate(gzip.compress(HEADER + ROW), gz=True)
    assert ok.returncode == 0 and ok.stdout == b"variant\n11-5227002-T-A,11-5227002-T-G\n"
    assert b"skipped 1" in ok.stderr
