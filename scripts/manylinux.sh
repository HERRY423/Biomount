#!/usr/bin/env bash
# Run on a trusted native Docker host with a rustup GNU toolchain.
set -euo pipefail
version=${1:?expected VERSION OUTPUT_DIRECTORY}
out=${2:?expected VERSION OUTPUT_DIRECTORY}
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
toolchain=$(rustc --print sysroot)
arch=$(uname -m)
case "$arch" in
  x86_64)  digest=a68affc83eb85ea2d53c3ae9a72166148da53633b0a0e78b09b4ada08d958f5e ;;
  aarch64) digest=daedec8eee37001857cff8e048a301ccb6b70ac8e3c7200b6c431a8748028e96 ;;
  *) echo "Expected a native x86_64 or aarch64 host" >&2; exit 2 ;;
esac
image="quay.io/pypa/manylinux_2_28_${arch}@sha256:$digest"
mkdir -- "$out"
docker run --rm -i --user "$(id -u):$(id -g)" \
  -v "$toolchain:/rust:ro" -v "$root/rust/mcpfs:/src/rust/mcpfs:ro" \
  -v "$root/scripts:/src/scripts:ro" -v "$(realpath "$out"):/out" -w /src \
  -e HOME=/tmp -e CARGO_TARGET_DIR=/tmp/target -e VERSION="$version" \
  "$image" bash -s <<'BUILD'
set -euo pipefail
test "$(getconf GNU_LIBC_VERSION)" = 'glibc 2.28'
export PATH=/rust/bin:/opt/python/cp312-cp312/bin:$PATH
python -m venv /tmp/pack
export PATH=/tmp/pack/bin:$PATH
python -m pip install --no-cache-dir wheel==0.48.0 auditwheel==6.8.2 cmake==3.31.6
bash scripts/install_mcpfs.sh
python scripts/distribution.py runtime --manylinux --version "$VERSION" \
  --binaries "$CARGO_TARGET_DIR/release" --out /out/native
(cd /out/native && sha256sum --check SHA256SUMS)
python -m auditwheel show /out/native/*.whl
python -m venv /tmp/test
/tmp/test/bin/python -m pip install --no-index --no-deps /out/native/*.whl
for exe in mcpfs mcpfs-fusefs mcpfs-virtiofs; do
  cmp "$CARGO_TARGET_DIR/release/$exe" "/tmp/test/bin/$exe"
  "/tmp/test/bin/$exe" --capabilities-json
done
BUILD
