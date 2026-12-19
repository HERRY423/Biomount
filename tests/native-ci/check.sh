#!/usr/bin/env bash
# Run only with local inputs. The image build, not the checks, needs network access.
set -euo pipefail
reference=$1
report=$2
work=$(mktemp -d)
export BIOMOUNT_DATA_DIR="$work/data" BIOMOUNT_CACHE_DIR="$work/cache" BIOMOUNT_EGRESS_LEDGER="$work/ledger"
python -m pytest -p no:cacheprovider -q tests/test_rna_native.py tests/test_rna_sensitivity.py \
    --junitxml="$work/tests.xml"
python - "$work/tests.xml" <<'PY'
import sys
import xml.etree.ElementTree as ET
cases = ET.parse(sys.argv[1]).findall(".//testcase")
skips = [case.get("name") for case in cases if case.find("skipped") is not None]
if not cases or skips:
    raise SystemExit(f"Native tests missing or skipped {skips}")
PY
BIOMOUNT_MODE=offline python examples/rna/native_check.py --fgsea \
    --airway "$reference/airway.RData" --pbmc "$reference/pbmc_small.rda" \
    --work "$work/native" > "$work/parity.json"
python -m json.tool "$work/parity.json" "$report/native-parity.json"
cat "$report/native-parity.json"
bash tests/native-ci/filtering.sh "$reference/airway.RData" "$work/filters"
cp "$work/filters/filtering.json" "$report/filtering.json"
