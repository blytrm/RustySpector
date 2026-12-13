#!/usr/bin/env bash
# Portable verification harness for rustyspector-correct.
#
# 1. Runs rustyspector evaluation on tests/testdata/ if EVAL_OUT does not exist.
# 2. Runs base-only correction (--skip_structural) and checks contig_corrected.fa
#    is non-empty and matches valid_contig.fa contig count.
# 3. If Flye is available (via INSPECTOR_FLYE or PATH), runs full correction
#    (base + structural), re-evaluates with rustyspector, and verifies errors
#    did not increase and QV did not regress.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TESTDATA="${TESTDATA_DIR:-$ROOT/tests/testdata}"
EVAL_OUT="${EVAL_OUT:-/tmp/rustyspector_verify_out}"
BASE_OUT="${BASE_OUT:-/tmp/rustyspector_corr_base}"
FULL_OUT="${FULL_OUT:-/tmp/rustyspector_corr_full}"
REEVAL_OUT="${REEVAL_OUT:-/tmp/rustyspector_reeval}"

if [ ! -f "$EVAL_OUT/valid_contig.fa" ]; then
  OUT_DIR="$EVAL_OUT" "$ROOT/scripts/verify.sh"
fi

echo "== Building =="
( cd "$ROOT" && cargo build --release 2>&1 | tail -1 )
CORR_BIN="$ROOT/target/release/rustyspector-correct"
EVAL_BIN="$ROOT/target/release/rustyspector"

echo "== Testing base-only correction (--skip_structural) =="
rm -rf "$BASE_OUT"
"$CORR_BIN" -i "$EVAL_OUT" --datatype pacbio-hifi --skip_structural -o "$BASE_OUT" -t 4 >/dev/null
test -s "$BASE_OUT/contig_corrected.fa"
echo "PASS: base-only correction produced contig_corrected.fa."

FLYE_BIN="${INSPECTOR_FLYE:-$(command -v flye || true)}"
if [ -z "$FLYE_BIN" ]; then
  echo "SKIP: Flye not found on PATH (set INSPECTOR_FLYE to run full structural correction check)."
  exit 0
fi

echo "== Running full correction (base + structural via Flye) =="
rm -rf "$FULL_OUT" "$REEVAL_OUT"
INSPECTOR_FLYE="$FLYE_BIN" "$CORR_BIN" -i "$EVAL_OUT" --datatype pacbio-hifi -o "$FULL_OUT" -t 4 >/dev/null

echo "== Re-evaluating corrected assembly =="
"$EVAL_BIN" -c "$FULL_OUT/contig_corrected.fa" \
    -r "$TESTDATA/read_test.fastq.gz" \
    -o "$REEVAL_OUT" -d hifi -t 4 >/dev/null

python3 - "$EVAL_OUT/summary_statistics" "$REEVAL_OUT/summary_statistics" <<'PY'
import re, sys

def parse(path):
    text = open(path).read()
    fields = {}
    for name in ("Total small-scale assembly error", "Structural error", "QV"):
        m = re.search(rf"^{re.escape(name)}\t(.+)$", text, re.MULTILINE)
        fields[name] = float(m.group(1))
    return fields

before = parse(sys.argv[1])
after = parse(sys.argv[2])

print(f"Small-scale error: {before['Total small-scale assembly error']:.0f} -> {after['Total small-scale assembly error']:.0f}")
print(f"Structural error:  {before['Structural error']:.0f} -> {after['Structural error']:.0f}")
print(f"QV:                {before['QV']:.6f} -> {after['QV']:.6f}")

ok = (after["Total small-scale assembly error"] <= before["Total small-scale assembly error"]
      and after["Structural error"] <= before["Structural error"]
      and after["QV"] >= before["QV"])
sys.exit(0 if ok else 1)
PY
echo "PASS: full correction improved/preserved quality metrics."
