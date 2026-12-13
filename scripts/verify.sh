#!/usr/bin/env bash
# Portable end-to-end verification harness for RustySpector.
#
# Runs rustyspector on the bundled tests/testdata/ dataset and compares outputs
# against tests/golden/ (reference-free mode) plus checks --small_genome and
# --ref modes. Exits non-zero on any mismatch.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TESTDATA="${TESTDATA_DIR:-$ROOT/tests/testdata}"
GOLDEN="$ROOT/tests/golden"
OUT="${OUT_DIR:-/tmp/rustyspector_verify_out}"

echo "== Building =="
( cd "$ROOT" && cargo build --release 2>&1 | tail -1 )
BIN="$ROOT/target/release/rustyspector"

echo "== Running rustyspector on bundled testdata =="
rm -rf "$OUT"
"$BIN" -c "$TESTDATA/contig_test.fa" \
       -r "$TESTDATA/read_test.fastq.gz" \
       -o "$OUT" -d hifi -t 4 >/dev/null

echo "== Comparing summary_statistics =="
GOT="$(sed '/^[[:space:]]*$/d' "$OUT/summary_statistics")"
WANT="$(sed '/^[[:space:]]*$/d' "$GOLDEN/golden_summary_statistics")"

if [ "$GOT" = "$WANT" ]; then
  echo "PASS: summary_statistics matches golden reference."
else
  echo "FAIL: summary_statistics differs from golden reference."
  diff <(printf '%s\n' "$WANT") <(printf '%s\n' "$GOT") || true
  exit 1
fi

echo "== Comparing structural_error.bed (full, byte-identical) =="
if diff "$OUT/structural_error.bed" "$GOLDEN/golden_structural_error.bed" >/dev/null; then
  echo "PASS: structural_error.bed matches golden reference."
else
  echo "FAIL: structural_error.bed differs."
  diff "$OUT/structural_error.bed" "$GOLDEN/golden_structural_error.bed" | head
  exit 1
fi

echo "== Comparing small_scale_error.bed (columns 1-8 exact) =="
if diff <(cut -f1-8 "$OUT/small_scale_error.bed") "$GOLDEN/golden_small_scale_cols.tsv" >/dev/null; then
  echo "PASS: small_scale_error.bed columns 1-8 match."
else
  echo "FAIL: small_scale_error.bed columns differ."
  diff <(cut -f1-8 "$OUT/small_scale_error.bed") "$GOLDEN/golden_small_scale_cols.tsv" | head
  exit 1
fi

echo "== Checking small_scale_error.bed p-values (numeric, tol 1e-9) =="
python3 - "$OUT/small_scale_error.bed" "$GOLDEN/golden_small_scale_pvalues.tsv" <<'PY'
import sys
got = [l.split('\t')[8] for l in open(sys.argv[1]) if not l.startswith('#')]
want = [l.strip() for l in open(sys.argv[2])]
assert len(got) == len(want), (len(got), len(want))
m = max(abs(float(a)-float(b))/max(abs(float(b)),1e-300) for a,b in zip(got,want))
print(f"PASS: max relative p-value diff {m:.2e}" if m < 1e-9 else f"FAIL: {m:.2e}")
sys.exit(0 if m < 1e-9 else 1)
PY

echo "== Smoke-checking --ref and --small_genome flags =="
REF_OUT="${OUT}_ref"
rm -rf "$REF_OUT"
"$BIN" -c "$TESTDATA/contig_test.fa" \
       --ref "$TESTDATA/contig_test.fa" \
       --small_genome \
       -o "$REF_OUT" -t 4 >/dev/null
grep -q "Reference-based mode:" "$REF_OUT/summary_statistics"
test -f "$REF_OUT/structural_errors_ref.bed"
test -f "$REF_OUT/small_scale_error_ref.bed"
echo "PASS: --ref and --small_genome modes completed cleanly."
