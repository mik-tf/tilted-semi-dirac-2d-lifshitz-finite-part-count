#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$HERE/certify_tilted_semi_dirac.c"
OUT_O0="$HERE/certify_O0"
OUT_O2="$HERE/certify_O2"
OUT_UBSAN="$HERE/certify_ubsan"
LOG_O0="$HERE/certify_O0.out"
LOG_O2="$HERE/certify_O2.out"
LOG_UBSAN="$HERE/certify_ubsan.out"

trap 'rm -f "$OUT_O0" "$OUT_O2" "$OUT_UBSAN" "$LOG_O0" "$LOG_O2" "$LOG_UBSAN"' EXIT

CFLAGS_BASE="-std=c99 -Wall -Wextra -Werror -pedantic -ffp-contract=off -mno-fma -fno-builtin"

gcc $CFLAGS_BASE -O0 "$SRC" -o "$OUT_O0"
gcc $CFLAGS_BASE -O2 "$SRC" -o "$OUT_O2"
gcc $CFLAGS_BASE -O1 -g -fsanitize=undefined,address -fno-sanitize-recover=all "$SRC" -o "$OUT_UBSAN"

FMA_O0="$(objdump -d "$OUT_O0" | { grep -cE '\bv?fn?m(add|sub)' || [ $? -eq 1 ]; })"
FMA_O2="$(objdump -d "$OUT_O2" | { grep -cE '\bv?fn?m(add|sub)' || [ $? -eq 1 ]; })"
if [ "$FMA_O0" -ne 0 ] || [ "$FMA_O2" -ne 0 ]; then
  echo "FAIL: FMA instructions found (O0=$FMA_O0, O2=$FMA_O2)" >&2
  exit 1
fi

"$OUT_O0" --selftest > "$LOG_O0"
"$OUT_O2" --selftest > "$LOG_O2"
UBSAN_OPTIONS="halt_on_error=1:abort_on_error=1" "$OUT_UBSAN" --selftest > "$LOG_UBSAN"

SHA_O0="$(sha256sum "$LOG_O0" | awk '{print $1}')"
SHA_O2="$(sha256sum "$LOG_O2" | awk '{print $1}')"
SHA_UB="$(sha256sum "$LOG_UBSAN" | awk '{print $1}')"

if [ "$SHA_O0" != "$SHA_O2" ] || [ "$SHA_O0" != "$SHA_UB" ]; then
  echo "FAIL: O0 vs O2 or UBSan output mismatch ($SHA_O0 vs $SHA_O2 vs $SHA_UB)" >&2
  exit 1
fi

cat "$LOG_O0"
echo "Compiler: $(gcc --version | head -n1)"
echo "FMA=0 (objdump O0=$FMA_O0, O2=$FMA_O2)"
echo "-O0 == -O2 == UBSan+ASan (sha256=$SHA_O0)"
