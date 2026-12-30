#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PDIR="$(cd "$HERE/.." && pwd)"
SRC="$HERE/certify_tilted_dirac.c"
OUT_RESULTS="$PDIR/results/c99_cert.txt"
OUT_RECEIPT="$HERE/c99_parity_receipt.txt"

B_O0="$HERE/.cert_O0"
B_O2="$HERE/.cert_O2"
B_UB="$HERE/.cert_ubsan"
trap 'rm -f "$B_O0" "$B_O2" "$B_UB"' EXIT

FLAGS="-std=c99 -Wall -Wextra -Werror -ffp-contract=off -mno-fma -fno-builtin"
gcc $FLAGS -O0 "$SRC" -o "$B_O0"
gcc $FLAGS -O2 "$SRC" -o "$B_O2"
gcc $FLAGS -O1 -g -fsanitize=undefined -fno-sanitize-recover=all "$SRC" -o "$B_UB"

# Verify zero FMA instructions and zero libm symbols in both -O0 and -O2 binaries
FMA_O0="$(objdump -d "$B_O0" | grep -iE '\bv?fn?m(add|sub)' || true)"
FMA_O2="$(objdump -d "$B_O2" | grep -iE '\bv?fn?m(add|sub)' || true)"
if [ -n "$FMA_O0" ] || [ -n "$FMA_O2" ]; then
    echo "FAIL: FMA instructions detected" >&2
    exit 1
fi

LIBM_O0="$(nm -u "$B_O0" | grep -E '\b(sin|cos|tan|atan|exp|log|sqrt|pow|j0|j1|k0|k1|fesetround)\b' || true)"
LIBM_O2="$(nm -u "$B_O2" | grep -E '\b(sin|cos|tan|atan|exp|log|sqrt|pow|j0|j1|k0|k1|fesetround)\b' || true)"
if [ -n "$LIBM_O0" ] || [ -n "$LIBM_O2" ]; then
    echo "FAIL: unexpected math/fenv symbol in binary: $LIBM_O0 $LIBM_O2" >&2
    exit 1
fi

OUT_O0="$("$B_O0")"
OUT_O2="$("$B_O2")"
OUT_UB="$("$B_UB")"

SHA_O0="$(printf '%s\n' "$OUT_O0" | sha256sum | awk '{print $1}')"
SHA_O2="$(printf '%s\n' "$OUT_O2" | sha256sum | awk '{print $1}')"
SHA_UB="$(printf '%s\n' "$OUT_UB" | sha256sum | awk '{print $1}')"

if [ "$SHA_O0" != "$SHA_O2" ] || [ "$SHA_O0" != "$SHA_UB" ]; then
    echo "FAIL: output mismatch O0=$SHA_O0 O2=$SHA_O2 UBSan=$SHA_UB" >&2
    exit 1
fi

ST_O0="$("$B_O0" --selftest)"
ST_O2="$("$B_O2" --selftest)"
ST_UB="$("$B_UB" --selftest)"
ST_SHA0="$(printf '%s\n' "$ST_O0" | sha256sum | awk '{print $1}')"
ST_SHA2="$(printf '%s\n' "$ST_O2" | sha256sum | awk '{print $1}')"
ST_SHAUB="$(printf '%s\n' "$ST_UB" | sha256sum | awk '{print $1}')"
if [ "$ST_SHA0" != "$ST_SHA2" ] || [ "$ST_SHA0" != "$ST_SHAUB" ]; then
    echo "FAIL: selftest mismatch O0=$ST_SHA0 O2=$ST_SHA2 UBSan=$ST_SHAUB" >&2
    exit 1
fi

GCC_VER="$(gcc --version | head -n 1)"
{
    echo "# C99 Zero-Libm Certification Receipt"
    echo "Compiler: $GCC_VER"
    echo "Flags: $FLAGS"
    echo "FMA=0"
    echo "-O0 == -O2 == UBSan (byte-identical SHA-256: $SHA_O0)"
    echo "libm_symbols: none"
    echo ""
    echo "## Primary certification output"
    printf '%s\n' "$OUT_O0"
    echo ""
    echo "## Paired control and sabotage selftest"
    printf '%s\n' "$ST_O0"
    echo "ALL PASS"
} > "$OUT_RESULTS"

cp "$OUT_RESULTS" "$OUT_RECEIPT"
cat "$OUT_RESULTS"
