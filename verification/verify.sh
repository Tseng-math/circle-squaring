#!/usr/bin/env bash
# Reproduce the finite verifications in Section 14.
set -euo pipefail
export LC_ALL=C

usage() {
    printf '%s\n' 'Usage: bash verification/verify.sh [all|lower|four|five]' >&2
    exit 2
}

(( $# <= 1 )) || usage
part=${1-all}
case "$part" in
    all|lower|four|five) ;;
    *) usage ;;
esac
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
if [[ ! $OMP_NUM_THREADS =~ ^[1-8]$ ]]; then
    printf '%s\n' 'OMP_NUM_THREADS must be an integer from 1 to 8.' >&2
    exit 2
fi

src=$(cd -- "$(dirname -- "$0")" && pwd -P)
(cd -- "$src" && sha256sum --check --strict --quiet SHA256SUMS)
printf 'Checksums verified. Using %s OpenMP threads.\n' "$OMP_NUM_THREADS"

base=${TMPDIR:-/tmp}
if [[ -z ${TMPDIR:-} && ! -w /tmp ]]; then base=$src; fi
base=$(cd -- "$base" && pwd -P)
work=$(mktemp -d "$base/circle-squaring.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work"
cd -- "$work"

compile() {
    local group=$1 standard=$2 name
    shift 2
    for name in "$@"; do
        g++ -std="$standard" -O3 -march=native -fopenmp -fwrapv -D_GLIBCXX_ASSERTIONS \
            "$src/$group/$name.cpp" -o "$name"
    done
}

# Preserve the entire numerical output for the independent checks.
run() {
    local log=$1
    shift
    if ! "$@" > "$log" 2>&1; then
        cat -- "$log" >&2
        printf 'Verification failed in %s.\n' "$1" >&2
        exit 1
    fi
}

expect() {
    if ! grep -Eq -- "$2" "$1"; then
        cat -- "$1" >&2
        printf 'Unexpected verification result in %s.\n' "$1" >&2
        exit 1
    fi
}

if [[ $part == lower || $part == all ]]; then
    printf '\nThree isometries (Section 2 and Appendix A)\n'
    compile lower c++17 exact
    run example.txt python3 -I "$src/lower/example.py"
    printf '%s\n' 'Five-point example verified. Traversing the eight parameter boxes.'
    run exclusion.txt ./exact
    expect exclusion.txt '^PASS: masks \[0,4\), both corner cases\.$'
    python3 -I "$src/lower/bounds.py" exclusion.txt
    printf '%s\n' 'LOWER PASS'
fi

if [[ $part == four || $part == all ]]; then
    printf '\nFour direct isometries (Sections 9 and 10 and Appendix B)\n'
    compile four c++17 grid pre collect verify raster core
    cp -- "$src/four/"{profile,adjustments}.txt .
    mkdir expanded pretab
    printf '%s\n' 'Checking the lattice counts and the discrepancy tail.'
    run bounds.txt ./grid
    python3 -I "$src/four/constants.py" bounds.txt
    run enclosures.txt ./pre
    printf '%s\n' 'Enumerating the phase configurations.'
    run configurations.txt ./collect
    expect configurations.txt '^END 1024 679616 mx [0-9]+ bits 113 unknown 0 '
    printf '%s\n' 'Checking the finite networks in all 1,024 phase tiles.'
    run networks.txt ./verify
    expect networks.txt '^PASS 1024 tiles, 679616 cases, 0 failures\.$'
    expect networks.txt '^END tiles 1024 cases 679616 failed 0 boxes 685927 .* cubes 83 '
    printf '%s\n' 'All 679,616 networks verified. Checking the positive support and the core.'
    ./raster > mask.bin 2> raster.txt || { cat raster.txt >&2; exit 1; }
    expect raster.txt '^PASS raster 1024 679616$'
    run core.txt ./core < mask.bin
    diff -u - core.txt <<'COUNTS'
rot 0
min 14 zeros 0
min 5 zeros 0
min 3 zeros 0
add 0 64053
add 1 16
add 2 0
0 81066 24381
1 3780 1881
2 497 44
3 0 0
COUNTS
    printf '%s\n' 'FOUR PASS'
fi

if [[ $part == five || $part == all ]]; then
    printf '\nFive translations (Sections 5 to 8 and Appendices C to G)\n'
    compile five c++20 local far near
    run constants.txt python3 -I "$src/five/constants.py"
    printf '%s\n' 'Checking the transportation plans and their positive support.'
    run plans.txt ./local "$src/five/weights.txt"
    expect plans.txt '^LOCAL PASS$'
    printf '%s\n' 'All 151,290 tests on 17,564 configurations passed.'
    printf '%s\n' 'Computing the long-time bounds on 14 dyadic intervals.'
    run far.txt ./far 0 14 "$OMP_NUM_THREADS"
    expect far.txt '^total 393663102 '
    expect far.txt '^FAR FINITE PASS$'
    printf '%s\n' 'Computing the short-time bounds on 64 tiles.'
    run near.txt ./near 0 64 "$OMP_NUM_THREADS"
    expect near.txt '^range 0 64 max 54454282$'
    expect near.txt '^NEAR PASS$'
    python3 -I "$src/five/bounds.py" far.txt near.txt
    printf '%s\n' 'FIVE PASS'
fi

if [[ $part == all ]]; then
    printf '\n%s\n' 'ALL CHECKS PASS'
fi
