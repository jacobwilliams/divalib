#!/usr/bin/env bash
#
# Compatibility tests: compare the modern diva_module against the original
# MATH77 F77 code (compat/math77, with the bug fixes in compat/patches applied).
#
#   1. difftest.F90 is built against both libraries and every scenario is
#      run; the outputs must be byte-identical.
#   2. The original MATH77 demo drivers (drdiva.f, drdivdb.f, drdivx.f) are
#      run and their output compared with the modern drivers in test/
#      (ignoring the extra PASSED / summary lines the modern ones print).
#
# usage:   pixi run bash compat/run.sh          (or any shell with gfortran)
#   env:   FC      compiler           (default gfortran)
#          NSC     number of scenarios (default: all)
#          UNPATCHED=1  compare against the unpatched MATH77 code instead
#                       (scenarios that hit the fixed bugs will then differ
#                       or time out)

set -u
here="$(cd "$(dirname "$0")" && pwd)"
root="$(dirname "$here")"
FC=${FC:-gfortran}
NSC=${NSC:-37}
FL=(-g -O0 -fno-range-check)
B="$here/build"

rm -rf "$B"
mkdir -p "$B/orig" "$B/new" "$B/out"

# --- original library (patched copy of the MATH77 sources) ---------------
cp "$here"/math77/* "$B/orig/"
if [ -z "${UNPATCHED:-}" ]; then
    (cd "$B/orig" && patch -s -p1 < "$here/patches/math77-bugfixes.patch") || exit 1
fi
(cd "$B/orig" && "$FC" -std=legacy -w "${FL[@]}" -c d1mach.f90 diva.f divadb.f \
    divag.f dmess.f dzero.f mess.f optchk.f) || exit 1
orig_objs=(d1mach.o diva.o divadb.o divag.o dmess.o dzero.o mess.o optchk.o)

# --- modern library --------------------------------------------------------
(cd "$B/new" && for f in diva_constants divaev_module divasc_module \
    divamc_module messages_module diva_module; do
    "$FC" "${FL[@]}" -c "$root/src/$f.f90" || exit 1
done) || exit 1
new_objs=(diva_constants.o divaev_module.o divasc_module.o divamc_module.o \
    messages_module.o diva_module.o)

# --- harness ---------------------------------------------------------------
(cd "$B/orig" && "$FC" "${FL[@]}" -cpp "$here/difftest.F90" "${orig_objs[@]}" \
    -o difftest) || exit 1
(cd "$B/new" && "$FC" "${FL[@]}" -cpp -DNEWLIB "$here/difftest.F90" \
    "${new_objs[@]}" -o difftest) || exit 1

run() {  # run with a 20 second time limit
    perl -e 'alarm 20; exec @ARGV' "$@"
}

fail=0
for i in $(seq 1 "$NSC"); do
    run "$B/orig/difftest" "$i" > "$B/out/$i.orig" 2>&1; r1=$?
    run "$B/new/difftest"  "$i" > "$B/out/$i.new"  2>&1; r2=$?
    if cmp -s "$B/out/$i.orig" "$B/out/$i.new" && [ "$r1" = "$r2" ]; then
        echo "scenario $i: same"
    else
        echo "scenario $i: DIFFERENT (rc=$r1/$r2)  diff $B/out/$i.orig $B/out/$i.new"
        fail=1
    fi
done

# --- demo drivers ----------------------------------------------------------
for d in drdiva drdivdb drdivx; do
    (cd "$B/orig" && "$FC" -std=legacy -w "${FL[@]}" $d.f "${orig_objs[@]}" -o $d) || exit 1
    (cd "$B/new" && "$FC" "${FL[@]}" "$root/test/$d.f90" "${new_objs[@]}" -o $d) || exit 1
    run "$B/orig/$d" > "$B/out/$d.orig" 2>&1
    run "$B/new/$d" 2>&1 | grep -v -e '^PASSED' -e '^output points' > "$B/out/$d.new"
    if cmp -s "$B/out/$d.orig" "$B/out/$d.new"; then
        echo "driver $d: same"
    else
        echo "driver $d: DIFFERENT  diff $B/out/$d.orig $B/out/$d.new"
        fail=1
    fi
done

if [ $fail = 0 ]; then echo "All compatibility tests PASSED"; else echo "Compatibility tests FAILED"; fi
exit $fail
