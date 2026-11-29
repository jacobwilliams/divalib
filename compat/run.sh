#!/usr/bin/env bash
#
# Compatibility tests: compare the modern diva_module against the original
# MATH77 F77 code (compat/math77, with the bug fixes in compat/patches applied).
#
#   1. difftest.F90 is built against both libraries and every scenario is
#      run; the outputs must be byte-identical.  Likewise dzerotest.F90 for
#      the zero finder DZERO.
#   2. The original MATH77 demo drivers (drdiva.f, drdivdb.f, drdivx.f) are
#      run and their output compared with the modern drivers in test/
#      (ignoring the extra PASSED / summary lines the modern ones print).
#
# usage:   pixi run bash compat/run.sh          (or any shell with gfortran)
#   env:   FC      compiler           (default gfortran)
#          NSC     number of scenarios (default: all)
#          COVERAGE=1   build the modern library with gcov instrumentation
#                       and write line coverage to compat/build/new/*.gcov
#          UNPATCHED=1  compare against the unpatched MATH77 code instead
#                       (scenarios that hit the fixed bugs will then differ
#                       or time out)

set -u
here="$(cd "$(dirname "$0")" && pwd)"
root="$(dirname "$here")"
FC=${FC:-gfortran}
NSC=${NSC:-78}
FL=(-g -O0 -fno-range-check)
B="$here/build"

rm -rf "$B"
mkdir -p "$B/orig" "$B/new" "$B/out"

# --- original library (patched copy of the MATH77 sources) ---------------
cp "$here"/math77/* "$B/orig/"
if [ -z "${UNPATCHED:-}" ]; then
    (cd "$B/orig" && patch -s -p1 < "$here/patches/math77-bugfixes.patch") || exit 1
fi
# MATH77 relies on local variables keeping their values between calls (static
# storage, as most F77 compilers of its time did), so compile it that way.
(cd "$B/orig" && "$FC" -std=legacy -w -fno-automatic "${FL[@]}" -c d1mach.f90 diva.f divadb.f \
    divag.f dmess.f dzero.f mess.f optchk.f) || exit 1
orig_objs=(d1mach.o diva.o divadb.o divag.o dmess.o dzero.o mess.o optchk.o)

# --- modern library --------------------------------------------------------
NFL=("${FL[@]}")
if [ -n "${COVERAGE:-}" ]; then NFL+=(--coverage); fi
(cd "$B/new" && for f in diva_constants messages_module dzero_module diva_module; do
    "$FC" "${NFL[@]}" -c "$root/src/$f.f90" || exit 1
done) || exit 1
new_objs=(diva_constants.o messages_module.o dzero_module.o diva_module.o)

# --- harness ---------------------------------------------------------------
(cd "$B/orig" && "$FC" "${FL[@]}" -cpp "$here/difftest.F90" "${orig_objs[@]}" \
    -o difftest) || exit 1
(cd "$B/new" && "$FC" "${NFL[@]}" -cpp -DNEWLIB "$here/difftest.F90" \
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

# --- zero finder -----------------------------------------------------------
(cd "$B/orig" && "$FC" "${FL[@]}" -cpp "$here/dzerotest.F90" "${orig_objs[@]}" \
    -o dzerotest) || exit 1
(cd "$B/new" && "$FC" "${NFL[@]}" -cpp -DNEWLIB "$here/dzerotest.F90" \
    "${new_objs[@]}" -o dzerotest) || exit 1
run "$B/orig/dzerotest" > "$B/out/dzero.orig" 2>&1; r1=$?
run "$B/new/dzerotest"  > "$B/out/dzero.new"  2>&1; r2=$?
if cmp -s "$B/out/dzero.orig" "$B/out/dzero.new" && [ "$r1" = "$r2" ]; then
    echo "dzero: same  ($(grep -c '^case' "$B/out/dzero.new") searches)"
else
    echo "dzero: DIFFERENT (rc=$r1/$r2)  diff $B/out/dzero.orig $B/out/dzero.new"
    fail=1
fi

# --- demo drivers ----------------------------------------------------------
for d in drdiva drdivdb drdivx; do
    (cd "$B/orig" && "$FC" -std=legacy -w -fno-automatic "${FL[@]}" $d.f "${orig_objs[@]}" -o $d) || exit 1
    (cd "$B/new" && "$FC" "${NFL[@]}" "$root/test/$d.f90" "${new_objs[@]}" -o $d) || exit 1
    run "$B/orig/$d" > "$B/out/$d.orig" 2>&1
    run "$B/new/$d" 2>&1 | grep -v -e '^PASSED' -e '^output points' > "$B/out/$d.new"
    if cmp -s "$B/out/$d.orig" "$B/out/$d.new"; then
        echo "driver $d: same"
    else
        echo "driver $d: DIFFERENT  diff $B/out/$d.orig $B/out/$d.new"
        fail=1
    fi
done

if [ -n "${COVERAGE:-}" ]; then
    (cd "$B/new" && for t in "$root"/test/test_*.f90; do
        n=$(basename "$t" .f90)
        "$FC" "${NFL[@]}" "$t" "${new_objs[@]}" -o "$n" && ./"$n" > /dev/null
    done
    gcov diva_module.gcda dzero_module.gcda > /dev/null 2>&1)
    echo "coverage: $B/new/diva_module.f90.gcov $B/new/dzero_module.f90.gcov"
fi

if [ $fail = 0 ]; then echo "All compatibility tests PASSED"; else echo "Compatibility tests FAILED"; fi
exit $fail
