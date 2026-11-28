# Modernization log

This file records how DIVA is being converted from the MATH77 Fortran 77
library to a modern Fortran fpm package. It covers the bugs found in the
original code and the conversion steps done so far.

- **Reference version:** the original MATH77 code (2015 release), kept
  unmodified in [compat/math77](compat/math77).
- **Equivalence checks:** after every step, these must pass:
  - `fpm test`, the unit and regression tests in `test/`;
  - `pixi run compat`, which compares against the F77 code (see
    [compat/README.md](compat/README.md)).

## Bugs fixed

### In the original MATH77 code

Each of these fixes is also applied to the F77 code in
[compat/patches/math77-bugfixes.patch](compat/patches/math77-bugfixes.patch),
and each has a regression test in
[test/test_regressions.f90](test/test_regressions.f90).

1. **Option 5 with `K5 < 0` crashed or looped forever** (`DIVAA`, after
   label `2060`).
   - **Symptom:** when the output points are given as blocks described in
     `KORD` (`K5 < 0`), the code never stopped looking for the next block.
     It read past the end of the block list in `KORD`, and either looped
     forever or ran off the end of the array.
   - **Cause:** the test `IOP5 < 0` came before the end-of-list test
     (`J1 /= 4`), so the end of the list was never detected.
   - **Fix:** the test is now `(IOP5 < 0) .and. (J1 /= 4)`.

2. **Setting `KORD(1) < 0` to get a return to the caller never resumed**
   (`DIVA`, `DIVAA`).
   - **Expected behavior:** the documentation says DIVAF or DIVAO can set
     `KORD(1) < 0` to make DIVA return, and calling DIVA again then continues
     the integration.
   - **Symptom:** `KORD(1)` was left negative and nothing recorded that this
     was a user return. Every later call returned immediately, so the
     integration never continued.
   - **Fix:** a new flag `USRRET` (in `divamc_module`) records the user
     return. On the next call, `KORD(1)` is restored from `KORD1I` and the
     integration continues where it stopped.

3. **Extrapolating G-stops (option 7) were reported forever** (`DIVAG`,
   label `400`).
   - **Symptom:** after reporting an extrapolating G-stop, `IGFLG` was not
     reset, so the next call reported the same stop again.
   - **Fix:** when no G-stop of the current type is pending, set `IGFLG = 2`.

4. **A spurious interpolating G-stop was reported after an extrapolating
   one** (`DIVAG`, label `400`).
   - **Symptom:** `IGSTOP` of the other G-stop type was never cleared. DIVAG
     reused the old index, flipped the sign history (`GT`) of a G function
     that had not changed sign, and so reported an interpolating G-stop that
     wasn't there, at an earlier time.
   - **Fix:** ignore `IGSTOP` unless `IGTYPE` says a stop of that type is
     pending.

5. **`drdivx.f` demo driver segfaulted.**
   - **Symptom:** the driver crashed when run.
   - **Cause:** it passes `DIVAF` and `DIVAO` as arguments but does not
     declare them `EXTERNAL`, so the compiler treated them as variables.
   - **Fix:** the patch adds the declaration. In the modern code the
     explicit `diva_func` interface makes this mistake impossible.

### In the earlier f90 refactor in this repository

6. **`DIVADB` printed zeros instead of about 20 internal variables.**
   - **Cause:** commit `307f4ad` commented out the `EQUIVALENCE` statements
     in `divamc_module` (`rvc2`↔`dnoise`, `dvc1`↔`tg`, `dvc2`↔`hc`). The
     debug dump relies on them.
   - **Fix:** the equivalences are restored.
   - **Outstanding:** they will go away when the COMMON blocks are
     replaced, and `DIVADB` will need rewriting then.

### Known gaps (not bugs)

- `DIVADE`, the delay-equation version described in the documentation
  (`refs/`), is not part of these sources.

## Modernization steps

| # | Step | Status |
|---|---|---|
| 1 | Builds as an fpm package with gfortran 15, debug and release profiles (`-Werror=implicit-interface`). | done |
| 2 | Module made `private`; public API is `diva, divaa, divaco, divadb, divag, divain, divaop` plus the abstract interface `diva_func` for the user's `DIVAF`/`DIVAO`. | done |
| 3 | Tests: the three MATH77 demo drivers rewritten in modern style, checking against the exact solution; regression tests for the bugs above; compatibility harness in `compat/`. | done |
| 4 | All 129 arithmetic IFs converted to logical IF / GO TO. | done |
| 5 | `double precision` → `real(wp)`; `1.D-3`-style literals → `1.0e-3_wp`. | done |
| 6 | `DIVACO`: `intent(out)` arguments; unused slots of `ID`/`RD` set to zero instead of left undefined. | done |
| 7 | Replace the COMMON blocks (`divamc`, `divasc`, `divaev`) with a derived-type state. This allows thread safety and several integrations at once. `DIVADB` must be rewritten, because it depends on storage association. | planned |
| 8 | Restructure GO TO and computed GO TO code into structured loops / `select case`, one routine at a time. | planned |
| 9 | Modern front end: a solver type with named options instead of `IOPT` codes, and allocatable work arrays. `DIVA` kept as a wrapper for existing code. | planned |
| 10 | Simplify or replace the `MESS` message/formatting system (`messages_module`). | planned |

Remaining compiler warnings are style warnings only: COMMON, EQUIVALENCE,
labeled DO, computed GO TO, and unused parameters. There are also
maybe-uninitialized warnings in `MESS`, which are false positives.
