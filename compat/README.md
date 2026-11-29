# Compatibility tests against the original MATH77 code

This directory checks that the modern `diva_core` (in `src/`) gives exactly
the same results as the original MATH77 Fortran 77 code it came from.

| Path | Contents |
|---|---|
| `math77/` | The original MATH77 sources, unmodified (from commit `68a68b1`, the 2015 MATH77 release). Never edit these. |
| `patches/math77-bugfixes.patch` | The bug fixes made in `src/` (and one modernized message text), applied to the F77 code so the two versions can be compared. See [../MODERNIZATION.md](../MODERNIZATION.md). |
| `difftest.F90` | Test harness with 82 scenarios that together exercise nearly every DIVA option and many error paths. It is compiled twice: against the F77 objects, and with `-DNEWLIB` against `diva_core`. |
| `dzerotest.F90` | Differential test of the zero finder DZERO (97 searches, every iterate printed), compiled the same two ways. |
| `run.sh` | Builds everything in `compat/build/` and compares the results byte-for-byte. |

The F77 code is compiled with `-fno-automatic` (all local variables
static). MATH77 relies on locals keeping their values between calls, as
they did with most F77 compilers of its time. See bug 5 in
[MODERNIZATION.md](../MODERNIZATION.md).

## Running

```sh
pixi run compat            # or: bash compat/run.sh   (needs gfortran and perl)
```

What `run.sh` checks:

It runs every harness scenario, and the DZERO test, against both libraries. The test programs' own output (solutions, outputs, return codes, statistics, every DZERO iterate), printed at full precision, and the exit codes must be identical.

The messages (errors, warnings, diagnostic print and debug dumps) are not compared: the modern library writes them differently. In the `-DNEWLIB` build the harness turns on `stop_on_fatal`, so that both versions stop at the same fatal errors. The MATH77 demo drivers are not compared either, because their output is mostly debug print; the modern drivers in `test/` check their own results.

Options, set as environment variables:

| Variable | Effect |
|---|---|
| `FC=...` | Use a different compiler (default `gfortran`). |
| `NSC=n` | Run only scenarios 1 to n. |
| `COVERAGE=1` | Also build the modern library with gcov and write line coverage of `diva_core` and `dzero_module` to `compat/build/new/*.f90.gcov`. |
| `UNPATCHED=1` | Compare against the F77 code without the patch. Scenarios 10, 13, 28, 35, 36, 37, 50, 52, 53 and 80 (bug fixes) then differ, crash or time out. |

## Rules for changes

- **Refactoring that should not change behavior** (restructuring, renaming, kind changes, and so on): `run.sh` must still pass.
- **A bug fix:** make the same fix in `patches/math77-bugfixes.patch`, so the comparison is still like for like. Add a regression test to `test/` and record the bug in `MODERNIZATION.md`.
- **A new feature:** add a scenario to `difftest.F90` only if the F77 code can run it too.
- **No Inf or NaN in the tests.** The F77 code still has arithmetic IFs, and where an arithmetic IF sends a NaN depends on the processor (ARM and x86-64 differ). So no scenario may produce Inf or NaN; the DZERO pole function is kept finite for this reason.
- **Platform differences** can be checked on Apple Silicon by running the suite as x86-64 builds under Rosetta: `pixi exec --platform osx-64 -s "gfortran=16.*" -- bash compat/run.sh`.
