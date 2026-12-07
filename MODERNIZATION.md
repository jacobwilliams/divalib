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

5. **Results depended on stale local values in DIVACR.**
   - **Cause:** MATH77 assumes that local variables keep their values
     between calls (static storage, as most F77 compilers of its time
     did) without declaring them `SAVE`. With option 18 (groups of
     equations, e.g. variational equations), DIVACR is called once per
     group. When a tolerance group spans two equation groups, the second
     call uses the `EPS` left over from the first; the option 19 order
     grouping variables carry over in the same way.
   - **Symptom:** with today's default stack storage the value is
     whatever happens to be on the stack. The integration hung (scenario
     19 with zero-initialized locals) or gave different results.
   - **Fix:** these variables are now components of `diva_class`
     (`cr_eps`, `cr_ilgror`, ...).
   - **Reference build:** the compat harness compiles the F77 code with
     `-fno-automatic`, the storage model MATH77 was written for.
   - **Check:** the modern library gives identical results for all
     scenarios whether locals start as zero, NaN or garbage
     (`-finit-local-zero` / `-finit-real=snan` / `-finit-integer=...`).
   - **Test:** regression test 4 (option 18 groups sharing one tolerance
     group).

6. **A restart at an event before the next output point gave a spurious
   error** (DIVAA, label 2080).
   - **Symptom:** after a restart (`KORD(1) = 0` in DIVAO, e.g. at a G-stop
     where the derivatives change), DIVA recomputes the next output point.
     If that point is unchanged, which happens whenever the event comes
     before it (for example with no output interval), DIVA reported
     "Print points not properly ordered" and stopped.
   - **Fix:** a flag, `RESTRT`, is set when a restart is requested. While
     it is set, an unchanged output point is accepted, and the flag is
     cleared when the restart begins (labels 710/720).
   - **Tests:** harness scenario 80, and the `test_api` restart test.

7. **`drdivx.f` demo driver segfaulted.**
   - **Symptom:** the driver crashed when run.
   - **Cause:** it passes `DIVAF` and `DIVAO` as arguments but does not
     declare them `EXTERNAL`, so the compiler treated them as variables.
   - **Fix:** the patch adds the declaration. In the modern code the
     explicit `diva_func` interface makes this mistake impossible.

9. **A discontinuity in Y during the starting phase lost the solution**
   (DIVAA, label 700).
   - **Symptom:** after `KORD(1) = 0, KORD(2) = 3` in DIVAO (a jump in Y,
     with the jump stored in Y), the integration continued from Y = the
     jump, not old Y + jump.  It happened whenever the jump came in the
     first few steps, or at the initial point.
   - **Cause:** in the starting phase DIVA does the discontinuity as a
     restart. A restart starts from the values in Y, but Y held only the
     jump.
   - **Fix:** for that case, DIVA adds the jump to the base values (as it
     does for a weak discontinuity) and interpolates the new solution into
     Y before restarting. Compat scenarios 81 and 82 cover it.
   - **Not a bug:** after the starting phase the weak-discontinuity
     method adds the jump at the start of the step that contains the
     discontinuity, so it leaves an error of about `|dy| h |df/dy|`. The
     documentation offers it only for small discontinuities.
     `diva_solver%restart(y)` handles a large jump exactly.
10. **DZERO divided by zero when an iterate was exactly the zero while
    it searched for a sign change** (label 70).
    - **Symptom:** with f of the same sign at both ends, DZERO searches
      outward. If an iterate gave f = 0, it was not taken as the zero; the
      next call divided by it, giving NaN or Inf (a trap with
      `-ffpe-trap`).
    - **Fix:** `TP = 0` is handled like a sign change, and the zero is
      returned.
11. **Option 20 (save the local error estimates) does nothing.** The
    code that stores them is commented out in MATH77 ("Code for ERRSTO
    is inactive"), and no space is reserved for them in F, so the
    difference tables can be stored there. `diva_solver` no longer
    offers it.

### In the `divalib` API

- **The options of one integration stayed in force for the next** one
  with the same solver (DIVA keeps its options between calls). For
  example, `output_points` from one run made the next run without them
  fail with a TSPECS error. `start` now uses a new engine.
- **`restart` and `discontinuity` before `start`** read an unallocated
  array; they now return an error.

### In the earlier f90 refactor in this repository

8. **`DIVADB` printed zeros instead of about 20 internal variables.**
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
| 2 | Module made `private`; explicit abstract interface `diva_func` for the user's `DIVAF`/`DIVAO`. | done |
| 3 | Tests: the three MATH77 demo drivers rewritten in modern style, checking against the exact solution; regression tests for the bugs above; compatibility harness in `compat/`. | done |
| 4 | All 131 arithmetic IFs converted to logical IF / GO TO. | done |
| 5 | `double precision` → `real(wp)`; `1.D-3`-style literals → `1.0e-3_wp`. | done |
| 6 | `DIVACO`: `intent(out)` arguments; unused slots of `ID`/`RD` set to zero instead of left undefined. | done |
| 7 | All solver state in a `diva_class` derived type; COMMON blocks, EQUIVALENCE, SAVE and modified DATA removed from `diva_module`; all routines `recursive` and type-bound (Phase 1 below). | done |
| 8 | Restructure GO TO / computed GO TO into structured code (Phase 2 below). Done: every routine; no GO TO is left. | done |
| 9 | New object-oriented user API: `divalib` / `diva_solver` (Phase 3 below). | done |
| 10 | Thread-safe error reporting (Phase 4 below). | done |

## Plan

Goal: a modern, object-oriented, thread-safe library. **Backward
compatibility with the MATH77 `DIVA` calling sequence is not required.**
Each phase keeps `fpm test` and `pixi run compat` passing. The compatibility
harness is the reference for numerical results, and its `-DNEWLIB` branch is
updated to the new API as the API changes.

### Phase 1 -- state in a derived type (step 7) -- done

How it was done:

- **State type.** The COMMON variables are components of `diva_class`.
  They are default-initialized to zero, matching the zero-filled COMMON
  storage they replace.
- **EQUIVALENCE aliases.** Each alias now has a single storage location:
  - `HH` is `g(1,1)`;
  - `TMARK`, `TMARKX` are `tmarka(1:2)`;
  - `IOP3`…`IOP22`, `IOP21S`, `KEXIT` and `NGSTOP(1:2)` are `iop(3:23)`,
    with `KEXIT` = `iop(17)` and `NGSTOP(k)` = `iop(5+k)`;
  - `IZFLAG` is `iy` and `IGFLGS` is `itolep`. These two pairs really did
    share storage, so they still do.
- **Saved locals.**
  - `IOPIVA` (DIVA) is only needed during the initialization call, so it
    became a local.
  - `EIMINO` and `EXR` (DIVAA) were never changed, so they became
    parameters.
  - The others became components: DIVAA `sigmas, aa_tp…, disadj, ldis`;
    DIVACR `koutko, lkqmax`; DIVAHC `hc_gg, hc_w`; DIVAOP `iopts, liopt`;
    DIVAG `gold, told, tsave`.
  - The saved variables of DZERO are in a private `dzero_state` type,
    held in `diva_class`.
- **Modified DATA arrays.** The `MACT*` message-action arrays are now
  plain locals, set from a parameter on each call. OPTCHK writes into a
  local copy of its message text.
- **Calls.** All routines take the solver as their first argument. The
  public ones are type-bound: `diva, divaa, divaco, divadb, divag, divain,
  divaop`.
- **Callbacks.** `diva_func` is now `(me, tspecs, y, f, kord)`, where `me`
  is the calling solver.
- **`recursive`.** Every routine is `recursive`, so a callback may run
  another integration, and locals live on the stack, not in static
  storage.
- **`D1MACH`** is gone, replaced by intrinsics (`epsilon`, `huge`,
  `radix`, `digits`).
- **Tests.** `test/test_instances.f90` checks that two solvers give
  bit-identical results when run alone, interleaved through reverse
  communication, or one nested inside the other's output routine. It
  also checks a user extension of `diva_class` carrying problem data.

**Remaining global state:** `messages_module` (`MESS`/`DMESS`) still has
COMMON blocks and SAVEd variables. It is only used when printing
diagnostics and errors, and is handled in Phase 4.

The original plan for this phase:

- Replace the `divamc`, `divasc`, `divaev` COMMON blocks and their
  EQUIVALENCEs with components of a `diva_class` type, and delete those
  modules.
- Move all hidden saved state into the type, so that several solvers can
  run at the same time, nested or in different threads:
  - `SAVE`d locals in DIVA, DIVAA, DIVACR, DIVAHC, DIVAOP, DIVAG;
  - `DATA` variables that are modified at run time.
  - DZERO's saved state becomes its own `dzero_state` type, held in
    `diva_class`.
- Make `DATA` constants that never change into `parameter`s.
- Make machine-dependent values (`divaev`) `parameter`s computed from
  intrinsics, replacing `D1MACH`.
- All routines become type-bound procedures. DIVAF and DIVAO receive the
  solver object (`class(diva_class)`), so a user can extend the type to
  carry problem data and can call `me%divag` / `me%divain` from the
  callbacks.
- `DIVADB` is rewritten to print the components directly; it used
  EQUIVALENCE to read the COMMON blocks as arrays.

### Phase 2 -- structured control flow (step 8) -- done

Progress:

- **Restructured, with intents on all arguments:** DIVACO, DIVABU, DIVAIN,
  DIVAPR, DIVAHC, DIVAOP, DIVAG, DIVACR, DZERO, OPTCHK, DIVADB, DIVA,
  DIVAA. No GO TO, arithmetic IF, computed GO TO or labelled DO is left
  in the library.  (The message processor `messages_module`, which still
  had about 140, was removed in Phase 4.)
  - Every GO TO is gone; the routines use `if`/`select case`, `do`
    loops, and internal procedures for shared code.
  - In DIVAG each labelled block became an internal procedure named for
    what it does. The routine is a state machine for locating G-stops.
  - Comparisons keep their branch direction when a NaN is involved; for
    example, `if (x > 0) goto A` followed by the else branch is written
    `if (.not. (x > 0))`.
- **Constants:** DIVAOP, DIVAIN and DIVAG messages and tables are
  `parameter`s. DIVAHC's `b(k) = 1/(k(k+1))` table is computed at compile
  time; the values are bit-identical to the old literals.
- **Unreachable code removed.** The stiff-equation and delay-equation
  support was never finished in MATH77, and its branches cannot run:
  - `maxdif`, `kqmaxd`, `method` and `iopst` are always 0;
  - `nyny = ny + 1 > 0`;
  - `ldt` is never -1 or 2;
  - integration orders are validated to be >= 1.

  The branches removed for these reasons:
  - DIVAIN: the `INTEG < 0` (differentiation) branches, `LDT = -1`,
    `LDT = 2` (CSUM), `NYNY < 0`, and negative orders;
  - DIVAPR: the stiff (`KQQ < 0`) branch and the constant `INTEGS = -1`.
- **New harness scenarios (38--54), so the restructured paths are
  compared against the F77 code:**
  - DIVAIN called at the wrong time, and extrapolating too far;
  - negated options, `-2` (reset all), `-12`, `-1111`;
  - option errors and the HMIN > HMAX warning; option 2;
  - G-stops in the first step, just after an output point, and
    interpolating and extrapolating stops at the same `t`;
  - DIVAG called with a bad `KORD`.
- **DIVACR.**
  - Each equation now goes through tolerance, then error estimate and
    noise test, then order selection (with the option 19 grouping as
    internal procedures), then bookkeeping, then the dump check and
    correction.
  - The EQUIVALENCE of `TPS1..TPS4` with `TEMPA` became explicit array
    assignments.
  - Removed as unreachable: the `ldt = -5` instability branch (`s` is 0
    just before the test `s + 0.125 >= 0`) and the zero and negative
    order branches.
- **Phase 1 regression found and fixed.** `MACT2` in DIVACR describes a
  MESS table, and MESS keeps the table's row counter in `MACT2(2)`
  between calls. Phase 1 had reset it on every call, so with a partial
  table the header was printed on every step (option 10 with an
  equation selection, or option 18 groups). It is now the per-solver
  component `cr_mact2`. Harness scenario 55 covers this.
- **DZERO** moved to its own module, `dzero_module`.
  - Its public type `dzero_state` holds the state of one search, so the
    root finder can also be used on its own.
  - It was restructured into internal procedures.
  - `compat/dzerotest.F90` compares it with the original F77 DZERO,
    printing every iterate, over 97 searches. The functions include
    simple, multiple and flat roots, a jump discontinuity, a pole, no
    zero, a zero outside the interval, exact zeros, noise, and
    staircase and steep functions, each with tolerances > 0, = 0 and
    < 0. Diagnostic print and misuse are also covered.
- **More harness scenarios (55--57):** option 10 printing selected
  equations, and weak discontinuities flagged from DIVAO with
  `KORD(2) = 2` and `3`.
- **Coverage:** `COVERAGE=1 compat/run.sh` writes line coverage of
  `diva_module` and `dzero_module`, which shows what the harness and
  tests exercise.
- **DIVA.** The input checks are internal procedures:
  - checking TSPECS, including the option 5 output-point blocks;
  - checking KORD, which validates the option 18/10/19/16 vectors through
    one shared `check_option`;
  - checking Y and F, and reporting errors.

  Errors are reported and checking continues, as before. The local
  EQUIVALENCE `NXTCHK = INTCHK(1)` is gone. The error path for option 5
  with `0 < K5 < 5` read `KORD(IHI)` with `IHI` never set; `IHI` now
  starts at 0. That message prints no indices, so the output is
  unchanged.
- **OPTCHK** and **DIVADB** are restructured.
  - `MACT6` in DIVADB was a second piece of hidden state that Phase 1
    missed: MESS writes the number of digits into it, because its action
    code `NEDDIG` is negative. It is now a per-call local.
  - Only MESS action codes that are negative write into the action
    array, and this was the only such use in `diva_module`. Positive
    codes set MESS's own state, which is Phase 4.
- **Message wording.** The text "Option 5 argument must be <= 0 or > 4."
  uses modern operators; the earlier f90 conversion in this repository
  had changed it from `.le.`/`.gt.`. The compat patch makes the same
  change to the F77 copy, so the comparison stays exact.
- **More harness scenarios (58--72):**
  - options sharing KORD space;
  - F too small for all the differences, and F much too small;
  - DIVA's input errors: NTE = 0, bad option 5 settings and blocks, bad
    equation orders (options 17 and -17), no option 16, bad tolerance
    groups, and bad option 18/19/10 vectors.
- **DIVAA**, the main integration loop, is now an explicit state machine:
  `machine: do` / `select case (next)`.
  - Each original statement label that was a jump target is a state
    named after it (`s1110` is label 1110), so the code can still be
    compared with MATH77 and its comments. There were 121 states (103 after the merging described below).
  - A GO TO became `next = sNNNN; cycle machine`, and a computed GO TO
    became a `select case`.
  - The translation was done by a script after hand-restructuring the
    local loops at labels 710--715 (discontinuity adjustment) and
    1990--2060 (selecting the next output point).
  - DIVAA cannot simply be split into procedures that call each other:
    its jump graph has cycles, including the step loop itself, so the
    call stack would grow on every step. Breaking it into higher-level
    procedures (start, step, stepsize selection, output) belongs with the
    new API (Phase 3). (Solved in step 3 below: a run of the procedures
    stops where DIVAA waits for derivatives or output, so the stack does
    not grow from step to step.)
- **More harness scenarios (73--78):** noise limiting the precision
  (absolute and relative error), step size < HMIN, TN + H = TN,
  options 18 + 19, and option 18 with a tolerance group spanning the
  equation groups.
- **Note:** fpm 0.13 does not always rebuild the test programs when only
  a module they use changes. After changing the layout of `diva_class`,
  run `fpm clean --all` before `fpm test`.

The original plan for this phase:

- Replace GO TO with structured code, one routine at a time, smallest
  first: DIVACO, DIVABU, DIVAIN, DIVAPR, DIVAHC, DIVAOP, DIVAG, DIVACR,
  DZERO, DIVAA, DIVA.
- Turn computed GO TOs into `select case`, and labeled DO into
  `do`/`end do`.
- Add `intent` to all dummy arguments.

### Phase 3 -- object-oriented API (step 9)

**Layers.**

| Module | Contents | Who uses it |
|---|---|---|
| `divalib` (new) | `diva_solver`, named settings, status/event constants | applications |
| `diva_core` (today's `diva_module`, renamed) | `diva_class`, the IOPT/KORD/F engine | compat harness, expert users |
| `dzero_module` | stand-alone zero finder | unchanged |

- `diva_solver` holds a `diva_class`. It builds the IOPT/KORD/F layout
  from named settings and uses reverse communication internally
  (options 13/14), so no user routine ever sees KORD codes.
- After the API is settled, DIVAA is split into real procedures
  underneath it, checked against the compat harness.

**Setup.**

```fortran
call s%initialize(neq=2, order=2, derivs=f, status=istat) ! order: scalar or order(:)
call s%set_tolerance(1.0e-10_wp)                          ! or tolerance groups (option 16):
call s%add_tolerance_group(last=2, tol=1.0e-10_wp)
call s%add_tolerance_group(last=4, tol=1.0e-8_wp, kind=diva_relative)
call s%set_step(h0=, hmin=, hmax=, hinc=, hdec=, fixed=)   ! option 12
call s%set_events(n_interpolating=, n_extrapolating=, g=, tol=) ! options 6, 7, 21
call s%set_equation_groups([2, 4])   ! option 18
call s%set_order_groups(...)         ! option 19
```

- The solver allocates its own work space; there is no IDIMF, IDIMK or
  IDIMT.
- Invalid settings return a status code and message; nothing is
  printed and nothing stops.

**Running.**

- `call s%start(t0, y, tf=, output_interval=, output_points=, skip_initial=,
  every_n_steps=, report_step_changes=, final=)`. These replace options 1,
  3, 4, 5 and 8 and TSPECS. `y` uses DIVA's layout: `d_i` values for each
  equation.
- `call s%integrate(tout, y, istat)` interpolates to `tout`; it uses
  option 2 on the fly.  `istat` is 0, `DIVA_EVENT` (stopped at an event), `DIVA_ERROR`, or
  `DIVA_WARNING`: `tout` was reached, but DIVA gave a warning on the way
  (in `s%message()`). Before, warnings were dropped silently.
- `call s%advance(event)` is an event loop. The events are `diva_output`,
  `diva_step`, `diva_event_found` (with `s%event_index()`), `diva_finished`
  and errors. After a G-stop, `s%restart()` or `s%discontinuity(dy)` can
  be called.

**User routines.**

- `derivs(me, t, y, f)`: `f(i)` is the highest derivative of equation `i`.
- `g(me, t, y, g)`: the event functions. The solver runs the DIVAG
  protocol itself.
- `me` is `class(diva_solver)`, so users can extend the type to carry
  data. `me%group()` gives the option 18 group being evaluated.

**Queries.**

- `s%t()`, `s%y()`, `s%h()`, `s%step_count()`;
- `s%interpolate(t, y, f)` (`f`: the highest derivatives);
- `s%stats()`, `s%dump(unit, level)`;
- `s%status()`, `s%message()`.

**Steps.**

1. Build `divalib` on the unchanged engine. Port the tests to it, and
   add API tests that compare with exact solutions and with direct
   engine runs.
2. Split DIVAA into procedures underneath it.
3. Phase 4 follows.

Option 9 (saving the solution) is left out at first.

**Decisions taken (the proposed defaults):**

- callbacks are procedure arguments, and `me` is `class(diva_solver)`;
- `diva_core` stays public;
- the names are `divalib`, `diva_solver` and `DIVA_*`;
- options 9 and 10 are only available through `diva_core`; DIVADB is
  available as `s%dump()`.

**Step 1 -- done.**

- `src/divalib.f90` implements the API on top of the engine (now in
  module `diva_core`, file `src/diva_core.f90`).
- **Events from `advance`:** `DIVA_INITIAL`, `DIVA_OUTPUT`, `DIVA_FINAL`,
  `DIVA_N_STEPS`, `DIVA_POINT`, `DIVA_STEP`, `DIVA_STEP_CHANGE`,
  `DIVA_EVENT`, `DIVA_FINISHED`, `DIVA_WARNING`, `DIVA_ERROR`. The output
  events have DIVA's `KORD(1)` values.
- **Event functions:** one routine `g(me, t, y, g)` computes all of them;
  the first `n_interpolating` are interpolating, the rest extrapolating.
  The solver runs the DIVAG protocol itself.
- **Option 18 groups:** the solver keeps only the requested group's
  derivatives, so the user's routine can always compute all of them.
  `me%group()` tells which group is wanted, for anyone who wants to skip
  the work.
- **Default initial step:** `1e-3*(tf - t0)`, or `1e-3` if there is no
  `tf`.
- **`test/test_api.f90` (37 checks):**
  - `integrate` and `advance`, with exact solutions, including output
    points, interpolation, interpolating events, and an extrapolating
    event with a restart;
  - tolerance groups, mixed orders, an extended solver type carrying
    data, option 18 groups, and returned errors;
  - a bit-for-bit comparison with a direct `diva_core` run.
- **Benchmarks:** the DIVA runs now go through `divalib`; the results
  are identical.
- **Writing the API found MATH77 bug 6** (restart at an event).

**Additions after step 1.**

- **Fixed step size** (option 12 with a negative argument):
  `s%set_step(h0=h, fixed=.true.)` integrates with step size `h` and no
  error control (DIVA may round `h` slightly so that whole steps reach
  `tf`). `s%change_step(h)` changes it from the end of the current step,
  or at a `DIVA_STEP_CHANGE` event for the next step. If no tolerance is
  set, a fixed step uses a tolerance of 1, so the error test does not
  reject steps.
- **Interpolated derivatives:** `s%interpolate(t, y, f)` also returns the
  highest derivative of each equation at `t`.
- **Statistics:** `s%stats()` returns a `diva_stats`: steps, derivative
  evaluations, the current step size, the integration order of each
  equation, the number of differences kept, and the largest error ratio
  on the last step with its equation (DIVACO).
- `test_api` checks them: every step of a fixed step run, a change of the
  step size, the derivatives of the two-body problem, and the statistics.

- **DIVAF and DIVAO are optional** in `DIVA` and `DIVAA`: they are not
  needed with reverse communication (options 13 and 14), and a missing
  one without its option is a setup error (`KORD(1) = 24`). `divalib` no
  longer passes a placeholder routine. (DIVAA calls them through local
  procedure pointers: gfortran can't call an optional dummy procedure
  from the internal procedures through host association.)

**Step 2 -- done.** DIVAA's state machine is now split into the twelve
sections that the MATH77 code marks with banner comments:

| section | what it does |
|---|---|
| `resume` | continues after a return to the user, or a restart or discontinuity requested by the user |
| `start_integration` | initializes for starting an integration, and computes the initial derivatives |
| `end_of_step` | updates variables at the end of a step, and tests for the various types of output |
| `select_stepsize` | selects the step size for the next step |
| `begin_step` | begins a new step: integration coefficients (DIVAHC), prediction (DIVAPR) |
| `derivatives_and_corrector` | calls DIVAF (or returns), corrects (DIVACR), and tests the error |
| `noise` | handles noise that limits the precision |
| `starting_phase` | special logic for the first steps |
| `error_too_big` | repeats the step with a smaller step size, or restarts |
| `give_output` | interpolates to an output point and calls DIVAO (or returns) |
| `next_output_point` | finds the next output point TMARK (and TMARKX) |
| `return_and_errors` | returns to the user, continues after such a return, and processes errors |

- Each section is a recursive internal procedure with its own small state
  loop. DIVAA's executable part is a dispatcher that calls the section
  owning the current state.
- State codes are still the original label numbers, so a section is a
  range of codes and the code can be compared with MATH77.
- The split was done by a script, and results are byte-identical.
- **The states have names** that say what they do, e.g. `user_restart`,
  `reduce_stepsize`, `test_hmin`, `call_divao`. Each is declared on its
  own line with a description, and its value is still the MATH77 label
  (`user_restart = 700`), so the sections are still label ranges and the
  code can still be compared with `diva.f`. Done by a script; compat
  results are unchanged.
- **The 18 states reached from only one place in their own section are
  merged** into the code that jumped to them (by a script; compat
  results unchanged). 103 states remain. 17 of them are also reached
  from one place only, but from another section; they mark the handoffs
  between sections and are kept.

**Step 3 -- done: no state machine.** DIVAA's 97 remaining states (after
the next output point was made a procedure, `find_next_tmark`) are
replaced by internal procedures that call each other.

- **Where DIVAA stops.** The three states where DIVAA suspended the
  integration became `wait_for_derivatives`, `wait_for_output` and
  `wait_for_user`. They only record what DIVAA waits for and return. A
  short loop in the body of DIVAA then calls DIVAF or DIVAO and goes on
  (`after_derivatives`, `after_output`), or returns to the caller (reverse
  communication, options 13 and 14, or a return to the user); the next
  call goes on in `continue_after_return`, as before.
- **Every other state became a procedure,** and every jump a call: by a
  script, so the meaning is unchanged by construction. Between two stops
  the procedures call each other a few dozen deep at most; every loop of
  the integration goes through a stop, so the stack does not grow from
  step to step. The two local loops left (selecting a new initial step
  size, and finding the next group of equations of option 18) are `do`
  loops.
- **Then cleaned up:** procedures called from one place are inlined
  (where nothing runs after the call), glue procedures of up to three
  statements are inlined at their callers, and the leftovers of the
  labels (`continue`) and of the MATH77 precision converter
  (`! ++ Code for ... is active`) are removed.
- **Result:** 64 internal procedures named for what they do
  (`reduce_stepsize`, `correct_y`, `test_output_point`,
  `report_step_error`, ...), each with a docstring, and no `select case`
  dispatcher, state numbers or `next` variable. The `select case`
  statements left are real decisions (e.g. on KEXIT after an
  extrapolated output). DIVAA's header describes the structure.
- **No `error stop`:** if a run of the procedures ever stopped without
  saying why (a bug), DIVAA reports a fatal internal error and returns
  with `KORD(1) = 25` (`DIVA_ERROR` in `divalib`); it never stops the
  program.
- **Checked:** compat results are bit-for-bit unchanged at every step,
  and all tests pass, also with `-fcheck=all` and floating point traps,
  and in parallel threads.

## Benchmarks

`test/test_benchmarks.f90` (run by `fpm test`) compares DIVA with DDEABM,
FVODE and DLSODE.

- **Solvers:** DIVA; DDEABM; FVODE, the CVODE port, using Adams with
  fixed-point iteration; DLSODE from the modern ODEPACK (0.5.0), using
  Adams with functional iteration (MF = 10). DDEABM, FVODE and ODEPACK
  are dev-dependencies.
- **Problems:** four standard non-stiff test problems with exact
  solutions:
  - a Kepler orbit with e = 0.7, over 5.3 orbits;
  - the Arenstorf orbit, over one period;
  - a harmonic oscillator from t = 0 to 100;
  - y' = y cos t, from t = 0 to 20.
- **Measurement:** derivative evaluations against the maximum error at
  the final time, for tolerances 1e-3 to 1e-13. The tolerance is
  absolute for DIVA and `rtol = atol` for the others.
- **Second order:** the second order problems are also integrated by
  DIVA directly in that form ("DIVA (2nd order)").
- **Plots** are written to `benchmarks/*.svg` and `*.png` with fplotlib.
- **Checks:**
  - every run succeeds;
  - every solver converges: the error falls by at least 1e4 over the
    tolerance range;
  - DIVA needs no more than 3 times the evaluations of the best other
    solver to reach an error of 1e-8.

Evaluations needed for an error of 1e-8 (log-log interpolation; first
run, gfortran 16):

| problem | DIVA | DIVA (2nd order) | DDEABM | FVODE (Adams) | DLSODE (Adams) |
|---|---|---|---|---|---|
| Kepler, e = 0.7 | 2143 | 1960 | 2264 | 4571 | 2982 |
| Arenstorf | 2100 | 2037 | 2464 | not reached | not reached |
| oscillator | 1420 | 610 | 1453 | 5196 | 2417 |
| y' = y cos t | 430 | -- | 477 | 815 | 544 |

DIVA does as well as DDEABM, or slightly better, and needs far fewer
evaluations than FVODE's Adams method. DLSODE, from the same LLNL
family as CVODE (Nordsieck history arrays), lies between them: 1.3 to 1.7
times DIVA's evaluations, about half of FVODE's on the Kepler orbit and
the oscillator. On the Arenstorf orbit it is as efficient as DIVA along
its whole curve, but its error at the final time stays above 1e-8 (1.7e-8
at tol = 1e-13), so "not reached" means out of the tolerance range there,
not inefficient; FVODE's error stops falling much earlier. Integrating the second order form
directly reduces the cost further; on the oscillator it needs half the
evaluations. At tol = 1e-13 DIVA reports that the tolerance is too small
for the precision. It raises the tolerance and, when called again,
continues.

**Compiler:** the project now uses gfortran 16 (`pixi.toml`). FVODE needs
it: with gfortran 15, private procedures of `fvode_core` that its
submodules call are not linkable.


### Phase 4 -- error reporting (step 10) -- done

**First step (since replaced):** the state of the MATH77 message
processor (`MESS`/`DMESS`, about 2,400 lines) was moved into a per-solver
`mess_state` type, keeping its output byte-identical.

**Then MESS was removed entirely**, with `messages_module`:

- **What it was:** every message used a template string of `$`-coded
  fragments (`$I`, `$F`, `$B`, `$E`, ...), action arrays (`MACT`),
  locations in the templates (`LTXT??`), and tables packing severity, text
  location and error code into one integer (`MLOC??`, `LOCM`, `NERBAD`).
  All of that is gone.
- **What replaced it:**
  - Each message is now written directly as a sentence, with numbers
    formatted by `str()` from the small new module `diva_text`.
  - One routine, `report(who, text, fatal)`, stores the message,
    prints it if wanted, and records whether it was fatal.
  - The debug dump `DIVADB` and the option 10 diagnostic table (DIVACR)
    are simple formatted `write`s to `message_unit`.
- **Kept as it was:** what MATH77 computed alongside its messages.
  - The error code returned in `KORD(1)` for each DIVAA error is an
    explicit table, `KORD1_ERR`.
  - The values DIVAA stores for later use (e.g. the replacement
    tolerance in `fdat(7)`) are computed exactly as before.
  - OPTCHK's error flag is a logical instead of the `MACT(2)` severity.
  - DZERO's returned mode is a component, `rmode`.
- **Fatal errors** are those that stopped the program in MATH77:
  - a previously reported fatal error;
  - interpolation requested when it isn't allowed;
  - a bad option;
  - bad KORD passed to DIVAG;
  - DZERO called with a bad MODE.

  By default the engine returns instead of stopping;
  `set_message_options(stop_on_fatal=.true.)` restores MATH77's behaviour.
- **Message options** (`diva_class` and `dzero_state`):
  `set_message_options(print, stop_on_fatal, unit)`, `last_message()`,
  `fatal_error()`.
- **The step size errors** (e.g. "h is so small that t + h = t") give
  the error ratio and tolerance of the worst equation only when there is
  an error estimate; before the first one, MATH77 reported "equation 0"
  and a nonexistent tolerance.
- **`test/test_engine.f90`** calls `diva_core` directly. It checks the
  return code and the message of each setup error (options, storage,
  orders, groups, output points), of the errors and warnings during the
  integration, and of a call after a fatal error. It also checks weak
  discontinuities and DIVAOP's option editing (-2, -6, -12, -1111,
  option 2). Compat runs similar cases but does not compare messages.
- **Compat harness:** messages are no longer compared, only the test
  programs' own output (solutions, outputs, return codes, statistics) and
  the exit codes. The harness sets `stop_on_fatal`, so both versions end
  at the same point. The MATH77 demo drivers are no longer compared,
  because their output is mostly debug print; they still check their
  results in `fpm test`.
- **`diva_solver`** never stops the program:
  - engine errors give `DIVA_ERROR`, and warnings give `DIVA_WARNING`,
    with the text in `s%message()`;
  - `s%set_messages(print)` sets whether they are also printed;
  - `test_api` checks an engine error that is not printed.
- **Thread safety:**
  - the audit for COMMON, SAVE and modified DATA is clean for the whole
    library;
  - `test/test_threads.f90` runs 40 integrations (two problems, events,
    some with errors) in parallel with OpenMP and requires bit-identical
    results to serial runs; `pixi run test-threads` runs it, and so does CI;
  - it passed 10 runs out of 10 with 10 threads.

The original plan for this phase:

- `MESS`/`DMESS` hold global state and print directly.
- Replace them with per-solver status and message information, plus an
  optional user-controlled output unit, so error reporting is thread safe
  too.

Remaining compiler warnings are style warnings only: unused parameters,
and comparisons of reals for equality, which are intended.

## Potential improvements

Not planned yet; roughly in order of value for the effort.

### Small

1. **Event direction and kind.** For each event function: report rising
   zeros, falling zeros or both, and stop the integration or only report
   the zero. Today every zero of `g` is reported and the caller filters.
2. **Separate absolute and relative tolerances, per equation:**
   `set_tolerance(rtol=, atol=)` with scalars or arrays, mapped onto
   DIVA's tolerance groups (option 16).
3. **More statistics in `stats()`:** rejected steps, restarts, the
   largest order used.
4. **An optional output callback for `integrate`**, called at the
   output events, for users who prefer it to the `advance` loop.
5. **Integrating to an array of times:** `integrate(touts, ys)`.

### Medium

6. **Dense output over the whole interval (option 9) -- done.**
   `start(..., save_solution=.true.)` turns on option 9; at each
   `KORD(1) = 9` call `advance` saves, in a `diva_solution`, what changes
   between the points (TSPECS(1), TN, XI, KQMAXI, the orders, the base
   values of Y and the difference tables), in arrays whose capacity
   doubles when full; a copy of the engine keeps the rest (`diva_core`
   has `saved_state`, `restore_state` and `solution_layout` for this).
   `s%solution()` returns it, and `sol%y(t)` / `sol%eval(t, y, f, status)`
   restore the piece for `t` and call DIVAIN, as the MATH77 documentation
   describes (section B.3). The search for the piece starts from the one
   used last (a neighbour at once, a farther one by an exponential then
   binary search): about 70 ns per evaluation in order, 150 ns at random
   times, with 10^4 pieces. `integrate` goes on past `DIVA_FINAL` when
   saving, since DIVA saves the last piece after the final output.
   `test/test_solution.f90` checks the state against the exact solution
   at thousands of times, forward and backward, in order and at random,
   for second order equations, a restart at an event, several calls of
   `integrate`, and extrapolation outside the interval.
7. **Equations of order above 2.** `MAXORD = 2` is a constant (MATH77
   sets it in its precision conversion); check that the engine handles
   higher orders before raising it.
8. **A stiffness warning.** DIVACR already estimates
   (step size) * (eigenvalue of the Jacobian) (`s`); warn when it stays
   large, and point to a stiff solver (e.g. FVODE's BDF).
9. **Recoverable errors in the derivative routine:** a way for `derivs`
   to say that f is undefined at the point, so the step is reduced
   instead of failing.
10. **Single and quad precision.** The code uses `wp` throughout, and DIVA
    was written for conversion (`KDIM = 16` in single precision); check
    the precision-dependent constants and make the kind a build option.

### Larger

11. **A C interface (`bind(c)`)**, for use from C, Python and Julia.
12. **Delay differential equations (DIVADE)**, if its source can be found
    (see "Known gaps" above).
13. **Stiff methods.** The MATH77 stiff code was never finished (the
    remains are option 21 and `MAXSTF`); a research project. Pointing
    stiff problems to FVODE is the practical answer.

### Finishing work

14. **Local error estimates (option 20).** The MATH77 code that stores
    them is inactive (MATH77 bug 11), and `local_error()` was removed from
    the API; it needs the code turned on, space in F, and the F77 patch.
15. **Exact discontinuities in Y.** After the starting phase the weak
    discontinuity method adds the jump at the start of the step, leaving
    an error of about `|dy| h |df/dy|` (see bug 9); adding it at the
    discontinuity would make it exact. `restart(y)` handles large jumps
    exactly already.
16. **An `example/` directory** built by fpm: the README examples, events,
    discontinuities and variational equations, which also keeps the
    documented code compiling.

### Benchmarks

17. **Step counts in the benchmarks**, to separate the cost per step from
    the number of steps when comparing DIVA, DDEABM and FVODE.
