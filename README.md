# divalib

[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)
![Build Status](https://github.com/jacobwilliams/divalib/actions/workflows/CI.yml/badge.svg?branch=master)
[![codecov](https://codecov.io/gh/jacobwilliams/divalib/branch/master/graph/badge.svg)](https://codecov.io/gh/jacobwilliams/divalib)

A modern Fortran edition of **DIVA**, the variable order Adams method ODE
solver by Fred T. Krogh (JPL), from the [MATH77](https://github.com/jacobwilliams/math77)
library. DIVA is an efficient, full-featured solver for non-stiff ordinary
differential equations. This library gives it an object oriented interface
while keeping its numerics: the results are bit-for-bit identical to the
original code (with the bugs found in it fixed).

## Features

* Systems of first and second order equations, mixed if wanted, integrated
  directly in that form. For second order equations, such as orbits, this
  needs fewer derivative evaluations than the equivalent first order system.
* Variable order (up to 19) and step size, with absolute or relative error
  control for groups of equations.
* Output at regular intervals or at given points, at every step or every
  n steps, by interpolation at no extra cost.
* Events: the zeros of user functions are located during the integration.
* The solution can be saved, and evaluated anywhere in the interval
  afterwards, as accurately as during the integration.
* Restarts and discontinuities, a fixed step size, variational equations.
* Thread safe: every solver holds all of its own state, and errors are
  returned, never stopping the program.

## Usage

```fortran
program orbit
    use divalib
    implicit none
    type(diva_solver) :: s
    real(wp) :: y(4)
    integer :: istat

    ! x'' = -x/r^3, y'' = -y/r^3, as two second order equations
    call s%initialize(neq=2, order=2, derivs=two_body)
    call s%set_tolerance(1.0e-10_wp)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp])   ! [x, x', y, y']
    call s%integrate(10.0_wp, y, istat)                      ! y at t = 10
    print *, y

contains

    subroutine two_body(me, t, y, f)
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: f(:)     ! the highest derivative of each equation
        real(wp) :: r3
        r3 = sqrt(y(1)**2 + y(3)**2)**3
        f = [-y(1), -y(3)] / r3
    end subroutine two_body

end program orbit
```

The state `y` holds, for each equation in turn, its value and its
derivatives up to one less than its order; the derivative routine returns
the highest derivative of each equation. `integrate` can be called again
with a later `tout` to continue. To extend the solver with problem data,
extend the `diva_solver` type; the derivative routine receives it as `me`.

### Printing the solution during the integration

There is no output callback. Instead, `advance` integrates to the next
output point (or event) and returns, so the solution can be printed, or
anything else done, in the calling loop. This prints the time and the
state every 10 seconds:

```fortran
program every_10_seconds
    use divalib
    implicit none
    type(diva_solver) :: s
    integer :: event

    ! a damped oscillator, x'' = -w^2 x - c x', as one second order equation
    call s%initialize(neq=1, order=2, derivs=oscillator)
    call s%set_tolerance(1.0e-10_wp)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=60.0_wp, output_interval=10.0_wp)  ! [x, x']

    write (*, '(A8, 2A16)') 't (s)', 'x', "x'"
    do
        call s%advance(event)
        select case (event)
        case (DIVA_INITIAL, DIVA_OUTPUT)   ! t = 0, 10, 20, ..., 60
            write (*, '(F8.1, 2ES16.7)') s%t(), s%y()
        case (DIVA_FINISHED)
            exit
        case (DIVA_ERROR)
            error stop s%message()
        end select
    end do

contains

    subroutine oscillator(me, t, y, f)
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)   ! y = [x, x']
        real(wp), intent(out) :: f(:)     ! f = [x'']
        real(wp), parameter :: w = 0.5_wp, c = 0.05_wp
        f(1) = -w**2 * y(1) - c * y(2)
    end subroutine oscillator

end program every_10_seconds
```

```text
   t (s)               x              x'
     0.0   1.0000000E+00   0.0000000E+00
    10.0   1.7878581E-01   3.7455747E-01
    20.0  -5.2920882E-01   1.6198978E-01
    30.0  -3.3731295E-01  -1.5712275E-01
    40.0   1.7509922E-01  -1.6620470E-01
    50.0   2.8031810E-01   2.3419038E-02
    60.0   1.5029795E-02   1.1093658E-01
```

The output points are interpolated, so they do not limit the step size.
Here `tf` is also an output point; otherwise add `DIVA_FINAL`, the event
at `tf`, to the printed cases. Other output options of `start`:

| option | event returned by `advance` |
|---|---|
| `output_interval=dt` | `DIVA_OUTPUT` at `t0 + k*dt` |
| `output_points=[...]` | `DIVA_POINT` at each of the points (`point_index()` says which) |
| `every_step=.true.` | `DIVA_STEP` at the end of every step |
| `every_n_steps=n` | `DIVA_N_STEPS` every n steps |
| `report_step_changes=.true.` | `DIVA_STEP_CHANGE` when the step size changes |

At any of these, `interpolate(t, y)` gives the solution anywhere in the
last step.

### Events

Event functions are given with `set_events`; `advance` stops at their
zeros:

```fortran
call s%set_events(g, n_interpolating=1)        ! zeros of g(1) are events
call s%start(0.0_wp, y0, tf=100.0_wp)
do
    call s%advance(event)
    select case (event)
    case (DIVA_EVENT);    print *, 'zero of g', s%event_index(), ' at t =', s%t()
    case (DIVA_FINISHED); exit
    case (DIVA_ERROR);    error stop s%message()
    end select
end do
```

where `g(me, t, y, g)` computes the event functions.

### The solution anywhere, after the integration

With `save_solution=.true.`, DIVA saves what it needs to interpolate the
solution, at points it chooses, and `solution()` returns it as a
`diva_solution`: the state at any time in the interval, without
integrating again and without knowing the times beforehand.

```fortran
type(diva_solution) :: sol

call s%start(0.0_wp, y0, save_solution=.true.)
call s%integrate(100.0_wp, y, istat)
sol = s%solution()                   ! the solution on [0, 100]

do i = 0, 1000
    t = 0.1_wp * i
    print *, t, sol%y(t)             ! the state at any t in [0, 100]
end do
```

`sol%eval(t, y, f, status)` also gives the highest derivatives, and a
status (`DIVA_WARNING` outside the interval, where the values are
extrapolated). The search for the piece of the solution containing `t`
starts from the one used last, so evaluating at increasing (or nearby)
times is fast; at random times it is a short binary search. The saved
solution is a copy, independent of the solver.

### Settings

All optional, before `start`:

| procedure | sets |
|---|---|
| `set_tolerance` | one absolute error tolerance for all the equations |
| `add_tolerance_group` | absolute, relative or no error control for groups of equations |
| `set_step` | the initial step size, its limits and change factors, or a fixed step size |
| `set_events` | event functions whose zeros are located |
| `set_equation_groups` | groups of equations, e.g. for variational equations |
| `set_order_groups` | control of the integration orders |
| `set_messages` | whether DIVA's messages are also printed |

`start` takes the output options: an output interval, extra output points,
output every step or every n steps or when the step size changes, and how
the final point is reached (interpolated, integrated to exactly, or
extrapolated); and `save_solution` (see above).

### During the integration

| procedure | does |
|---|---|
| `t()`, `y()`, `h()` | the current point, solution and step size |
| `interpolate(t, y, f)` | the solution (and highest derivatives) anywhere in the last step |
| `stats()` | steps, derivative evaluations, step size, orders, error ratio |
| `restart(y)` | restart after an output or event, optionally with a new solution |
| `discontinuity(dy)` | signal a small discontinuity in the derivatives or in the solution |
| `change_step(h)` | change a fixed step size |
| `status()`, `message()` | the last error or warning |

Errors are returned as `DIVA_ERROR` (with the text in `message()`) and
never stop the program. `integrate` returns `DIVA_WARNING` if DIVA gave a
warning on the way, such as a tolerance too small for the precision.

Any number of solvers can be used at the same time: interleaved, nested
(an integration inside another's derivative routine), or in parallel
threads.

The original MATH77 calling sequence, with the `IOPT`, `KORD` and `TSPECS`
arrays, is still available through `diva_class` in module `diva_core`, and
the zero finder DZERO through `dzero_module`.

## Building

With [fpm](https://github.com/fortran-lang/fpm), add divalib to your
`fpm.toml`:

```toml
[dependencies]
divalib = { git = "https://github.com/jacobwilliams/divalib" }
```

To build and test this repository, [pixi](https://pixi.sh) installs the
toolchain (gfortran, fpm, FORD):

```sh
pixi run fpm test        # the tests and benchmarks
pixi run compat          # compare the results with the original MATH77 code
pixi run test-threads    # many solvers in parallel threads (OpenMP)
```

## Performance

`test/test_benchmarks.f90` compares DIVA with
[DDEABM](https://github.com/jacobwilliams/ddeabm) and the Adams methods of
[FVODE](https://github.com/jacobwilliams/fvode) and of DLSODE from
[ODEPACK](https://github.com/jacobwilliams/odepack) on standard non-stiff
test problems. The derivative evaluations needed for an error of 1e-8:

| problem | DIVA | DIVA, 2nd order form | DDEABM | FVODE | DLSODE |
|---|---|---|---|---|---|
| Kepler orbit, e = 0.7 | 2143 | 1960 | 2264 | 4571 | 2982 |
| Arenstorf orbit | 2100 | 2037 | 2464 | not reached | not reached |
| harmonic oscillator, t = 0 to 100 | 1420 | 610 | 1453 | 5196 | 2417 |
| y' = y cos t | 430 | -- | 477 | 815 | 544 |

("Not reached": the error at the final time stays above 1e-8 down to the
smallest tolerance tried, 1e-13. The plots in `benchmarks/` show the whole
curves.)

## Documentation

The API documentation is [here](http://jacobwilliams.github.io/divalib/),
generated from the source code with
[FORD](https://github.com/Fortran-FOSS-Programmers/ford). The DIVA
documentation from MATH77 is in [`refs/`](https://github.com/jacobwilliams/divalib/tree/master/refs). How the code was
modernized, and the bugs found and fixed in the original, are described in
[MODERNIZATION.md](https://github.com/jacobwilliams/divalib/blob/master/MODERNIZATION.md).

## License

The original MATH77 license, a BSD-style license; see [License.md](https://github.com/jacobwilliams/divalib/blob/master/License.md).

## See also

* [MATH77](https://github.com/jacobwilliams/math77), a library of Fortran 77 subroutines implementing various numerical algorithms. It was developed over decades at JPL.
* [DDEABM](https://github.com/jacobwilliams/ddeabm), another Adams method solver.
* [FVODE](https://github.com/jacobwilliams/fvode), a native Modern Fortran translation of the CVODE ODE integrator from [SUNDIALS](https://github.com/LLNL/sundials).
* [DVODE](https://github.com/jacobwilliams/dvode), a Modern Fortran translation of the DVODE ODE integrator from LLNL.
* [ODEPACK](https://github.com/jacobwilliams/odepack), Hindmarsh's LSODE family of solvers in modern Fortran.
