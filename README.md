# divalib

[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)
![Build Status](https://github.com/jacobwilliams/divalib/actions/workflows/CI.yml/badge.svg?branch=master)
[![codecov](https://codecov.io/gh/jacobwilliams/divalib/branch/master/graph/badge.svg)](https://codecov.io/gh/jacobwilliams/divalib)

DIVA integrator, extracted from MATH77. The intent is to bring it up to modern Fortran standards. A work in progress.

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

Equations can be of first or second order, mixed, and are integrated in
that form. To handle output points and events one at a time, use
`s%advance(event)` instead of `s%integrate`:

```fortran
call s%start(0.0_wp, y0, tf=10.0_wp, output_interval=1.0_wp)
do
    call s%advance(event)
    select case (event)
    case (DIVA_INITIAL, DIVA_OUTPUT, DIVA_FINAL); print *, s%t(), s%y()
    case (DIVA_EVENT);    print *, 'zero of g', s%event_index(), ' at', s%t()
    case (DIVA_FINISHED); exit
    case (DIVA_ERROR);    error stop s%message()
    end select
end do
```

Other settings are made with type-bound procedures, all optional:

| procedure | sets |
|---|---|
| `add_tolerance_group` | absolute, relative or no error control for groups of equations |
| `set_step` | initial step size, step size limits and change factors, or a fixed step size |
| `set_events` | event functions whose zeros are located (G-stops) |
| `set_equation_groups` | equation groups, e.g. for variational equations |
| `set_order_groups` | control of the integration orders |

`start` also takes output options: extra output points, output every step
or every n steps, output on step size changes, and how the final point is
reached. After an output or event the integration can be restarted (optionally with a new y), or
told about a discontinuity. With a fixed step size, `change_step` changes
it during the integration.

Queries: `t()`, `y()`, `h()`, `interpolate(t, y, f)` (the solution and
highest derivatives anywhere in the last step), `stats()` (steps,
derivative evaluations, step size, orders, error ratio).
See `src/divalib.f90`.

Each `diva_solver` holds all of its own state, so any number of solvers
can be used at the same time: interleaved, nested (an integration inside
another's derivative or output routine), or in parallel threads. Errors
are returned (`s%status()`, `s%message()`) and never stop the program;
`integrate` returns `DIVA_WARNING` if DIVA gave a warning on the way;
whether DIVA's messages are also printed is set with `s%set_messages`.

The original MATH77 calling sequence (`IOPT`, `KORD`, `TSPECS` arrays) is
still available through `diva_class` in module `diva_core`.

## Documentation

The latest API documentation can be found [here](http://jacobwilliams.github.io/divalib/). This was generated from the source code using [FORD](https://github.com/Fortran-FOSS-Programmers/ford).

## See also

 * [MATH77](https://github.com/jacobwilliams/math77)

