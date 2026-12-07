!*************************************************************************
!>
!  Efficiency comparison of DIVA with DDEABM, FVODE (Adams, fixed point
!  iteration) and DLSODE from ODEPACK (Adams, functional iteration, MF = 10)
!  on standard non-stiff test problems with known solutions:
!  the number of derivative evaluations needed against the error at the
!  final time, over a range of tolerances.
!
!  A plot for each problem is written to `benchmarks/<problem>.svg`.
!  Problems that are naturally second order are also integrated by DIVA
!  in that form (`DIVA (2nd order)`), which the other solvers can't do.
!
!  The tolerance is `tol` for all solvers: an absolute tolerance for DIVA,
!  and `rtol = atol = tol` for DDEABM, FVODE and DLSODE.  (The solutions are of
!  order 1, so these are comparable.)
!
!  Checks: every integration succeeds, every solver converges (the error
!  falls by a large factor as the tolerance is reduced), and DIVA's
!  efficiency is close to that of the best of the other solvers.

    module benchmark_problems

    use iso_fortran_env, only: wp => real64

    implicit none

    private

    integer, parameter, public :: PROB_KEPLER = 1      !! Kepler orbit, e = 0.7
    integer, parameter, public :: PROB_ARENSTORF = 2   !! Arenstorf orbit (restricted 3-body)
    integer, parameter, public :: PROB_OSCILLATOR = 3  !! harmonic oscillator over 100 time units
    integer, parameter, public :: PROB_EXPSIN = 4      !! y' = y cos(t), y = exp(sin t)
    integer, parameter, public :: NUM_PROBLEMS = 4

    real(wp), parameter :: pi = acos(-1.0_wp)
    real(wp), parameter :: ecc = 0.7_wp                         !! Kepler eccentricity
    real(wp), parameter :: mu_a = 0.012277471_wp                !! Arenstorf mass ratio
    real(wp), parameter :: t_arenstorf = 17.0652165601579625588917206249_wp !! its period

    integer, public :: iprob = PROB_KEPLER  !! the current problem
    integer, public :: nfe = 0              !! derivative evaluations (all solvers)

    public :: problem_name, problem_title, problem_neq, problem_order, problem_tf
    public :: problem_y0, rhs, rhs2, exact

    contains

    function problem_name(ip) result(name)
        integer, intent(in) :: ip
        character(len=:), allocatable :: name
        select case (ip)
        case (PROB_KEPLER);     name = 'kepler'
        case (PROB_ARENSTORF);  name = 'arenstorf'
        case (PROB_OSCILLATOR); name = 'oscillator'
        case (PROB_EXPSIN);     name = 'expsin'
        end select
    end function problem_name

    function problem_title(ip) result(name)
        integer, intent(in) :: ip
        character(len=:), allocatable :: name
        select case (ip)
        case (PROB_KEPLER);     name = 'Kepler orbit, e = 0.7, 5.3 orbits'
        case (PROB_ARENSTORF);  name = 'Arenstorf orbit, one period'
        case (PROB_OSCILLATOR); name = 'Harmonic oscillator, t = 0 to 100'
        case (PROB_EXPSIN);     name = "y' = y cos t, t = 0 to 20"
        end select
    end function problem_title

    pure integer function problem_neq(ip)
        !! number of first order equations
        integer, intent(in) :: ip
        select case (ip)
        case (PROB_KEPLER, PROB_ARENSTORF); problem_neq = 4
        case (PROB_OSCILLATOR);             problem_neq = 2
        case default;                       problem_neq = 1
        end select
    end function problem_neq

    pure integer function problem_order(ip)
        !! 2 if the problem can be written as second order equations
        !! (state = [positions, velocities])
        integer, intent(in) :: ip
        problem_order = merge(1, 2, ip == PROB_EXPSIN)
    end function problem_order

    pure real(wp) function problem_tf(ip)
        integer, intent(in) :: ip
        select case (ip)
        case (PROB_KEPLER);     problem_tf = 5.3_wp * 2.0_wp * pi
        case (PROB_ARENSTORF);  problem_tf = t_arenstorf
        case (PROB_OSCILLATOR); problem_tf = 100.0_wp
        case (PROB_EXPSIN);     problem_tf = 20.0_wp
        end select
    end function problem_tf

    function problem_y0(ip) result(y0)
        integer, intent(in) :: ip
        real(wp), allocatable :: y0(:)
        allocate (y0(problem_neq(ip)))
        call exact(ip, 0.0_wp, y0)
    end function problem_y0

    subroutine rhs(t, y, ydot)
        !! first order form; counts the evaluations
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: ydot(:)
        integer :: n
        n = size(y) / 2
        if (problem_order(iprob) == 2) then
            ydot(1:n) = y(n+1:)
            call rhs2(t, y(1:n), y(n+1:), ydot(n+1:))
        else
            nfe = nfe + 1
            ydot(1) = y(1) * cos(t)
        end if
    end subroutine rhs

    subroutine rhs2(t, x, v, a)
        !! second order form: accelerations from positions and velocities;
        !! counts the evaluations
        real(wp), intent(in) :: t, x(:), v(:)
        real(wp), intent(out) :: a(:)
        real(wp) :: d1, d2, mu_b
        nfe = nfe + 1
        select case (iprob)
        case (PROB_KEPLER)
            a = -x / norm2(x)**3
        case (PROB_ARENSTORF)
            mu_b = 1.0_wp - mu_a
            d1 = ((x(1) + mu_a)**2 + x(2)**2)**1.5_wp
            d2 = ((x(1) - mu_b)**2 + x(2)**2)**1.5_wp
            a(1) = x(1) + 2.0_wp*v(2) - mu_b*(x(1) + mu_a)/d1 - mu_a*(x(1) - mu_b)/d2
            a(2) = x(2) - 2.0_wp*v(1) - mu_b*x(2)/d1 - mu_a*x(2)/d2
        case (PROB_OSCILLATOR)
            a = -x
        end select
    end subroutine rhs2

    subroutine exact(ip, t, y)
        !! exact solution (first order layout).  The Arenstorf orbit is
        !! periodic, so its exact solution is known at t = 0 and t = T.
        integer, intent(in) :: ip
        real(wp), intent(in) :: t
        real(wp), intent(out) :: y(:)
        real(wp) :: e
        select case (ip)
        case (PROB_KEPLER)
            e = kepler_e(t)
            y(1) = cos(e) - ecc
            y(2) = sqrt(1.0_wp - ecc**2) * sin(e)
            y(3) = -sin(e) / (1.0_wp - ecc*cos(e))
            y(4) = sqrt(1.0_wp - ecc**2) * cos(e) / (1.0_wp - ecc*cos(e))
        case (PROB_ARENSTORF)
            y = [0.994_wp, 0.0_wp, 0.0_wp, -2.00158510637908252240537862224_wp]
        case (PROB_OSCILLATOR)
            y = [cos(t), -sin(t)]
        case (PROB_EXPSIN)
            y(1) = exp(sin(t))
        end select
    end subroutine exact

    pure real(wp) function kepler_e(m)
        !! solve Kepler's equation E - e sin E = M
        real(wp), intent(in) :: m
        real(wp) :: de
        integer :: iter
        kepler_e = m + ecc*sin(m)
        do iter = 1, 100
            de = (kepler_e - ecc*sin(kepler_e) - m) / (1.0_wp - ecc*cos(kepler_e))
            kepler_e = kepler_e - de
            if (abs(de) <= 4.0_wp*epsilon(1.0_wp)*max(1.0_wp, abs(kepler_e))) exit
        end do
    end function kepler_e

    end module benchmark_problems
!*************************************************************************

!*************************************************************************
!>
!  Run one problem with one of the solvers, to the final time.

    module benchmark_runners

    use iso_fortran_env, only: wp => real64
    use benchmark_problems
    use divalib, only: diva_solver, DIVA_WARNING
    use ddeabm_module, only: ddeabm_class
    use fvode, only: CV_ADAMS, CV_NORMAL, li
    use fvode_core, only: cvode_solver
    use fvode_nonlinsol_fixedpoint, only: sun_nonlinsol_fixedpoint
    use odepack, only: lsode_solver, ode_solver, ODE_ADAMS, ODE_FUNCTIONAL_ITERATION, ODE_SUCCESS

    implicit none

    private

    integer, parameter, public :: SOLVER_DIVA = 1   !! DIVA, first order form
    integer, parameter, public :: SOLVER_DIVA2 = 2  !! DIVA, second order form
    integer, parameter, public :: SOLVER_DDEABM = 3
    integer, parameter, public :: SOLVER_FVODE = 4
    integer, parameter, public :: SOLVER_DLSODE = 5
    integer, parameter, public :: NUM_SOLVERS = 5

    public :: solver_name, run_solver

    contains

    function solver_name(is) result(name)
        integer, intent(in) :: is
        character(len=:), allocatable :: name
        select case (is)
        case (SOLVER_DIVA);   name = 'DIVA'
        case (SOLVER_DIVA2);  name = 'DIVA (2nd order)'
        case (SOLVER_DDEABM); name = 'DDEABM'
        case (SOLVER_FVODE);  name = 'FVODE (Adams)'
        case (SOLVER_DLSODE); name = 'DLSODE (Adams)'
        end select
    end function solver_name

    subroutine run_solver(is, ip, tol, y, nevals, ok)
        !! solve problem `ip` with solver `is`; `y` is the solution at the
        !! final time (first order layout)
        integer, intent(in) :: is, ip
        real(wp), intent(in) :: tol
        real(wp), intent(out) :: y(:)
        integer, intent(out) :: nevals
        logical, intent(out) :: ok
        iprob = ip
        nfe = 0
        select case (is)
        case (SOLVER_DIVA);   call run_diva(ip, tol, 1, y, ok)
        case (SOLVER_DIVA2);  call run_diva(ip, tol, 2, y, ok)
        case (SOLVER_DDEABM); call run_ddeabm(ip, tol, y, ok)
        case (SOLVER_FVODE);  call run_fvode(ip, tol, y, ok)
        case (SOLVER_DLSODE); call run_dlsode(ip, tol, y, ok)
        end select
        nevals = nfe
    end subroutine run_solver

    subroutine run_diva(ip, tol, order, y, ok)
        !! DIVA, through the object oriented interface (divalib)
        integer, intent(in) :: ip, order
        real(wp), intent(in) :: tol
        real(wp), intent(out) :: y(:)
        logical, intent(out) :: ok
        type(diva_solver) :: s
        real(wp), allocatable :: yd(:)
        integer :: n, istat
        n = problem_neq(ip) / 2
        y = problem_y0(ip)
        if (order == 2) then
            ! DIVA's layout for second order equations: [x1, x1', x2, x2', ...]
            allocate (yd(2*n))
            yd(1:2*n:2) = y(1:n)
            yd(2:2*n:2) = y(n+1:)
            call s%initialize(neq=n, order=2, derivs=diva_derivs2)
        else
            yd = y
            call s%initialize(neq=size(y), derivs=diva_derivs1)
        end if
        call s%set_tolerance(tol)
        call s%set_step(h0=1.0e-3_wp)
        call s%set_messages(print=.false.)  ! (e.g. "tolerance too small" at 1e-13)
        call s%start(0.0_wp, yd, tf=problem_tf(ip))
        call s%integrate(problem_tf(ip), yd, istat)
        ok = istat == 0 .or. istat == DIVA_WARNING   ! (e.g. tolerance too small at 1e-13)
        if (order == 2) then
            y(1:n) = yd(1:2*n:2)
            y(n+1:) = yd(2:2*n:2)
        else
            y = yd
        end if
    end subroutine run_diva

    subroutine diva_derivs1(me, t, y, f)
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: f(:)
        call rhs(t, y, f)
    end subroutine diva_derivs1

    subroutine diva_derivs2(me, t, y, f)
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: f(:)
        call rhs2(t, y(1::2), y(2::2), f)
    end subroutine diva_derivs2

    subroutine run_ddeabm(ip, tol, y, ok)
        integer, intent(in) :: ip
        real(wp), intent(in) :: tol
        real(wp), intent(out) :: y(:)
        logical, intent(out) :: ok
        type(ddeabm_class) :: s
        real(wp) :: t
        integer :: idid
        y = problem_y0(ip)
        call s%initialize(problem_neq(ip), maxnum=100000000, df=dd_rhs, rtol=[tol], atol=[tol])
        t = 0.0_wp
        call s%integrate(t, y, problem_tf(ip), idid=idid)
        ok = idid > 0
        call s%destroy()
    end subroutine run_ddeabm

    subroutine dd_rhs(me, t, x, xdot)
        class(ddeabm_class), intent(inout) :: me
        real(wp), intent(in) :: t
        real(wp), intent(in) :: x(:)
        real(wp), intent(out) :: xdot(:)
        call rhs(t, x, xdot)
    end subroutine dd_rhs

    subroutine run_fvode(ip, tol, y, ok)
        integer, intent(in) :: ip
        real(wp), intent(in) :: tol
        real(wp), intent(out) :: y(:)
        logical, intent(out) :: ok
        type(cvode_solver) :: cv
        real(wp) :: t
        integer :: flag
        y = problem_y0(ip)
        call cv%create(CV_ADAMS, flag)
        call cv%init(fv_rhs, 0.0_wp, y, flag)
        call cv%ss_tolerances(tol, tol, flag)
        call cv%set_max_num_steps(100000000_li, flag)
        call cv%set_nonlinear_solver(sun_nonlinsol_fixedpoint(problem_neq(ip), 0), flag)
        call cv%solve(problem_tf(ip), y, t, CV_NORMAL, flag)
        ok = flag >= 0
        call cv%destroy()
    end subroutine run_fvode

    function fv_rhs(me, t, y, ydot) result(retval)
        class(cvode_solver), intent(inout) :: me
        real(wp), intent(in) :: t
        real(wp), intent(in) :: y(:)
        real(wp), intent(out) :: ydot(:)
        integer :: retval
        call rhs(t, y, ydot)
        retval = 0
    end function fv_rhs

    subroutine run_dlsode(ip, tol, y, ok)
        !! DLSODE from ODEPACK: Adams with functional iteration (MF = 10)
        integer, intent(in) :: ip
        real(wp), intent(in) :: tol
        real(wp), intent(out) :: y(:)
        logical, intent(out) :: ok
        type(lsode_solver) :: s
        integer :: status
        y = problem_y0(ip)
        call s%initialize(problem_neq(ip), ls_rhs, method=ODE_ADAMS, jacobian=ODE_FUNCTIONAL_ITERATION)
        call s%set_tolerances(tol, tol)
        call s%set_limits(max_steps=100000000)
        call s%start(0.0_wp, y)
        call s%integrate(problem_tf(ip), y, status)
        ok = status == ODE_SUCCESS
    end subroutine run_dlsode

    subroutine ls_rhs(me, t, y, ydot)
        class(ode_solver), intent(inout) :: me
        real(wp), intent(in) :: t
        real(wp), intent(in) :: y(:)
        real(wp), intent(out) :: ydot(:)
        call rhs(t, y, ydot)
    end subroutine ls_rhs

    end module benchmark_runners
!*************************************************************************

!*************************************************************************
    program test_benchmarks

    use iso_fortran_env, only: wp => real64, error_unit
    use benchmark_problems
    use benchmark_runners
    use fplotlib, only: figure, clf, loglog, title, xlabel, ylabel, grid, legend, savefig

    implicit none

    integer, parameter :: ntol = 11
    real(wp) :: tols(ntol)
    real(wp) :: err(ntol, NUM_SOLVERS)
    integer :: nev(ntol, NUM_SOLVERS)
    logical :: used(NUM_SOLVERS)
    real(wp), allocatable :: y(:), ye(:)
    integer :: ip, is, it, n_failed
    logical :: ok
    character(len=*), parameter :: outdir = 'benchmarks'
    character(len=*), parameter :: fmts(NUM_SOLVERS) = ['bo-', 'cs-', 'r^-', 'gv-', 'mD-']

    tols = [(10.0_wp**(-it), it = 3, 3 + ntol - 1)]
    n_failed = 0
    call execute_command_line('mkdir -p ' // outdir)

    do ip = 1, NUM_PROBLEMS
        allocate (y(problem_neq(ip)), ye(problem_neq(ip)))
        call exact(ip, problem_tf(ip), ye)
        err = -1.0_wp; nev = 0
        used = .true.
        used(SOLVER_DIVA2) = problem_order(ip) == 2
        write (*, '(/A)') problem_title(ip)
        write (*, '(A10,5A24)') 'tol', (solver_name(is), is = 1, NUM_SOLVERS)
        do it = 1, ntol
            do is = 1, NUM_SOLVERS
                if (.not. used(is)) cycle
                call run_solver(is, ip, tols(it), y, nev(it, is), ok)
                if (.not. ok) then
                    write (error_unit, '(A,A,A,ES9.1)') 'FAILED: ', solver_name(is), ' tol=', tols(it)
                    n_failed = n_failed + 1
                end if
                err(it, is) = max(maxval(abs(y - ye)), tiny(1.0_wp))
            end do
            write (*, '(ES10.1)', advance='no') tols(it)
            do is = 1, NUM_SOLVERS
                if (used(is)) then
                    write (*, '(I12,ES12.3)', advance='no') nev(it, is), err(it, is)
                else
                    write (*, '(A24)', advance='no') ''
                end if
            end do
            write (*, *)
        end do
        call check_convergence(ip)
        call check_efficiency(ip)
        call make_plot(ip)
        deallocate (y, ye)
    end do

    if (n_failed > 0) then
        write (error_unit, '(I0,A)') n_failed, ' check(s) FAILED'
        error stop 1
    end if
    write (*, '(/A)') 'All benchmark checks PASSED (plots in ' // outdir // '/)'

contains

    subroutine check_convergence(ip)
        !! the error must fall by at least 1e4 from the loosest to the
        !! tightest tolerance, for every solver
        integer, intent(in) :: ip
        integer :: is
        do is = 1, NUM_SOLVERS
            if (.not. used(is)) cycle
            if (.not. (err(ntol, is) < 1.0e-4_wp * err(1, is))) then
                write (error_unit, '(A,A,A,A)') 'FAILED: ', solver_name(is), &
                    ' does not converge on ', problem_name(ip)
                n_failed = n_failed + 1
            end if
        end do
    end subroutine check_convergence

    subroutine check_efficiency(ip)
        !! the evaluations DIVA needs for an error of 1e-8 (interpolated in
        !! log-log) must be within a factor of 3 of the best other solver
        integer, intent(in) :: ip
        real(wp) :: w(NUM_SOLVERS), best
        integer :: is
        do is = 1, NUM_SOLVERS
            w(is) = work_for(is, 1.0e-8_wp)
        end do
        best = minval(w(SOLVER_DDEABM:))
        write (*, '(A,5F12.0)') ' evaluations for error 1e-8:', merge(w, -1.0_wp, w < huge(1.0_wp))
        if (.not. (w(SOLVER_DIVA) <= 3.0_wp * best)) then
            write (error_unit, '(A,A)') 'FAILED: DIVA is much less efficient on ', problem_name(ip)
            n_failed = n_failed + 1
        end if
    end subroutine check_efficiency

    real(wp) function work_for(is, target) result(w)
        !! log-log interpolation of the number of evaluations at an error
        integer, intent(in) :: is
        real(wp), intent(in) :: target
        integer :: it
        real(wp) :: a
        w = huge(1.0_wp)
        if (.not. used(is)) return
        do it = 1, ntol - 1
            if ((err(it, is) - target) * (err(it+1, is) - target) <= 0.0_wp .and. &
                err(it, is) /= err(it+1, is)) then
                a = log(target / err(it, is)) / log(err(it+1, is) / err(it, is))
                w = exp(log(real(nev(it, is), wp)) + a * log(real(nev(it+1, is), wp) / real(nev(it, is), wp)))
                return
            end if
        end do
    end function work_for

    subroutine make_plot(ip)
        integer, intent(in) :: ip
        integer :: is
        call clf()
        call figure(figsize=[7.0_wp, 5.0_wp])
        do is = 1, NUM_SOLVERS
            if (.not. used(is)) cycle
            call loglog(real(nev(:, is), wp), err(:, is), fmts(is), label=solver_name(is))
        end do
        call title(problem_title(ip))
        call xlabel('derivative evaluations')
        call ylabel('max error at the final time')
        call grid(.true.)
        call legend()
        call savefig(outdir // '/' // problem_name(ip) // '.svg')
        call savefig(outdir // '/' // problem_name(ip) // '.png')
    end subroutine make_plot

    end program test_benchmarks
!*************************************************************************
