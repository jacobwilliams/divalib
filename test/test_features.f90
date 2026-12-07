!*************************************************************************
!>
!  Tests of the `divalib` features not covered by [[test_api]]: the
!  output options, discontinuities, the step size limits, the other kinds
!  of error control, the order groups, the state dump, and the argument
!  checks.

    module test_features_data
    !! the problems and checks of [[test_features]]
    use divalib
    use iso_fortran_env, only: error_unit

    implicit none

    integer :: n_failed = 0      !! number of failed checks
    real(wp) :: slope = 1.0_wp   !! the right side of `ramp`
    integer :: max_group = 0     !! the largest group seen by `pair`

    contains

    subroutine check(ok, msg)
        !! report a check
        logical, intent(in) :: ok           !! the check passed
        character(len=*), intent(in) :: msg !! what was checked
        if (ok) then
            write (*, '(A,A)') '  ok:     ', msg
        else
            write (*, '(A,A)') '  FAILED: ', msg
            n_failed = n_failed + 1
        end if
    end subroutine check

    subroutine oscillator(me, t, y, f)
        !! y1' = y2, y2' = -y1: y = [cos t, -sin t]
        class(diva_solver), intent(inout) :: me !! the solver
        real(wp), intent(in) :: t               !! the independent variable
        real(wp), intent(in) :: y(:)            !! the state
        real(wp), intent(out) :: f(:)           !! the derivatives
        f(1) = y(2)
        f(2) = -y(1)
    end subroutine oscillator

    subroutine ramp(me, t, y, f)
        !! y' = slope (changed by the tests at a discontinuity)
        class(diva_solver), intent(inout) :: me !! the solver
        real(wp), intent(in) :: t               !! the independent variable
        real(wp), intent(in) :: y(:)            !! the state
        real(wp), intent(out) :: f(:)           !! the derivatives
        f(1) = slope
    end subroutine ramp

    subroutine pair(me, t, y, f)
        !! x'' = -x, u'' = -u in two equation groups; records the groups used
        class(diva_solver), intent(inout) :: me !! the solver
        real(wp), intent(in) :: t               !! the independent variable
        real(wp), intent(in) :: y(:)            !! the state [x, x', u, u']
        real(wp), intent(out) :: f(:)           !! the derivatives
        max_group = max(max_group, me%group())
        f(1) = -y(1)
        f(2) = -y(3)
    end subroutine pair

    subroutine growth(me, t, y, f)
        !! y1' = y1, y2' = -y2: y = [e^t, e^-t]
        class(diva_solver), intent(inout) :: me !! the solver
        real(wp), intent(in) :: t               !! the independent variable
        real(wp), intent(in) :: y(:)            !! the state
        real(wp), intent(out) :: f(:)           !! the derivatives
        f(1) = y(1)
        f(2) = -y(2)
    end subroutine growth

    subroutine chirp(me, t, y, f)
        !! y' = cos(t**2): the step size must keep shrinking as t grows
        class(diva_solver), intent(inout) :: me !! the solver
        real(wp), intent(in) :: t               !! the independent variable
        real(wp), intent(in) :: y(:)            !! the state
        real(wp), intent(out) :: f(:)           !! the derivatives
        f(1) = cos(t**2)
    end subroutine chirp

    subroutine switch_on(me, t, y, f)
        !! y' = 0 until t = 2, then y' = -100 (y - 1): an abrupt change that
        !! DIVA is not told about
        class(diva_solver), intent(inout) :: me !! the solver
        real(wp), intent(in) :: t               !! the independent variable
        real(wp), intent(in) :: y(:)            !! the state
        real(wp), intent(out) :: f(:)           !! the derivatives
        f(1) = 0.0_wp
        if (t >= 2.0_wp) f(1) = -100.0_wp * (y(1) - 1.0_wp)
    end subroutine switch_on

    subroutine g_half(me, t, y, g)
        !! zero at y1 = 0.5 (t = pi/3 for the oscillator)
        class(diva_solver), intent(inout) :: me !! the solver
        real(wp), intent(in) :: t               !! the independent variable
        real(wp), intent(in) :: y(:)            !! the state
        real(wp), intent(out) :: g(:)           !! the event functions
        g(1) = y(1) - 0.5_wp
    end subroutine g_half

    subroutine g_cross(me, t, y, g)
        !! zero at y1 = 0 (t = pi/2)
        class(diva_solver), intent(inout) :: me !! the solver
        real(wp), intent(in) :: t               !! the independent variable
        real(wp), intent(in) :: y(:)            !! the state
        real(wp), intent(out) :: g(:)           !! the event functions
        g(1) = y(1)
    end subroutine g_cross

    logical function exact(y, t, tol)
        !! the oscillator solution is right at `t`
        real(wp), intent(in) :: y(:)  !! the computed state
        real(wp), intent(in) :: t     !! where
        real(wp), intent(in) :: tol   !! the allowed error
        exact = maxval(abs(y - [cos(t), -sin(t)])) < tol
    end function exact

    subroutine test_output_options()
        !! output every step, every n steps, on step size changes, and the
        !! ways of reaching the final point
        type(diva_solver) :: s
        integer :: event, nstep, nn, nchange, ninit, nfinal
        real(wp) :: hmax_seen
        logical :: ok
        write (*, '(A)') 'output options:'
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-10_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=5.0_wp, every_step=.true., &
                     report_step_changes=.true.)
        nstep = 0; nchange = 0; ninit = 0; nfinal = 0
        ok = .true.
        do
            call s%advance(event)
            select case (event)
            case (DIVA_STEP); nstep = nstep + 1
                ok = ok .and. exact(s%y(), s%t(), 1.0e-8_wp)
            case (DIVA_STEP_CHANGE); nchange = nchange + 1
            case (DIVA_INITIAL); ninit = ninit + 1
            case (DIVA_FINAL); nfinal = nfinal + 1
            case (DIVA_FINISHED, DIVA_ERROR); exit
            end select
        end do
        call check(event == DIVA_FINISHED, 'every_step: finished')
        call check(abs(nstep - s%step_count()) <= 1, 'an output at every step')
        call check(ok, 'the solution is right at each step')
        call check(nchange > 0, 'step size changes reported')
        call check(ninit == 1 .and. nfinal == 1, 'initial and final output')

        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-10_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=5.0_wp, every_n_steps=5, skip_initial=.true.)
        nn = 0; ninit = 0
        do
            call s%advance(event)
            if (event == DIVA_N_STEPS) nn = nn + 1
            if (event == DIVA_INITIAL) ninit = ninit + 1
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        call check(abs(nn - s%step_count()/5) <= 1, 'every_n_steps = 5: an output every 5 steps')
        call check(ninit == 0, 'skip_initial: no initial output')

        ! tf reached by integrating exactly to it, or by extrapolation
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-10_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=2.0_wp, final=DIVA_INTEGRATE)
        do
            call s%advance(event)
            if (event == DIVA_FINAL .or. event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        call check(event == DIVA_FINAL .and. s%t() == 2.0_wp .and. exact(s%y(), 2.0_wp, 1.0e-8_wp), &
                   'final = DIVA_INTEGRATE: integrated exactly to tf')
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-10_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=2.0_wp, final=DIVA_EXTRAPOLATE)
        do
            call s%advance(event)
            if (event == DIVA_FINAL .or. event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        call check(event == DIVA_FINAL .and. abs(s%t() - 2.0_wp) < 1.0e-14_wp .and. &
                   exact(s%y(), 2.0_wp, 1.0e-7_wp), 'final = DIVA_EXTRAPOLATE: extrapolated to tf')

        ! step size limits
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-6_wp)
        call s%set_step(h0=0.01_wp, hmax=0.05_wp, hinc=1.5_wp, hdec=0.5_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=5.0_wp, every_step=.true.)
        hmax_seen = 0.0_wp
        do
            call s%advance(event)
            if (event == DIVA_STEP) hmax_seen = max(hmax_seen, abs(s%h()))
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        call check(event == DIVA_FINISHED .and. hmax_seen <= 0.05_wp * (1 + 1.0e-12_wp), 'hmax: steps <= 0.05')
        call check(s%step_count() >= 100, 'hmax: at least 5/0.05 steps')
        call check(exact(s%y(), 5.0_wp, 1.0e-5_wp), 'hmax: the solution is right')
    end subroutine test_output_options

    subroutine test_discontinuity()
        !! a discontinuity in the derivative, and in the solution
        type(diva_solver) :: s
        integer :: event, istat
        real(wp) :: y(1), y2(2)
        write (*, '(A)') 'discontinuities:'
        ! y' = 1 to t = 1, then 2: y(3) = 1 + 2*2 = 5
        slope = 1.0_wp
        call s%initialize(neq=1, derivs=ramp)
        call s%set_tolerance(1.0e-10_wp)
        call s%start(0.0_wp, [0.0_wp], tf=3.0_wp, output_points=[1.0_wp])
        do
            call s%advance(event)
            if (event == DIVA_POINT) then
                y = s%y()
                call check(s%point_index() == 1 .and. abs(y(1) - 1.0_wp) < 1.0e-12_wp, &
                           'at the output point t = 1, y = 1')
                slope = 2.0_wp
                call s%discontinuity()
                call check(s%status() == 0, 'discontinuity() accepted')
            end if
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        y = s%y()
        call check(event == DIVA_FINISHED .and. abs(y(1) - 5.0_wp) < 1.0e-9_wp, &
                   'derivative jump at t = 1: y(3) = 5')

        ! the same with a jump of +10 in y at t = 1: y(3) = 15
        slope = 1.0_wp
        call s%initialize(neq=1, derivs=ramp)
        call s%set_tolerance(1.0e-10_wp)
        call s%start(0.0_wp, [0.0_wp], tf=3.0_wp, output_points=[1.0_wp])
        do
            call s%advance(event)
            if (event == DIVA_POINT) then
                slope = 2.0_wp
                call s%discontinuity(dy=[10.0_wp])
            end if
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        y = s%y()
        call check(event == DIVA_FINISHED .and. abs(y(1) - 15.0_wp) < 1.0e-8_wp, &
                   'jump of 10 in y at t = 1: y(3) = 15')

        ! a large jump with restart(y): y1 += 1 at t = 3 on the oscillator
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-11_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=6.0_wp, output_points=[3.0_wp])
        do
            call s%advance(event)
            if (event == DIVA_POINT) then
                y2 = s%y()
                call s%restart([1.0_wp])
                call check(s%status() == DIVA_ERROR .and. index(s%message(), 'size') > 0, &
                           'restart(y): wrong size rejected')
                call s%restart(y2 + [1.0_wp, 0.0_wp])
            end if
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        y2 = s%y()
        call check(event == DIVA_FINISHED .and. maxval(abs(y2 - [cos(6.0_wp) + cos(3.0_wp), &
                   -sin(6.0_wp) - sin(3.0_wp)])) < 1.0e-8_wp, 'restart(y) with a jump of 1 in y1 at t = 3')

        ! a restart at an event found by integrate
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-10_wp)
        call s%set_events(g_cross, n_interpolating=1, tol=1.0e-9_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp])
        block
            call s%integrate(3.0_wp, y2, istat)
            call check(istat == DIVA_EVENT .and. abs(s%t() - acos(0.0_wp)) < 1.0e-8_wp, &
                       'integrate stops at the event t = pi/2 (event tolerance set)')
            call check(exact(y2, s%t(), 1.0e-8_wp), 'and returns y there')
            call s%restart()
            call s%integrate(3.0_wp, y2, istat)
            call check(istat == 0 .and. exact(y2, 3.0_wp, 1.0e-8_wp), 'restart, then on to t = 3')
        end block
    end subroutine test_discontinuity

    subroutine test_error_control()
        !! the other kinds of error control, and the local error estimates
        type(diva_solver) :: s
        real(wp) :: y(2)
        integer :: istat, code
        character(len=60) :: what
        write (*, '(A)') 'error control:'
        do code = 2, 5
            call s%initialize(neq=2, derivs=growth)
            call s%add_tolerance_group(last=2, tol=1.0e-11_wp, kind=DIVA_RELATIVE, code=code)
            call s%start(0.0_wp, [1.0_wp, 1.0_wp])
            call s%integrate(5.0_wp, y, istat)
            write (what, '(A,I0,A)') 'DIVA_RELATIVE, code ', code, ': solution right'
            call check(istat == 0 .and. abs(y(1)/exp(5.0_wp) - 1) < 1.0e-6_wp .and. &
                       abs(y(2)/exp(-5.0_wp) - 1) < 1.0e-5_wp, trim(what))
        end do
        call s%initialize(neq=2, derivs=growth)
        call s%add_tolerance_group(last=2, tol=1.0e-11_wp, kind=DIVA_RELATIVE_FIXED, factor=1.0_wp)
        call s%start(0.0_wp, [1.0_wp, 1.0_wp])
        call s%integrate(5.0_wp, y, istat)
        call check(istat == 0 .and. abs(y(1)/exp(5.0_wp) - 1) < 1.0e-6_wp, 'DIVA_RELATIVE_FIXED: solution right')

        ! no error check for the second equation
        call s%initialize(neq=2, derivs=growth)
        call s%add_tolerance_group(last=1, tol=1.0e-10_wp)
        call s%add_tolerance_group(last=2, tol=0.0_wp, kind=DIVA_NO_CHECK)
        call s%start(0.0_wp, [1.0_wp, 1.0_wp])
        call s%integrate(3.0_wp, y, istat)
        call check(istat == 0 .and. abs(y(1)/exp(3.0_wp) - 1) < 1.0e-7_wp, 'DIVA_NO_CHECK: integration done')

        ! a tolerance too small for the precision: a warning; DIVA raises it
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_messages(print=.false.)
        call s%set_tolerance(1.0e-18_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp])
        call s%integrate(3.0_wp, y, istat)
        call check(istat == DIVA_WARNING .and. len(s%message()) > 0, &
                   'integrate: tolerance too small gives DIVA_WARNING, with the message')
        call check(exact(y, 3.0_wp, 1.0e-10_wp), 'and the integration reached tout')
        call s%integrate(4.0_wp, y, istat)
        call check(istat == 0 .and. s%message() == '', 'the next call: no warning (none repeated)')

        ! the order groups (option 19) of the two-equation oscillator
        call order_groups([-1, 2], 'same order for both equations', .true.)
        call order_groups([-2, 2], 'order not increased', .false.)
        call order_groups([-4, 2], 'order at most 4, not decreased', .false.)
        call order_groups([1, 2], 'separate orders', .false.)
        call order_groups([0, 2], 'orders not changed', .false.)
    contains
        subroutine order_groups(codes, what, same)
            !! integrate with order groups `codes`
            integer, intent(in) :: codes(:)        !! the option 19 codes
            character(len=*), intent(in) :: what   !! description
            logical, intent(in) :: same            !! the orders of the two equations must be equal
            type(diva_stats) :: st
            call s%initialize(neq=2, derivs=oscillator)
            call s%set_tolerance(1.0e-9_wp)
            call s%set_order_groups(codes)
            call s%start(0.0_wp, [1.0_wp, 0.0_wp])
            call s%integrate(3.0_wp, y, istat)
            st = s%stats()
            call check(istat == 0 .and. exact(y, 3.0_wp, 1.0e-6_wp), 'order groups: ' // what)
            if (same) call check(st%orders(1) == st%orders(2), '  the orders are equal')
            if (codes(1) == -4) call check(all(st%orders <= 4), '  the orders are <= 4')
        end subroutine order_groups
    end subroutine test_error_control

    subroutine test_groups_and_dump()
        !! equation groups seen by the derivative routine, and the dump
        type(diva_solver) :: s
        real(wp) :: y(4)
        integer :: istat
        write (*, '(A)') 'groups and dump:'
        max_group = 0
        call s%initialize(neq=2, order=2, derivs=pair)
        call s%set_tolerance(1.0e-10_wp)
        call s%set_equation_groups([1, 2])
        call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp])
        call s%integrate(2.0_wp, y, istat)
        call check(istat == 0 .and. abs(y(3) - sin(2.0_wp)) < 1.0e-8_wp, 'two equation groups: solution right')
        call check(max_group == 2, 'group() is 2 for the second group')
        call s%set_messages(print=.true.)
        call s%dump(level=1, text=' state after t = 2')
        call s%dump()
        call check(s%status() == 0, 'dump() works')
    end subroutine test_groups_and_dump

    subroutine test_argument_errors()
        !! the argument checks of the API
        type(diva_solver) :: s
        type(diva_stats) :: st
        real(wp) :: y(2)
        integer :: istat, event
        write (*, '(A)') 'argument checks:'
        call s%restart()
        call check(s%status() == DIVA_ERROR, 'restart before start rejected')
        call s%discontinuity()
        call check(s%status() == DIVA_ERROR, 'discontinuity before start rejected')
        call s%interpolate(1.0_wp, y, status=istat)
        call check(istat == DIVA_ERROR, 'interpolate before start rejected')
        call check(size(s%y()) == 0, 'y() is empty before start')
        st = s%stats()
        call check(size(st%orders) == 0, 'stats() before start: no orders')
        call s%start(0.0_wp, [1.0_wp], status=istat)
        call check(istat == DIVA_ERROR, 'start before initialize rejected')

        call s%initialize(neq=2, orders=[1], derivs=oscillator, status=istat)
        call check(istat == DIVA_ERROR, 'initialize: wrong size of orders rejected')
        call s%initialize(neq=2, derivs=oscillator)
        call s%add_tolerance_group(last=2, tol=1.0e-8_wp, kind=DIVA_RELATIVE, code=7)
        call check(s%status() == DIVA_ERROR, 'add_tolerance_group: code 7 rejected')
        call s%initialize(neq=2, derivs=oscillator)
        call s%add_tolerance_group(last=2, tol=1.0e-8_wp, kind=99)
        call check(s%status() == DIVA_ERROR, 'add_tolerance_group: unknown kind rejected')
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_events(g_cross, n_interpolating=501)
        call check(s%status() == DIVA_ERROR, 'set_events: 501 functions rejected')
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_step(fixed=.true.)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], status=istat)
        call check(istat == DIVA_ERROR, 'a fixed step without h0 rejected')

        ! errors that the engine finds in the setup
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_messages(print=.false.)
        call s%set_tolerance(1.0e-8_wp)
        call s%set_equation_groups([3])
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], status=istat)
        call check(istat == DIVA_ERROR .and. index(s%message(), 'start: DIVA found an error') == 1, &
                   'equation groups past neq: an error from the engine')
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_messages(print=.false.)
        call s%set_tolerance(1.0e-8_wp)
        call s%set_step(hmin=1.0_wp, hmax=0.1_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], status=istat)
        if (istat == 0) then
            call s%advance(event)
            istat = merge(DIVA_ERROR, 0, event == DIVA_ERROR)
        end if
        call check(istat == DIVA_ERROR .and. index(s%message(), 'HMIN') > 0, 'hmin > hmax rejected')

        ! an engine error during integrate
        block
            real(wp) :: y2(2)
            call s%initialize(neq=2, derivs=oscillator)
            call s%set_messages(print=.false.)
            call s%set_tolerance(1.0e-13_wp)
            call s%set_step(hmin=0.5_wp)
            call s%start(0.0_wp, [1.0_wp, 0.0_wp])
            call s%integrate(10.0_wp, y2, istat)
            call check(istat == DIVA_ERROR .and. index(s%message(), 'HMIN') > 0, &
                       'integrate returns DIVA_ERROR for an engine error')
        end block

        ! the restart and discontinuity checks while integrating
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-8_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=1.0_wp)
        do
            call s%advance(event)
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        call s%restart()
        call check(s%status() == DIVA_ERROR, 'restart after the end rejected')
        call s%discontinuity()
        call check(s%status() == DIVA_ERROR, 'discontinuity after the end rejected')
    end subroutine test_argument_errors

    subroutine test_fixed_step_change()
        !! changing a fixed step at a step change event
        type(diva_solver) :: s
        integer :: event, n
        write (*, '(A)') 'changing a fixed step:'
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_step(h0=0.01_wp, fixed=.true.)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=1.0_wp, report_step_changes=.true.)
        n = 0
        do
            call s%advance(event)
            if (event == DIVA_STEP_CHANGE) then
                n = n + 1
                if (n == 10) call s%change_step(0.05_wp)
            end if
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        call check(event == DIVA_FINISHED .and. abs(s%h() - 0.05_wp) < 1.0e-12_wp, &
                   'step changed to 0.05 at an event')
        call check(abs(s%step_count() - 28) <= 2, 'about 10 + 18 steps')
        call check(exact(s%y(), 1.0_wp, 1.0e-6_wp), 'the solution is right')
    end subroutine test_fixed_step_change

    subroutine test_hmin_during_integration()
        !! HMIN reached after the start: the step held at HMIN, and the error
        !! when the error estimates need a smaller step
        type(diva_solver) :: s
        real(wp) :: y(1), yref(1)
        integer :: istat
        write (*, '(A)') 'the step size limit HMIN during the integration:'
        ! the chirp needs h of about 0.1 after the start, and 0.015 by t = 30
        call s%initialize(neq=1, derivs=chirp)
        call s%set_tolerance(1.0e-4_wp)
        call s%set_step(h0=0.1_wp)
        call s%start(0.0_wp, [0.0_wp])
        call s%integrate(30.0_wp, yref, istat)
        call s%initialize(neq=1, derivs=chirp)
        call s%set_tolerance(1.0e-4_wp)
        call s%set_messages(print=.false.)
        call s%set_step(h0=0.1_wp, hmin=0.03_wp)
        call s%start(0.0_wp, [0.0_wp])
        call s%integrate(30.0_wp, y, istat)
        call check(istat == DIVA_ERROR .and. index(s%message(), 'require a step size < HMIN') > 0, &
                   'hmin = 0.03: the error estimates require h < HMIN')
        call check(s%t() > 5.0_wp .and. s%t() < 30.0_wp, '  after the start, before the end')
        call s%initialize(neq=1, derivs=chirp)
        call s%set_tolerance(1.0e-4_wp)
        call s%set_step(h0=0.1_wp, hmin=0.014_wp)
        call s%start(0.0_wp, [0.0_wp])
        call s%integrate(30.0_wp, y, istat)
        call check(istat == 0 .and. abs(y(1) - yref(1)) < 1.0e-6_wp, 'hmin = 0.014: the integration goes through')
    end subroutine test_hmin_during_integration

    subroutine test_events_extrapolated_final()
        !! event functions together with a final point reached by extrapolation
        type(diva_solver) :: s
        real(wp) :: y(2)
        integer :: event, kind
        logical :: found
        character(len=*), parameter :: what(2) = ['interpolating', 'extrapolating']
        write (*, '(A)') 'events with the final point extrapolated:'
        do kind = 1, 2
            call s%initialize(neq=2, derivs=oscillator)
            call s%set_tolerance(1.0e-10_wp)
            if (kind == 1) call s%set_events(g_half, n_interpolating=1)
            if (kind == 2) call s%set_events(g_half, n_extrapolating=1)
            call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=2.0_wp, final=DIVA_EXTRAPOLATE)
            found = .false.
            do
                call s%advance(event)
                if (event == DIVA_EVENT) found = abs(s%t() - acos(0.5_wp)) < 1.0e-8_wp
                if (event == DIVA_FINAL) y = s%y()
                if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
            end do
            call check(event == DIVA_FINISHED .and. found, trim(what(kind)) // ' event found at pi/3')
            call check(exact(y, 2.0_wp, 1.0e-9_wp), '  and the extrapolated final point is right')
        end do
    end subroutine test_events_extrapolated_final

    subroutine test_save_with_restart()
        !! saving the solution while DIVA restarts after reducing the step too
        !! fast (an abrupt change in f that it is not told about)
        type(diva_solver) :: s
        type(diva_solution) :: sol
        real(wp) :: y(1)
        integer :: event, nwarn
        write (*, '(A)') 'the solution saved across restarts:'
        call s%initialize(neq=1, derivs=switch_on)
        call s%set_tolerance(1.0e-8_wp)
        call s%set_messages(print=.false.)
        call s%start(0.0_wp, [0.0_wp], tf=4.0_wp, save_solution=.true.)
        nwarn = 0
        do
            call s%advance(event)
            if (event == DIVA_WARNING) then
                if (index(s%message(), 'reduced too fast') > 0) nwarn = nwarn + 1
            end if
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        call check(event == DIVA_FINISHED .and. nwarn > 0, 'restarts after reducing the step too fast')
        sol = s%solution()
        y = sol%y(1.0_wp)
        call check(abs(y(1)) < 1.0e-10_wp, '  the saved solution before the change: y = 0')
        y = sol%y(2.05_wp)
        call check(abs(y(1) - (1.0_wp - exp(-5.0_wp))) < 1.0e-6_wp, '  after it: y = 1 - exp(-100 (t - 2))')
        y = sol%y(4.0_wp)
        call check(abs(y(1) - 1.0_wp) < 1.0e-8_wp, '  at the end: y = 1')
    end subroutine test_save_with_restart

    end module test_features_data

    program test_features
    !! Tests of the `divalib` features not covered by [[test_api]].
    use test_features_data

    implicit none

    call test_output_options()
    call test_discontinuity()
    call test_error_control()
    call test_groups_and_dump()
    call test_argument_errors()
    call test_fixed_step_change()
    call test_hmin_during_integration()
    call test_events_extrapolated_final()
    call test_save_with_restart()

    if (n_failed > 0) then
        write (error_unit, '(I0,A)') n_failed, ' check(s) FAILED'
        error stop 1
    end if
    write (*, '(A)') 'All feature tests PASSED'

    end program test_features
!*************************************************************************
