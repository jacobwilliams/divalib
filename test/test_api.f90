!*************************************************************************
!>
!  Tests of the object oriented interface, `divalib`.

    module test_api_problems

    use divalib

    implicit none

    real(wp), parameter :: pi = acos(-1.0_wp)

    type, extends(diva_solver) :: decay_solver
        !! a solver carrying problem data
        real(wp) :: k = 0.0_wp
    end type decay_solver

    real(wp) :: s_sign = 1.0_wp  !! sign of the forcing in `switched`

    contains

    subroutine two_body(me, t, y, f)
        !! x'' = -x/r^3, y'' = -y/r^3; state [x, x', y, y']
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: f(:)
        real(wp) :: r3
        r3 = sqrt(y(1)**2 + y(3)**2)**3
        f(1) = -y(1) / r3
        f(2) = -y(3) / r3
    end subroutine two_body

    subroutine oscillator1(me, t, y, f)
        !! first order: y1' = y2, y2' = -y1
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: f(:)
        f(1) = y(2)
        f(2) = -y(1)
    end subroutine oscillator1

    subroutine mixed(me, t, y, f)
        !! x'' = -x (state x, x'), z' = x : z = sin t
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: f(:)
        f(1) = -y(1)
        f(2) = y(1)
    end subroutine mixed

    subroutine decay(me, t, y, f)
        !! y' = -k y, with k in the extended solver
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: f(:)
        select type (me)
        class is (decay_solver)
            f(1) = -me%k * y(1)
        class default
            error stop 'decay: wrong solver type'
        end select
    end subroutine decay

    subroutine variational(me, t, y, f)
        !! x'' = -x (group 1) and its variation u'' = -u (group 2)
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: f(:)
        f(1) = -y(1)
        f(2) = -y(3)
    end subroutine variational

    subroutine g_circle(me, t, y, g)
        !! zeros at y = 0 (t = k pi) and at x = 0.5 (t = pi/3, 5pi/3, ...)
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: g(:)
        g(1) = y(3)
        g(2) = y(1) - 0.5_wp
    end subroutine g_circle

    subroutine switched(me, t, y, f)
        !! y1' = y2, y2' = -y1 + s: s changes sign at y1 = 0.8 (an
        !! extrapolating event, so the step does not cross the switch)
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: f(:)
        f(1) = y(2)
        f(2) = -y(1) + s_sign
    end subroutine switched

    subroutine g_switch(me, t, y, g)
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: g(:)
        g(1) = y(1) - 0.8_wp
    end subroutine g_switch

    end module test_api_problems
!*************************************************************************

    module test_api_data
    !! the data and the user routines of [[test_api]] (a module, so that no
    !! internal procedure is passed as an argument)
    use divalib
    use diva_core, only: diva_class
    use test_api_problems
    use iso_fortran_env, only: error_unit

    implicit none

    integer :: n_failed = 0

    contains

    subroutine check(ok, msg)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: msg
        if (ok) then
            write (*, '(A,A)') '  ok:     ', msg
        else
            write (*, '(A,A)') '  FAILED: ', msg
            n_failed = n_failed + 1
        end if
    end subroutine check

    subroutine test_integrate()
        type(diva_solver) :: s
        real(wp) :: y(4), err, tout
        integer :: istat, k
        write (*, '(A)') 'integrate to a sequence of output times:'
        call s%initialize(neq=2, order=2, derivs=two_body, status=istat)
        call check(istat == 0, 'initialize')
        call s%set_tolerance(1.0e-11_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], status=istat)
        call check(istat == 0, 'start')
        err = 0.0_wp
        do k = 1, 10
            tout = 0.7_wp * k
            call s%integrate(tout, y, istat)
            if (istat /= 0) exit
            err = max(err, maxval(abs(y - [cos(tout), -sin(tout), sin(tout), cos(tout)])))
        end do
        call check(istat == 0, 'all integrations succeeded')
        call check(abs(s%t() - 7.0_wp) < 1.0e-14_wp, 't() is the last output time')
        call check(err < 1.0e-8_wp, 'solution accurate at every tout')
        call check(s%derivative_evaluations() > 0 .and. s%step_count() > 0, 'statistics available')
    end subroutine test_integrate

    subroutine test_advance()
        type(diva_solver) :: s
        integer :: event, n_initial, n_output, n_point, n_final, n_finished, ipts(2)
        real(wp) :: err, tq, yq(4), fq(2)
        logical :: ordered
        real(wp) :: tlast
        write (*, '(A)') 'advance: event loop with output interval and extra points:'
        call s%initialize(neq=2, order=2, derivs=two_body)
        call s%set_tolerance(1.0e-11_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], tf=4.0_wp, &
                     output_interval=1.0_wp, output_points=[0.5_wp, 2.25_wp])
        n_initial = 0; n_output = 0; n_point = 0; n_final = 0; n_finished = 0
        err = 0.0_wp; ordered = .true.; tlast = -1.0_wp; ipts = 0
        do
            call s%advance(event)
            select case (event)
            case (DIVA_INITIAL); n_initial = n_initial + 1
            case (DIVA_OUTPUT);  n_output = n_output + 1
            case (DIVA_POINT)
                n_point = n_point + 1
                if (n_point <= 2) ipts(n_point) = s%point_index()
            case (DIVA_FINAL);   n_final = n_final + 1
            case (DIVA_FINISHED); n_finished = n_finished + 1; exit
            case default
                call check(.false., 'unexpected event'); exit
            end select
            ordered = ordered .and. s%t() >= tlast
            tlast = s%t()
            err = max(err, maxval(abs(s%y() - [cos(s%t()), -sin(s%t()), sin(s%t()), cos(s%t())])))
            if (event == DIVA_OUTPUT .and. n_output == 2) then
                tq = s%t() - 0.01_wp
                call s%interpolate(tq, yq, fq)
                call check(maxval(abs(yq - [cos(tq), -sin(tq), sin(tq), cos(tq)])) < 1.0e-8_wp, &
                           'interpolate() within the last step')
                call check(maxval(abs(fq - [-cos(tq), -sin(tq)])) < 1.0e-8_wp, &
                           'interpolate() gives the derivatives (x, y)')
            end if
        end do
        call check(n_initial == 1, 'one initial output')
        call check(n_output == 4, 'outputs at t = 1, 2, 3, 4 (t = 4 also gives the final output)')
        call check(n_point == 2 .and. all(ipts == [1, 2]), 'outputs at the two extra points, in order')
        call check(n_final == 1 .and. n_finished == 1, 'final output, then finished')
        call check(ordered, 'outputs in order of t')
        call check(err < 1.0e-8_wp, 'solution accurate at every output')
    end subroutine test_advance

    subroutine test_engine_identical()
        !! the layer must give bit-for-bit the results of the engine itself
        type(diva_solver) :: s
        type(diva_class) :: c
        real(wp) :: y1(4), tspecs(4), y(8), f(100)
        integer :: kord(20), iopt(10), istat
        write (*, '(A)') 'same results as diva_core:'
        call s%initialize(neq=2, order=2, derivs=two_body)
        call s%set_tolerance(1.0e-10_wp)
        call s%set_step(h0=0.1_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], tf=6.0_wp)
        call s%integrate(6.0_wp, y1, istat)
        tspecs = [0.0_wp, 0.1_wp, 6.0_wp, 6.0_wp]
        y = 0; y(1:4) = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp]
        f = 0; kord = 0; iopt = 0
        kord(10) = 2; f(50) = 1.0e-10_wp
        iopt(1:6) = [16, 10, 50, 17, 2, 0]
        do
            call c%diva(tspecs, y, f, kord, 2, engine_derivs, engine_output, 4, 8, 100, 20, iopt)
            if (kord(1) == 1) exit
        end do
        call check(istat == 0, 'integration succeeded')
        call check(all(y1 == y(1:4)), 'solution identical to a direct diva_core run')
    end subroutine test_engine_identical

    subroutine engine_derivs(me, t, y, f, kord)
        class(diva_class), intent(inout) :: me
        real(wp) :: t(*), y(*), f(*)
        integer :: kord(*)
        real(wp) :: r3
        r3 = sqrt(y(1)**2 + y(3)**2)**3
        f(1) = -y(1) / r3
        f(2) = -y(3) / r3
    end subroutine engine_derivs

    subroutine engine_output(me, t, y, f, kord)
        class(diva_class), intent(inout) :: me
        real(wp) :: t(*), y(*), f(*)
        integer :: kord(*)
    end subroutine engine_output

    subroutine test_events()
        type(diva_solver) :: s
        integer :: event, n, idx(10)
        real(wp) :: te(10), texp(4)
        integer :: iexp(4)
        write (*, '(A)') 'interpolating events:'
        call s%initialize(neq=2, order=2, derivs=two_body)
        call s%set_tolerance(1.0e-11_wp)
        call s%set_events(g_circle, n_interpolating=2)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], tf=4.0_wp, skip_initial=.true.)
        n = 0
        do
            call s%advance(event)
            if (event == DIVA_EVENT .and. n < size(te)) then
                n = n + 1
                te(n) = s%t()
                idx(n) = s%event_index()
            end if
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        texp = [pi/3, pi, 5*pi/3, 0.0_wp]
        iexp = [2, 1, 2, 0]
        call check(event == DIVA_FINISHED, 'integration finished')
        call check(n == 2, 'two events in [0, 4]')   ! pi/3 and pi
        if (n == 2) then
            call check(all(idx(1:2) == iexp(1:2)), 'right event functions')
            call check(maxval(abs(te(1:2) - texp(1:2))) < 1.0e-8_wp, 'events located accurately')
        end if
    end subroutine test_events

    subroutine test_extrapolating_event()
        !! y1' = y2, y2' = -y1 + s, s = 1 then -1 after y1 reaches 0.8:
        !! restart there with the new right hand side.
        type(diva_solver) :: s
        integer :: event, nev
        real(wp) :: y(2), t1, ye1, ye2, t2
        logical :: y2_ok
        write (*, '(A)') 'extrapolating event and restart:'
        s_sign = 1.0_wp
        call s%initialize(neq=2, derivs=switched)
        call s%set_tolerance(1.0e-11_wp)
        call s%set_events(g_switch, n_extrapolating=1)
        call s%start(0.0_wp, [0.0_wp, 1.0_wp], tf=3.0_wp, skip_initial=.true.)
        nev = 0
        t1 = -1.0_wp
        do
            call s%advance(event)
            if (event == DIVA_EVENT) then
                nev = nev + 1
                if (nev == 1) then
                    t1 = s%t()
                    s_sign = -1.0_wp
                    call s%restart()
                else
                    y = s%y()
                    y2_ok = abs(y(1) - 0.8_wp) < 1.0e-8_wp
                end if
            end if
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        y = s%y()
        ! before the switch: y1 = 1 - cos t + sin t ; 0.8 is reached at t1
        ye1 = 1.0_wp - cos(t1) + sin(t1)
        call check(event == DIVA_FINISHED, 'integration finished')
        ! after the switch y1 oscillates about -1 with amplitude >= 1.8, so it
        ! reaches 0.8 again (no restart there)
        call check(nev == 2, 'two events')
        if (nev == 2) call check(y2_ok, 'second event also where y1 = 0.8')
        call check(abs(ye1 - 0.8_wp) < 1.0e-8_wp, 'event located where y1 = 0.8')
        ! after: y1 = -1 + A cos(t-t1) + B sin(t-t1), A = 1.8, B = y2(t1)
        t2 = 3.0_wp
        ye2 = -1.0_wp + 1.8_wp*cos(t2 - t1) + (sin(t1) + cos(t1))*sin(t2 - t1)
        call check(abs(y(1) - ye2) < 1.0e-7_wp, 'solution after the restart accurate')
    end subroutine test_extrapolating_event

    subroutine test_tolerance_groups()
        type(diva_solver) :: s
        real(wp) :: y(2)
        integer :: istat
        write (*, '(A)') 'tolerance groups (absolute and relative):'
        call s%initialize(neq=2, derivs=oscillator1)
        call s%add_tolerance_group(1, 1.0e-10_wp)
        call s%add_tolerance_group(2, 1.0e-10_wp, kind=DIVA_RELATIVE)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp])
        call s%integrate(10.0_wp, y, istat)
        call check(istat == 0, 'integration succeeded')
        call check(maxval(abs(y - [cos(10.0_wp), -sin(10.0_wp)])) < 1.0e-7_wp, 'solution accurate')
    end subroutine test_tolerance_groups

    subroutine test_mixed_orders()
        type(diva_solver) :: s
        real(wp) :: y(3)
        integer :: istat
        write (*, '(A)') 'mixed orders (2 and 1):'
        call s%initialize(neq=2, orders=[2, 1], derivs=mixed)
        call s%set_tolerance(1.0e-11_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])   ! x, x', z
        call s%integrate(5.0_wp, y, istat)
        call check(istat == 0, 'integration succeeded')
        call check(maxval(abs(y - [cos(5.0_wp), -sin(5.0_wp), sin(5.0_wp)])) < 1.0e-8_wp, &
                   'solution accurate')
    end subroutine test_mixed_orders

    subroutine test_extended_type()
        type(decay_solver) :: s
        real(wp) :: y(1)
        integer :: istat
        write (*, '(A)') 'extended solver type carrying data:'
        s%k = 0.5_wp
        call s%initialize(neq=1, derivs=decay)
        call s%set_tolerance(1.0e-12_wp)
        call s%start(0.0_wp, [2.0_wp])
        call s%integrate(4.0_wp, y, istat)
        call check(istat == 0 .and. abs(y(1) - 2.0_wp*exp(-2.0_wp)) < 1.0e-9_wp, 'y = 2 exp(-k t)')
    end subroutine test_extended_type

    subroutine test_equation_groups()
        type(diva_solver) :: s
        real(wp) :: y(4)
        integer :: istat
        write (*, '(A)') 'equation groups (option 18):'
        call s%initialize(neq=2, order=2, derivs=variational)
        call s%set_tolerance(1.0e-11_wp)
        call s%set_equation_groups([1, 2])
        call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp])  ! x = cos t, u = sin t
        call s%integrate(6.0_wp, y, istat)
        call check(istat == 0, 'integration succeeded')
        call check(maxval(abs(y - [cos(6.0_wp), -sin(6.0_wp), sin(6.0_wp), cos(6.0_wp)])) < 1.0e-8_wp, &
                   'solution accurate')
    end subroutine test_equation_groups

    subroutine test_engine_errors()
        !! errors found by the engine: returned with the message, not printed,
        !! and the program is not stopped
        type(diva_solver) :: s
        integer :: event
        write (*, '(A)') 'errors from the engine are returned, not printed:'
        call s%initialize(neq=2, order=2, derivs=two_body)
        call s%set_tolerance(1.0e-13_wp)
        call s%set_step(hmin=0.5_wp)
        call s%set_messages(print=.false.)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], tf=10.0_wp)
        do
            call s%advance(event)
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        call check(event == DIVA_ERROR, 'step size < HMIN reported as DIVA_ERROR')
        call check(index(s%message(), 'HMIN') > 0, 'message() has the text of the error')
        call s%advance(event)
        call check(event == DIVA_ERROR, 'advance after a fatal error is rejected')
    end subroutine test_engine_errors

    subroutine test_fixed_step()
        !! fixed step size (no error control), and changing it
        type(diva_solver) :: s
        integer :: event, nsteps, nbad
        real(wp) :: y(2)
        integer :: istat
        write (*, '(A)') 'fixed step size:'
        call s%initialize(neq=2, derivs=oscillator1)
        call s%set_step(h0=0.01_wp, fixed=.true.)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=1.0_wp, report_step_changes=.true.)
        nsteps = 0
        nbad = 0
        do
            call s%advance(event)
            if (event == DIVA_STEP_CHANGE) then
                nsteps = nsteps + 1
                if (abs(s%h() - 0.01_wp) > 1.0e-12_wp) nbad = nbad + 1
            end if
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        y = s%y()
        call check(event == DIVA_FINISHED, 'integration finished')
        call check(nbad == 0, 'every step has h = 0.01 (to rounding)')
        call check(abs(s%step_count() - 100) <= 1, 'about 100 steps for t in [0, 1]')
        call check(maxval(abs(y - [cos(1.0_wp), -sin(1.0_wp)])) < 1.0e-8_wp, 'solution accurate')

        ! h = 0.01 to t = 0.5, then 0.02: about 50 + 25 steps
        call s%initialize(neq=2, derivs=oscillator1)
        call s%set_step(h0=0.01_wp, fixed=.true.)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp])
        call s%integrate(0.5_wp, y, istat)
        call s%change_step(0.02_wp)
        call s%integrate(1.0_wp, y, istat)
        call check(istat == 0, 'integration with a changed step size succeeded')
        call check(abs(s%step_count() - 75) <= 2, 'about 75 steps after changing h to 0.02 at t = 0.5')
        call check(abs(s%h() - 0.02_wp) < 1.0e-15_wp, 'h() is the new step size')
        call check(maxval(abs(y - [cos(1.0_wp), -sin(1.0_wp)])) < 1.0e-7_wp, 'solution accurate')
        call s%initialize(neq=2, derivs=oscillator1)
        call s%change_step(0.1_wp)
        call check(s%status() == DIVA_ERROR, 'change_step without a fixed step rejected')
    end subroutine test_fixed_step

    subroutine test_stats()
        !! statistics of an integration
        type(diva_solver) :: s
        type(diva_stats) :: st
        real(wp) :: y(4)
        integer :: istat
        write (*, '(A)') 'statistics:'
        call s%initialize(neq=2, order=2, derivs=two_body)
        call s%set_tolerance(1.0e-10_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp])
        call s%integrate(5.0_wp, y, istat)
        st = s%stats()
        call check(st%steps == s%step_count() .and. st%steps > 0, 'steps')
        call check(st%evaluations == s%derivative_evaluations() .and. &
                   st%evaluations >= st%steps, 'derivative evaluations')
        call check(st%h == s%h(), 'step size')
        call check(size(st%orders) == 2, 'an order for each equation')
        if (size(st%orders) == 2) call check(all(st%orders >= 1 .and. st%orders < st%max_differences), &
                                             'orders in [1, max_differences)')
        call check(st%error_ratio > 0.0_wp .and. st%error_ratio <= 1.0_wp, 'error ratio in (0, 1]')
        call check(st%worst_equation >= 1 .and. st%worst_equation <= 2, 'equation with the largest error ratio')
    end subroutine test_stats

    subroutine test_errors()
        type(diva_solver) :: s
        integer :: istat, event
        real(wp) :: y(2)
        write (*, '(A)') 'errors are returned, not printed:'
        call s%initialize(neq=0, derivs=oscillator1, status=istat)
        call check(istat == DIVA_ERROR .and. len(s%message()) > 0, 'neq = 0 rejected')
        call s%initialize(neq=2, orders=[1, 3], derivs=oscillator1, status=istat)
        call check(istat == DIVA_ERROR, 'order 3 rejected')
        call s%initialize(neq=2, derivs=oscillator1)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], status=istat)
        call check(istat == DIVA_ERROR, 'start without a tolerance rejected')
        call s%set_tolerance(1.0e-8_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp], status=istat)
        call check(istat == DIVA_ERROR, 'wrong size of y0 rejected')
        call s%advance(event)
        call check(event == DIVA_ERROR, 'advance before a successful start rejected')
        call s%integrate(1.0_wp, y, istat)
        call check(istat == DIVA_ERROR, 'integrate before a successful start rejected')
    end subroutine test_errors

    end module test_api_data

    program test_api
    use test_api_data
    use iso_fortran_env, only: error_unit

    implicit none

    call test_integrate()
    call test_advance()
    call test_engine_identical()
    call test_events()
    call test_extrapolating_event()
    call test_tolerance_groups()
    call test_mixed_orders()
    call test_extended_type()
    call test_equation_groups()
    call test_errors()
    call test_engine_errors()
    call test_fixed_step()
    call test_stats()

    if (n_failed > 0) then
        write (error_unit, '(I0,A)') n_failed, ' check(s) FAILED'
        error stop 1
    end if
    write (*, '(A)') 'All API tests PASSED'

    end program test_api
!*************************************************************************
