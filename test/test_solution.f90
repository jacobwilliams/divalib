!*************************************************************************
!>
!  Tests of the saved solution (`save_solution=.true.`, DIVA's option 9):
!  the state anywhere in the interval after the integration, compared with
!  the exact solution.

    module test_solution_data
    !! the problems and checks of [[test_solution]]
    use divalib
    use iso_fortran_env, only: error_unit

    implicit none

    integer :: n_failed = 0     !! number of failed checks
    real(wp) :: s_sign = 1.0_wp !! the forcing of `switched` (changed at an event)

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

    subroutine two_body(me, t, y, f)
        !! the circular orbit, as two second order equations: [x, x', y, y']
        class(diva_solver), intent(inout) :: me !! the solver
        real(wp), intent(in) :: t               !! the independent variable
        real(wp), intent(in) :: y(:)            !! the state
        real(wp), intent(out) :: f(:)           !! the second derivatives
        real(wp) :: r3
        r3 = sqrt(y(1)**2 + y(3)**2)**3
        f = [-y(1), -y(3)] / r3
    end subroutine two_body

    subroutine switched(me, t, y, f)
        !! y1' = y2, y2' = -y1 + s: s changes sign at an event
        class(diva_solver), intent(inout) :: me !! the solver
        real(wp), intent(in) :: t               !! the independent variable
        real(wp), intent(in) :: y(:)            !! the state
        real(wp), intent(out) :: f(:)           !! the derivatives
        f(1) = y(2)
        f(2) = -y(1) + s_sign
    end subroutine switched

    subroutine g_switch(me, t, y, g)
        !! the event: y1 = 0.8
        class(diva_solver), intent(inout) :: me !! the solver
        real(wp), intent(in) :: t               !! the independent variable
        real(wp), intent(in) :: y(:)            !! the state
        real(wp), intent(out) :: g(:)           !! the event function
        g(1) = y(1) - 0.8_wp
    end subroutine g_switch

    real(wp) function max_error(sol, t1, t2, n, random) result(e)
        !! the largest error of the oscillator solution at n points in [t1, t2]
        type(diva_solution), intent(inout) :: sol !! the saved solution
        real(wp), intent(in) :: t1, t2            !! the interval
        integer, intent(in) :: n                  !! the number of points
        logical, intent(in) :: random             !! points in random order (else in order)
        real(wp) :: t, u
        integer :: i
        e = 0.0_wp
        do i = 0, n
            if (random) then
                call random_number(u)
                t = t1 + u * (t2 - t1)
            else
                t = t1 + (t2 - t1) * i / n
            end if
            e = max(e, maxval(abs(sol%y(t) - [cos(t), -sin(t)])))
        end do
    end function max_error

    subroutine test_oscillator()
        !! forward and backward, in order and at random times
        type(diva_solver) :: s
        type(diva_solution) :: sol
        real(wp) :: y(2), f(2)
        integer :: istat
        write (*, '(A)') 'the oscillator, forward to t = 20:'
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-10_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], save_solution=.true.)
        call s%integrate(20.0_wp, y, istat)
        sol = s%solution()
        call check(istat == 0 .and. sol%points() > 5, 'integrated, solution saved')
        call check(maxval(abs(y - [cos(20.0_wp), -sin(20.0_wp)])) < 1.0e-8_wp, &
                   'integrate still returns the state at tout')
        call check(sol%t_first() == 0.0_wp .and. sol%t_last() == 20.0_wp, 'the saved interval is [0, 20]')
        call check(max_error(sol, 0.0_wp, 20.0_wp, 2000, .false.) < 1.0e-8_wp, &
                   'the state is right at 2001 points, in order')
        call check(max_error(sol, 0.0_wp, 20.0_wp, 2000, .true.) < 1.0e-8_wp, &
                   'the state is right at 2001 points, in random order')
        call check(max_error(sol, 20.0_wp, 0.0_wp, 500, .false.) < 1.0e-8_wp, &
                   'the state is right going back from t = 20')
        call sol%eval(7.5_wp, y, f, istat)
        call check(istat == 0 .and. maxval(abs(f - [-sin(7.5_wp), -cos(7.5_wp)])) < 1.0e-8_wp, &
                   'eval gives the derivatives')
        call check(maxval(abs(sol%y(0.0_wp) - [1.0_wp, 0.0_wp])) < 1.0e-12_wp, 'at the initial point')
        call sol%eval(21.0_wp, y, status=istat)
        call check(istat == DIVA_WARNING .and. maxval(abs(y - [cos(21.0_wp), -sin(21.0_wp)])) < 1.0e-3_wp, &
                   'after the interval: extrapolated, with DIVA_WARNING')

        write (*, '(A)') 'the oscillator, backward from t = 0 to -15:'
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-10_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], tf=-15.0_wp, save_solution=.true.)
        call s%integrate(-15.0_wp, y, istat)
        sol = s%solution()
        call check(istat == 0 .and. sol%t_last() == -15.0_wp, 'integrated backward')
        call check(max_error(sol, 0.0_wp, -15.0_wp, 1500, .false.) < 1.0e-8_wp, 'the state is right, in order')
        call check(max_error(sol, -15.0_wp, 0.0_wp, 1500, .true.) < 1.0e-8_wp, 'the state is right, at random')
    end subroutine test_oscillator

    subroutine test_pieces()
        !! several calls of integrate, a second order system, a restart at an
        !! event, a solution kept while the solver is reused, and no solution
        type(diva_solver) :: s
        type(diva_solution) :: sol, sol1
        real(wp) :: y(2), y4(4), t, e, f2(2)
        integer :: istat, i, event
        write (*, '(A)') 'other cases:'
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-10_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp], save_solution=.true.)
        do i = 1, 10
            call s%integrate(1.5_wp * i, y, istat)
        end do
        sol = s%solution()
        call check(sol%t_last() == 15.0_wp .and. max_error(sol, 0.0_wp, 15.0_wp, 1500, .true.) < 1.0e-8_wp, &
                   'integrate called 10 times: the solution is right on [0, 15]')

        ! a second order system: the state is [x, x', y, y']
        call s%initialize(neq=2, order=2, derivs=two_body)
        call s%set_tolerance(1.0e-11_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], save_solution=.true.)
        call s%integrate(10.0_wp, y4, istat)
        sol1 = s%solution()
        e = 0.0_wp
        do i = 0, 1000
            t = 0.01_wp * i
            call sol1%eval(t, y4, f2)
            e = max(e, maxval(abs(y4 - [cos(t), -sin(t), sin(t), cos(t)])), &
                       maxval(abs(f2 - [-cos(t), -sin(t)])))
        end do
        call check(e < 1.0e-8_wp, 'second order equations: [x, x'', y, y''] and [x'''', y''''] right')

        ! a restart at an event, where the derivatives change
        s_sign = 1.0_wp
        call s%initialize(neq=2, derivs=switched)
        call s%set_tolerance(1.0e-10_wp)
        call s%set_events(g_switch, n_extrapolating=1)
        call s%start(0.0_wp, [0.0_wp, 0.0_wp], tf=4.0_wp, save_solution=.true.)
        do
            call s%advance(event)
            if (event == DIVA_EVENT) then
                s_sign = -1.0_wp
                call s%restart()
            end if
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        sol = s%solution()
        ! before the event (t = acos(0.2)): y1 = 1 - cos t
        t = 0.9_wp * acos(0.2_wp)
        y = sol%y(t)
        call check(event == DIVA_FINISHED .and. abs(y(1) - (1.0_wp - cos(t))) < 1.0e-8_wp, &
                   'a restart at an event: right before it')
        y = s%y()
        call check(maxval(abs(sol%y(4.0_wp) - y)) < 1.0e-9_wp, 'and right at the end')

        ! the first solution is still there after the solver was reused
        call sol1%eval(3.0_wp, y4)
        call check(maxval(abs(y4 - [cos(3.0_wp), -sin(3.0_wp), sin(3.0_wp), cos(3.0_wp)])) < 1.0e-8_wp, &
                   'a solution kept while the solver integrates something else')

        ! no solution saved
        call s%initialize(neq=2, derivs=oscillator)
        call s%set_tolerance(1.0e-10_wp)
        call s%start(0.0_wp, [1.0_wp, 0.0_wp])
        call s%integrate(1.0_wp, y, istat)
        sol = s%solution()
        call sol%eval(0.5_wp, y, status=istat)
        call check(sol%points() == 0 .and. istat == DIVA_ERROR, 'without save_solution: nothing saved')
    end subroutine test_pieces

    end module test_solution_data

    program test_solution
    !! Tests of the saved solution.
    use test_solution_data

    implicit none

    call test_oscillator()
    call test_pieces()

    if (n_failed > 0) then
        write (error_unit, '(I0,A)') n_failed, ' check(s) FAILED'
        error stop 1
    end if
    write (*, '(A)') 'All saved solution tests PASSED'

    end program test_solution
!*************************************************************************
