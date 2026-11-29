!*************************************************************************
!>
!  Thread safety: many integrations (different problems, tolerances, event
!  functions, and some with errors) run in parallel with OpenMP must give
!  bit-for-bit the results of the same integrations run one at a time.
!
!  Without OpenMP (no `-fopenmp`) the "parallel" loop runs serially and the
!  test is trivially passed; `pixi run test-threads` builds it with OpenMP.

    module test_threads_problems

    use divalib

    implicit none

    type, extends(diva_solver) :: case_solver
        !! each integration has its own parameters
        real(wp) :: mu = 0.0_wp    !! Van der Pol parameter
        integer :: kind = 1        !! 1: two body, 2: Van der Pol
    end type case_solver

    contains

    subroutine derivs(me, t, y, f)
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: f(:)
        real(wp) :: r3
        select type (me)
        class is (case_solver)
            if (me%kind == 1) then
                r3 = sqrt(y(1)**2 + y(3)**2)**3
                f(1) = -y(1) / r3
                f(2) = -y(3) / r3
            else
                f(1) = me%mu * (1.0_wp - y(1)**2) * y(2) - y(1)
            end if
        end select
    end subroutine derivs

    subroutine g(me, t, y, gv)
        class(diva_solver), intent(inout) :: me
        real(wp), intent(in) :: t, y(:)
        real(wp), intent(out) :: gv(:)
        gv(1) = y(1)
    end subroutine g

    subroutine run_case(i, res, nev, msglen)
        !! integration number i
        integer, intent(in) :: i
        real(wp), intent(out) :: res(4)
        integer, intent(out) :: nev, msglen
        type(case_solver) :: s
        integer :: event
        res = 0.0_wp
        nev = 0
        if (mod(i, 2) == 1) then
            s%kind = 1
            call s%initialize(neq=2, order=2, derivs=derivs)
            call s%set_tolerance(10.0_wp**(-6 - mod(i, 7)))
            call s%set_events(g, n_interpolating=1)
            call s%set_messages(print=.false.)
            if (mod(i, 5) == 0) call s%set_step(hmin=0.5_wp)   ! an error
            call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp], tf=8.0_wp)
        else
            s%kind = 2
            s%mu = 0.5_wp + 0.1_wp * i
            call s%initialize(neq=1, order=2, derivs=derivs)
            call s%set_tolerance(1.0e-9_wp)
            call s%set_events(g, n_interpolating=1)
            call s%set_messages(print=.false.)
            call s%start(0.0_wp, [2.0_wp, 0.0_wp], tf=10.0_wp)
        end if
        do
            call s%advance(event)
            if (event == DIVA_EVENT) nev = nev + 1
            if (event == DIVA_FINISHED .or. event == DIVA_ERROR) exit
        end do
        res(1:size(s%y())) = s%y()
        msglen = len(s%message())
    end subroutine run_case

    end module test_threads_problems
!*************************************************************************

    program test_threads

    use test_threads_problems
    use iso_fortran_env, only: error_unit
    !$ use omp_lib

    implicit none

    integer, parameter :: n = 40
    real(wp) :: r1(4, n), r2(4, n)
    integer :: e1(n), e2(n), m1(n), m2(n), i, nthreads

    nthreads = 1
    !$ nthreads = omp_get_max_threads()
    do i = 1, n
        call run_case(i, r1(:, i), e1(i), m1(i))
    end do
    !$omp parallel do schedule(dynamic)
    do i = 1, n
        call run_case(i, r2(:, i), e2(i), m2(i))
    end do
    !$omp end parallel do

    write (*, '(A,I0,A,I0,A)') 'integrations: ', n, ', threads: ', nthreads
    write (*, '(A,I0)') 'with an error (message captured): ', count(m1 > 0)
    if (any(r1 /= r2) .or. any(e1 /= e2) .or. any(m1 /= m2)) then
        write (error_unit, '(A)') 'FAILED: parallel results differ from serial ones'
        error stop 1
    end if
    if (count(m1 > 0) == 0 .or. sum(e1) == 0) then
        write (error_unit, '(A)') 'FAILED: test cases did not exercise errors and events'
        error stop 1
    end if
    write (*, '(A)') 'Thread test PASSED'

    end program test_threads
!*************************************************************************
