!*************************************************************************
!>
!  Tests of the zero finder DZERO (`dzero_module`): zeros found to the
!  requested tolerance, the special results (tolerance not met,
!  discontinuity, no sign change, called again), the diagnostic print and
!  the message options.

    module test_dzero_data
    !! the functions and checks of [[test_dzero]]
    use dzero_module
    use iso_fortran_env, only: wp => real64, error_unit

    implicit none

    integer :: n_failed = 0  !! number of failed checks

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

    real(wp) function fun(k, x) result(f)
        !! the test functions
        integer, intent(in) :: k   !! which function
        real(wp), intent(in) :: x  !! the argument
        select case (k)
        case (1);  f = x**3 - 2.0_wp*x - 5.0_wp            ! simple root
        case (2);  f = exp(x) - 2.0_wp
        case (3);  f = (x - 1.0_wp)**3                     ! triple root
        case (4);  f = sign(1.0_wp, x - 0.37_wp)           ! jump discontinuity
        case (5);  f = x**2 + 1.0_wp                       ! no zero
        case (6);  f = cos(x)
        case (7);  f = x - 0.5_wp                          ! zero at an end point
        case (8);  f = (x - 0.3_wp)**9                     ! very flat
        case (9);  f = atan(50.0_wp*(x - 0.7_wp))          ! steep
        case (10); f = log(x + 1.0_wp) - 3.0_wp            ! wide interval
        case (11); f = x**20 - 0.5_wp                      ! very asymmetric
        case (12); f = real(nint(x*64.0_wp), wp)/64.0_wp - 0.3_wp ! staircase
        case (13); f = x - 0.5_wp + 1.0e-9_wp*sin(1.0e9_wp*x)     ! noisy
        case (14); f = exp(30.0_wp*x) - 2.0_wp             ! steep exponential
        case (15); f = x**200 - 0.5_wp                     ! extremely steep
        case (16); f = max(0.0_wp, x - 0.6_wp) - max(0.0_wp, 0.4_wp - x) ! zero on [.4,.6]
        case (17); f = x - 1.0e6_wp - 0.3_wp               ! zero at 1e6 + 0.3
        case default; f = 0.0_wp
        end select
    end function fun

    subroutine search(zs, k, xa, xb, tol, x, mode, nf)
        !! find a zero of function `k` in [`xa`, `xb`]
        type(dzero_state), intent(inout) :: zs !! the zero finder
        integer, intent(in) :: k               !! which function
        real(wp), intent(in) :: xa, xb         !! the interval
        real(wp), intent(in) :: tol            !! the tolerance for DZERO
        real(wp), intent(out) :: x             !! the zero (x1 at the end)
        integer, intent(out) :: mode           !! the final mode of DZERO
        integer, intent(out) :: nf             !! number of function evaluations
        real(wp) :: x1, f1, x2, f2
        x1 = xa; x2 = xb
        f1 = fun(k, x1); f2 = fun(k, x2)
        mode = 0
        nf = 2
        do
            call dzero(zs, x1, f1, x2, f2, mode, tol)
            if (mode /= 1 .or. nf > 500) exit
            f1 = fun(k, x1)
            nf = nf + 1
        end do
        x = x1
    end subroutine search

    subroutine test_zeros()
        !! zeros that DZERO finds, for each kind of tolerance
        type(dzero_state) :: zs
        real(wp), parameter :: tols(4) = [1.0e-8_wp, 1.0e-14_wp, 0.0_wp, -1.0e-10_wp]
        !> functions with one zero in the interval
        integer, parameter :: ks(11) = [1, 2, 3, 6, 7, 8, 9, 10, 11, 14, 15]
        real(wp) :: xa(11), xb(11), root(11)
        real(wp) :: x, tol, err
        integer :: i, it, mode, nf
        logical :: ok
        character(len=80) :: what
        write (*, '(A)') 'zeros:'
        xa = [2.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
        xb = [3.0_wp, 1.0_wp, 3.0_wp, 2.0_wp, 0.5_wp, 1.0_wp, 1.0_wp, 1.0e3_wp, 1.0_wp, 1.0_wp, 1.0_wp]
        root = [2.0945514815423265_wp, log(2.0_wp), 1.0_wp, acos(-1.0_wp)/2, 0.5_wp, 0.3_wp, &
                0.7_wp, exp(3.0_wp) - 1.0_wp, 0.5_wp**(1.0_wp/20), log(2.0_wp)/30, &
                0.5_wp**(1.0_wp/200)]
        call zs%set_message_options(print=.false.)
        do i = 1, size(ks)
            do it = 1, size(tols)
                tol = tols(it)
                call search(zs, ks(i), xa(i), xb(i), tol, x, mode, nf)
                err = abs(x - root(i))
                if (tol > 0.0_wp) then
                    ! within the tolerance
                    ok = mode == 2 .and. err <= 2*tol
                else if (tol == 0.0_wp) then
                    ! as accurately as possible
                    ok = mode == 2 .and. err <= 1.0e-12_wp * max(1.0_wp, abs(root(i))) + &
                         merge(1.0e-3_wp, 0.0_wp, ks(i) == 3 .or. ks(i) == 8)
                else
                    ! until |f| <= |tol|
                    ok = mode == 2 .and. abs(fun(ks(i), x)) <= abs(tol)
                end if
                write (what, '(A,I0,A,ES8.1,A,I0,A)') 'function ', ks(i), ', tol ', tol, ': zero found (', nf, &
                                                      ' evaluations)'
                call check(ok, trim(what))
            end do
        end do
    end subroutine test_zeros

    subroutine test_special()
        !! the results other than convergence, and the messages
        type(dzero_state) :: zs
        real(wp) :: x, x1, f1, x2, f2
        integer :: mode, nf, u
        character(len=200) :: line
        write (*, '(A)') 'special results:'
        call zs%set_message_options(print=.false.)
        call check(zs%last_message() == '', 'no message at first')

        ! a jump: no zero
        call search(zs, 4, 0.0_wp, 1.0_wp, 1.0e-10_wp, x, mode, nf)
        call check(mode == 4 .and. abs(x - 0.37_wp) < 1.0e-8_wp, 'discontinuity found at x = 0.37')
        call check(index(zs%last_message(), 'discontinuity') > 0, 'with a message')
        call check(.not. zs%fatal_error(), 'which is not fatal')

        ! no sign change
        call search(zs, 5, -1.0_wp, 2.0_wp, 1.0e-8_wp, x, mode, nf)
        call check(mode == 5, 'no sign change: mode 5')
        call check(index(zs%last_message(), 'sign change') > 0, 'with a message')

        ! a zero on an interval, with noise: the tolerance can't be met
        call search(zs, 13, 0.0_wp, 1.0_wp, 1.0e-14_wp, x, mode, nf)
        call check((mode == 2 .or. mode == 3) .and. abs(x - 0.5_wp) < 1.0e-8_wp, 'noisy function: zero near 0.5')
        call search(zs, 12, 0.0_wp, 1.0_wp, 0.0_wp, x, mode, nf)
        call check(mode >= 2 .and. mode <= 4 .and. abs(x - 0.3_wp) < 1.0_wp/64, 'staircase: x within a step of 0.3')
        call search(zs, 16, 0.0_wp, 1.0_wp, 1.0e-10_wp, x, mode, nf)
        call check(mode == 2 .and. x >= 0.4_wp - 1.0e-10_wp .and. x <= 0.6_wp + 1.0e-10_wp, &
                   'zero on an interval: x in [0.4, 0.6]')

        ! a tolerance below the spacing of the numbers near the zero
        call search(zs, 17, 1.0e6_wp, 1.0e6_wp + 1.0_wp, 1.0e-14_wp, x, mode, nf)
        call check(mode == 3 .and. abs(x - 1.0e6_wp - 0.3_wp) < 1.0e-9_wp, &
                   'tolerance 1e-14 at x = 1e6: mode 3, with the best bound')
        call check(index(zs%last_message(), 'best bound') > 0, 'with a message')

        ! a zero outside the interval: DZERO looks beyond it
        call search(zs, 7, 1.0_wp, 2.0_wp, 1.0e-10_wp, x, mode, nf)
        call check(mode == 2 .and. abs(x - 0.5_wp) < 1.0e-9_wp, &
                   'zero outside the interval: found (an iterate is exactly the zero)')

        ! called again after convergence: a fatal error (mode 6)
        x1 = 0.0_wp; x2 = 1.0_wp
        f1 = fun(7, x1); f2 = fun(7, x2)
        mode = 0
        do
            call dzero(zs, x1, f1, x2, f2, mode, 1.0e-8_wp)
            if (mode /= 1) exit
            f1 = fun(7, x1)
        end do
        call check(mode == 2, 'converged')
        call dzero(zs, x1, f1, x2, f2, mode, 1.0e-8_wp)
        call check(mode == 6, 'called again: mode 6')
        call check(zs%fatal_error(), 'a fatal error')
        call check(index(zs%last_message(), 'fatal') > 0, 'with a message')

        ! the diagnostic print (MODE < 0) and messages to a unit
        open (newunit=u, status='scratch', action='readwrite')
        call zs%set_message_options(print=.true., unit=u)
        mode = -3
        call dzero(zs, x1, f1, x2, f2, mode, 1.0e-8_wp)   ! print the next 3 calls
        call search(zs, 1, 2.0_wp, 3.0_wp, 1.0e-8_wp, x, mode, nf)
        call search(zs, 5, -1.0_wp, 2.0_wp, 1.0e-8_wp, x, mode, nf)
        rewind (u)
        nf = 0
        mode = 0
        do
            read (u, '(A)', end=10) line
            if (index(line, 'DZERO:') == 1) nf = nf + 1
            if (index(line, 'sign change') > 0) mode = 5
        end do
10      close (u)
        call check(nf >= 3, 'diagnostic print of the iterations')
        call check(mode == 5, 'messages written to the unit')
    end subroutine test_special

    end module test_dzero_data

    program test_dzero
    !! Tests of DZERO.
    use test_dzero_data

    implicit none

    call test_zeros()
    call test_special()

    if (n_failed > 0) then
        write (error_unit, '(I0,A)') n_failed, ' check(s) FAILED'
        error stop 1
    end if
    write (*, '(A)') 'All DZERO tests PASSED'

    end program test_dzero
!*************************************************************************
