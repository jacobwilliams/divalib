!*************************************************************************
!>
!  Regression tests for bugs found in the original MATH77 version of DIVA.
!
!  All cases integrate a circular two-body orbit, written as two second
!  order equations, so the exact solution is `x = cos(t)`, `y = sin(t)`.
!
!  1. Option 5 with K5 < 0 (blocks of output points described in KORD)
!     looped forever / read past the end of KORD.
!  2. Setting KORD(1) < 0 in DIVAO to get a return to the caller: calling
!     DIVA again never continued the integration.
!  3. Extrapolating G-stops (option 7): the same G-stop was reported
!     forever, and an extrapolating G-stop after an interpolating one
!     produced a spurious interpolating G-stop.
!  4. Option 18 (groups of equations, e.g. variational equations) with a
!     tolerance group that spans the groups: DIVACR used its local EPS from
!     the previous call, which only worked when locals were static.  With
!     automatic (stack) storage the integration hung or gave wrong results.

    module test_regressions_data
    !! the data and the user routines of [[test_regressions]] (a module, so that no
    !! internal procedure is passed as an argument)
    use diva_core
    use iso_fortran_env, only: wp => real64, error_unit

    implicit none

    integer, parameter :: neq = 2
    integer, parameter :: nf = 200, nk = 60, ny = 16, nt = 12
    real(wp), parameter :: pi = acos(-1.0_wp)
    real(wp), parameter :: tol = 1.0e-10_wp

    real(wp) :: tspecs(nt), y(ny), f(nf)
    integer :: kord(nk), iopt(20)
    integer :: n_failed = 0
    integer :: icase
    integer :: nocall
    integer :: istop_at
    integer :: nfound
    integer :: nkord5
    real(wp) :: tfound(20)
    integer :: ifound(20)
    real(wp) :: max_err
    real(wp) :: tout5(20)
    real(wp) :: g6(2), gt6(2), g7(2), gt7(2)

    contains

    subroutine init()
        tspecs = 0.0_wp; y = 0.0_wp; f = 0.0_wp; kord = 0; iopt = 0
        y(1:4) = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp]
        tspecs(1:4) = [0.0_wp, 0.1_wp, 10.0_wp, 6.0_wp]
        nocall = 0; istop_at = -1; nfound = 0; nkord5 = 0; max_err = 0.0_wp
        g6 = 0; gt6 = 0; g7 = 0; gt7 = 0
    end subroutine init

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

    subroutine run(itdim)
        integer, intent(in) :: itdim
        type(diva_class) :: solver  ! a new integrator for each case
        integer :: ncall
        kord(1) = 0
        ncall = 0
        do
            ncall = ncall + 1
            call solver%diva(tspecs, y, f, kord, neq, derivs, output, itdim, ny, nf, nk, iopt)
            if (kord(1) == 1 .or. kord(1) > 1 .or. ncall > 100) exit
        end do
    end subroutine run

    subroutine case_option5_blocks()
        !! Output points in TSPECS(5:7) (interpolated) and TSPECS(8:10)
        !! (integrated to), described by a KORD vector (option 5, K5 < 0).
        integer :: i
        write (*, '(A)') 'Option 5 with K5 < 0:'
        icase = 1
        call init()
        tspecs(5:10) = [0.5_wp, 1.5_wp, 2.5_wp, 3.1_wp, 4.2_wp, 5.9_wp]
        kord(30:36) = [5, 7, 0, 8, 10, 1, 0]
        kord(50) = 2; f(100) = tol
        iopt(1:8) = [16, 50, 100, 17, 2, 5, -30, 0]
        call run(10)
        call check(kord(1) == 1 .and. tspecs(1) == 6.0_wp, 'integration completed')
        call check(nkord5 == 6, 'six KORD(1)=5 outputs')
        call check(all([(tout5(i) == tspecs(4+i), i = 1, 6)]), 'outputs at requested points, in order')
        call check(max_err < 1.0e-7_wp, 'solution accurate at output points')
    end subroutine case_option5_blocks

    subroutine case_user_return()
        !! KORD(1) = -1 set in DIVAO on its third call; the integration must
        !! continue when DIVA is called again.
        write (*, '(A)') 'Return to caller via KORD(1) < 0:'
        icase = 2
        call init()
        istop_at = 3
        kord(50) = 2; f(100) = tol
        iopt(1:6) = [16, 50, 100, 17, 2, 0]
        tspecs(3) = 1.0_wp
        call run(4)
        call check(kord(1) == 1 .and. tspecs(1) == 6.0_wp, 'integration completed after user return')
        call check(nocall == 8, 'all 8 outputs (t = 0, 1, ..., 6 and final) given')
        call check(max_err < 1.0e-7_wp, 'solution accurate at output points')
    end subroutine case_user_return

    subroutine case_extrapolating_gstops()
        !! Interpolating G-stops: g6(1) = y (zeros at pi), g6(2) = x - 0.5
        !! (zeros at pi/3, 5pi/3).  Extrapolating G-stops: g7(1) = t - 2.5,
        !! g7(2) = x + 0.3 (zeros at acos(-0.3), 2pi - acos(-0.3)).
        real(wp) :: texp(6)
        integer :: iexp(6), i
        write (*, '(A)') 'Interpolating + extrapolating G-stops:'
        icase = 3
        call init()
        kord(50) = 2; f(100) = tol
        iopt(1:10) = [16, 50, 100, 17, 2, 7, 2, 6, 2, 0]
        call run(4)
        texp = [pi/3, acos(-0.3_wp), 2.5_wp, pi, 2*pi - acos(-0.3_wp), 5*pi/3]
        iexp = [2, -2, -1, 1, -2, 2]
        call check(kord(1) == 1 .and. tspecs(1) == 6.0_wp, 'integration completed')
        call check(nfound == 6, 'exactly six G-stops found')
        if (nfound == 6) then
            call check(all(ifound(1:6) == iexp), 'G-stops found in the right order')
            call check(maxval(abs(tfound(1:6) - texp)) < 1.0e-8_wp, 'G-stops located accurately')
        end if
        do i = 1, nfound
            write (*, '(A,I3,A,F14.10)') '          nstop=', ifound(i), '  t=', tfound(i)
        end do
    end subroutine case_extrapolating_gstops

    subroutine case_equation_groups()
        !! x'' = -x/r^3, y'' = -y/r^3 as two groups of one equation each
        !! (option 18), with one absolute tolerance for both.
        write (*, '(A)') 'Option 18 groups with one tolerance group:'
        icase = 4
        call init()
        kord(45:46) = [1, 2]
        kord(50) = 2; f(100) = tol
        iopt(1:8) = [16, 50, 100, 17, 2, 18, 45, 0]
        call run(4)
        call check(kord(1) == 1 .and. tspecs(1) == 6.0_wp, 'integration completed')
        call check(max_err < 1.0e-7_wp, 'solution accurate at output points')
    end subroutine case_equation_groups

    subroutine derivs(me, t, y, f, kord)
        class(diva_class), intent(inout) :: me
        real(wp) :: t(*), y(*), f(*)
        integer :: kord(*)
        real(wp) :: r, tp
        integer :: iflag, nstop
        if (icase == 3) then
            do
                g7(1) = t(1) - 2.5_wp
                g7(2) = y(1) + 0.3_wp
                call me%divag(t, y, f, kord, iflag, nstop, g7, gt7)
                if (iflag /= 4) exit
            end do
            if (iflag > 2) return
        end if
        r = y(1)**2 + y(3)**2
        tp = 1.0_wp/(r*sqrt(r))
        f(1) = -y(1)*tp
        f(2) = -y(3)*tp
    end subroutine derivs

    subroutine output(me, tspecs, y, f, kord)
        class(diva_class), intent(inout) :: me
        real(wp) :: tspecs(*), y(*), f(*)
        integer :: kord(*)
        integer :: iflag, nstop
        real(wp) :: t
        nocall = nocall + 1
        if (kord(1) == 6 .or. kord(1) == 7) then
            do
                g6(1) = y(3)
                g6(2) = y(1) - 0.5_wp
                call me%divag(tspecs, y, f, kord, iflag, nstop, g6, gt6)
                if (iflag == 1 .or. iflag == 3 .or. iflag == 8) return
                if (iflag /= 4) exit
            end do
            if (iflag >= 5 .and. nfound < size(tfound)) then
                nfound = nfound + 1
                tfound(nfound) = tspecs(1)
                ifound(nfound) = nstop
            end if
        end if
        if (kord(1) == 5 .and. nkord5 < size(tout5)) then
            nkord5 = nkord5 + 1
            tout5(nkord5) = tspecs(1)
        end if
        t = tspecs(1)
        max_err = max(max_err, abs(y(1) - cos(t)), abs(y(3) - sin(t)))
        if (nocall == istop_at) kord(1) = -1
    end subroutine output

    end module test_regressions_data

    program test_regressions
    use test_regressions_data
    use iso_fortran_env, only: wp => real64, error_unit

    implicit none

    call case_option5_blocks()
    call case_user_return()
    call case_extrapolating_gstops()
    call case_equation_groups()

    if (n_failed > 0) then
        write (error_unit, '(I0,A)') n_failed, ' check(s) FAILED'
        error stop 1
    end if
    write (*, '(A)') 'All regression tests PASSED'

    end program test_regressions
!*************************************************************************
