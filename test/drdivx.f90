!*************************************************************************
!>
!  Sample driver for DIVA --  Set up to solve two second order equations.
!  Test [[DIVAG]], [[DIVADB]], and [[DIVACO]].
!
!  A G-stop is placed on `v = y(3)`, whose zeros are at multiples of pi.
!
!### History
!  * 2009-11-03 DRDIVX  Krogh -- Used option 11
!  * 2006-04-10 DRDIVX  Krogh -- * dim for Y and F in divao.
!  * 2001-07-16 DRDIVX  Krogh -- Declared type for parameter TOL.
!  * 2001-05-25 DRDIVX  Krogh Minor change for making .f90 version.
!  * 1996-06-14 DRDIVX  Krogh   Small change in output format
!  * 1994-09-12 DRDIVX  Krogh   Fixed for CHGTYP.
!  * 1994-08-19 DRDIVX  Krogh   Specified no. of digits in the output.
!  * 1993-05-05 DRDIVX  Krogh   Adjusted to simplify conversion to C.
!  * 1992-03-10 DRDIVX Fred T. Krogh

    program drdivx

    use diva_module
    use messages_module, only: dmess
    use iso_fortran_env, only: wp => real64, error_unit

    implicit none

    type(diva_class) :: solver !! the integrator

    integer, parameter :: ineq  = 2
    integer, parameter :: ifdim = 16*ineq+1
    integer, parameter :: iydim = 4*ineq
    integer, parameter :: ndig  = 10
    real(wp), parameter :: tol = 10.0_wp**(-ndig)
    real(wp), parameter :: pi = acos(-1.0_wp)

    ! Parameters for setting up message processor to specify no. of digits.
    integer, parameter :: meddig = 12, meret = 51

    integer  :: neq, kord(6), iopt(12)
    integer  :: id(5)
    real(wp) :: tspecs(4)
    real(wp) :: f(ifdim), y(iydim)
    real(wp) :: rd(3)
    integer  :: mact(3)
    character(len=2) :: mdummy(1)
    real(wp) :: g6(1), gt6(1)
    integer  :: n_gstop
    logical  :: gstop_ok

    n_gstop  = 0
    gstop_ok = .true.

    mact   = [meddig, 7, meret]
    mdummy = '  '

    neq         = 2
    tspecs(1:4) = [0.0_wp, 1.0_wp, 100.0_wp, 4.0_wp]
    y(1:4)      = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp]

    ! Set option for error control, local absolute error < 1.D-10.
    iopt(1) = 16
    iopt(2) = 6;  kord(6) = 2
    iopt(3) = 3;  f(3) = tol
    ! Group the system to be treated as a single unit, set tolerance value
    ! Set option for second order equations
    iopt(4) = 17
    iopt(5) = 2
    ! Set option for a G-Stop
    iopt(6) = 6
    iopt(7) = 1
    ! Get diagnostic output for 5 steps to test MESS
    iopt(8)  = 10
    iopt(9)  = 5
    iopt(10) = 0
    ! Set option to initialize some space to 0, and end of options.
    iopt(11) = 11
    iopt(12) = 0

    ! Specify number of digits in the output.
    call dmess(mact, mdummy, mact, f)

    ! Do the integration
    kord(1) = 0
    do
        call solver%diva(tspecs, y, f, kord, neq, divaf, divao, 4, iydim, ifdim, 6, iopt)
        if (kord(1) == 1) exit
    end do
    call solver%divadb(45, tspecs, y, f, kord, '0Sample of DIVA Debug')
    call solver%divaco(id, rd)
    write(*,'(A,I1,A,I4,A,I2,A,1P,E14.7)') &
        ' KEMAX=', id(1), '  KSTEP=', id(2), '  NUMDT=', id(3), '  EMAX=', rd(1)

    ! the G-stop at t = pi should have been found exactly once in [0,4]
    if (n_gstop /= 1 .or. .not. gstop_ok) then
        write(error_unit,*) 'FAILED: G-stop check. n_gstop=', n_gstop
        error stop 1
    end if
    write(*,'(A)') 'PASSED'

    contains

    subroutine divaf(me, t, y, f, kord)
        !! Sample derivative subroutine for use with DIVA
        !! This evaluates derivatives for a simple two body problem.
        class(diva_class), intent(inout) :: me
        real(wp) :: t(*), y(*), f(*)
        integer  :: kord(*)
        real(wp) :: tp
        tp = y(1)*y(1) + y(3)*y(3)
        tp = 1.0_wp / (tp * sqrt(tp))
        f(1) = -y(1) * tp
        f(2) = -y(3) * tp
    end subroutine divaf

    subroutine divao(me, tspecs, y, f, kord)
        !! Sample output subroutine for use with DIVA.
        !! This subroutine gives output for a simple two body problem.
        class(diva_class), intent(inout) :: me
        real(wp) :: tspecs(*), y(*), f(*)
        integer  :: kord(*)
        integer  :: iflag, nstop

        iflag = 0
        if (kord(1) == 1) then
            write (*, '(12X,A//,5X,A,10X,A,11X,A,9X,A)') &
                'RESULTS FOR A SIMPLE 2-BODY PROBLEM', 'T/IFLAG', 'U/V', 'UP/VP', 'UPP/VPP'
        end if
        if (kord(1) == 6) then
            do
                g6(1) = y(3)
                call me%divag(tspecs, y, f, kord, iflag, nstop, g6, gt6)
                if (iflag == 1 .or. iflag == 3) return
                if (iflag /= 4) exit
            end do
            if (iflag == 5) then  ! G-stop found
                n_gstop = n_gstop + 1
                if (abs(tspecs(1) - pi) > 1.0e-8_wp) gstop_ok = .false.
            end if
        end if
        write (*, '(1P,SP,4E15.6 / 8X,I3, 4X, 3E15.6/A)') &
            tspecs(1), y(1), y(2), f(1), iflag, y(3), y(4), f(2), ' '
    end subroutine divao

    end program drdivx
!*************************************************************************
