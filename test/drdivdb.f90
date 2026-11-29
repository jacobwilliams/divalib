!*************************************************************************
!>
!  Sample driver for DIVA --  Set up to solve two second order equations.
!  Tests debug output ([[DIVADB]]).
!
!### History
!  * 2009-11-03 DRDIVDB  Krogh -- Used option 11
!  * 2001-07-16 DRDIVDB  Krogh -- Declared type for paramter TOL.
!  * 2001-05-25 DRDIVDB  Krogh -- Added comma to format.
!  * 1996-06-14 DRDIVDB  Krogh  Small change in output format
!  * 1994-09-12 DRDIVDB  Krogh  Fixed for CHGTYP.
!  * 1993-07-18 DRDIVDB  Krogh  Fixed to get same output in S.P. and D.P.
!  * 1993-05-05 DRDIVDB  Krogh  Adjusted to simplify conversion to C.
!  * 1989-05-04 Fred T. Krogh

    module drdivdb_data
    !! the data and the user routines of [[drdivdb]] (a module, so that no
    !! internal procedure is passed as an argument)
    use diva_core
    use iso_fortran_env, only: wp => real64, error_unit

    implicit none

    type(diva_class) :: solver !! the integrator

    integer, parameter :: ineq  = 2
    integer, parameter :: ifdim = 16*ineq+1
    integer, parameter :: iydim = 4*ineq
    integer, parameter :: ndig  = 10
    real(wp), parameter :: tol = 10.0_wp**(-ndig)

    integer  :: neq, kord(6), iopt(7)
    real(wp) :: tspecs(4)
    real(wp) :: f(ifdim), y(iydim)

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
        if (kord(1) == 1) then
            write (*, '(12X,A//,8X,A,13X,A,11X,A,9X,A)') &
                'RESULTS FOR A SIMPLE 2-BODY PROBLEM', 'T', 'U/V', 'UP/VP', 'UPP/VPP'
        end if
        write (*, '(1P,SP,4E15.6 / 15X, 3E15.6/A)') &
            tspecs(1), y(1), y(2), f(1), y(3), y(4), f(2), ' '
    end subroutine divao

    end module drdivdb_data

    program drdivdb
    use drdivdb_data
    use iso_fortran_env, only: wp => real64, error_unit

    implicit none

    neq         = 2
    tspecs(1:4) = [0.0_wp, 1.0_wp, 6.283185307179586477_wp, 20.0_wp]
    y(1:4)      = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp]

    ! Set option for error control, local absolute error < 1.D-10.
    iopt(1) = 16
    iopt(2) = 6;  kord(6) = 2
    iopt(3) = 3;  f(3) = tol
    ! Group the system to be treated as a single unit, set tolerance value
    ! Set option for second order equations
    iopt(4) = 17
    iopt(5) = 2
    ! Set option to initialize some space to 0, and end of options.
    iopt(6) = 11
    iopt(7) = 0

    ! Do the integration
    kord(1) = 0
    do
        call solver%diva(tspecs, y, f, kord, neq, divaf, divao, 4, iydim, ifdim, 6, iopt)
        if (kord(1) == 1) exit
    end do
    call solver%divadb(44, tspecs, y, f, kord, ' Test of DIVADB')

    if (abs(y(1)-cos(tspecs(1))) > 1.0e-7_wp .or. abs(y(3)-sin(tspecs(1))) > 1.0e-7_wp) then
        write(error_unit,*) 'FAILED'
        error stop 1
    end if
    write(*,'(A)') 'PASSED'

    end program drdivdb
!*************************************************************************
