!*************************************************************************
!>
!  Sample driver for DIVA --  Set up to solve two second order equations.
!
!  The problem is a circular two-body orbit, so the exact solution is
!  u = cos(t), v = sin(t). The test fails if the solution at any output
!  point differs from the exact solution by more than a tolerance.
!
!### History
!  * 2010-06-09 DRDIVA  Krogh Used parameters for all dimenssions.
!  * 2001-05-25 DRDIVA  Krogh Minor change for making .f90 version.
!  * 1996-06-14 DRDIVA  Krogh  Small change in output format
!  * 1994-11-02 DRDIVA  Krogh  Changes to use M77CON
!  * 1994-07-18 DRDIVA  Krogh   Last change.

    module drdiva_data
    !! the data and the user routines of [[drdiva]] (a module, so that no
    !! internal procedure is passed as an argument)
    use diva_core
    use iso_fortran_env, only: wp => real64, error_unit

    implicit none

    type(diva_class) :: solver !! the integrator

    integer, parameter :: ineq  = 2
    integer, parameter :: ifdim = 16*ineq+1
    integer, parameter :: ikdim = 6
    integer, parameter :: itdim = 4
    integer, parameter :: iydim = 4*ineq
    integer, parameter :: ndig = 10
    real(wp), parameter :: tol = 10.0_wp**(-ndig)
    real(wp), parameter :: check_tol = 1.0e-7_wp !! global error allowed

    integer :: neq, kord(ikdim), iopt(6)
    real(wp) :: tspecs(itdim), y(iydim)
    real(wp) :: f(ifdim)
    real(wp) :: max_err
    integer :: n_out

    contains

!*************************************************************************

    !*************************************************************************
        subroutine divaf(me, t, y, f, kord)
            class(diva_class), intent(inout) :: me

        !! Sample derivative subroutine for use with DIVA
        !! This evaluates derivatives for a simple two body problem.

        real(wp) :: t(*)
        real(wp) :: y(*)
        real(wp) :: f(*)
        integer  :: kord(*)

        real(wp) :: tp

        ! Evaluate the derivatives
        tp = y(1)*y(1) + y(3)*y(3)
        tp = 1.0_wp / (tp * sqrt(tp))
        f(1) = -y(1) * tp
        f(2) = -y(3) * tp

        end subroutine divaf
    !*************************************************************************

    !*************************************************************************
        subroutine divao(me, tspecs, y, f, kord)
            class(diva_class), intent(inout) :: me

        !! Sample output subroutine for use with DIVA.
        !! This subroutine gives output for a simple two body problem.

        real(wp) :: tspecs(*)
        real(wp) :: y(*)
        real(wp) :: f(*)
        integer  :: kord(*)

        real(wp) :: t

        ! Do the output
        if (kord(1) == 1) then
           write (*, '(12X,A//,8X,A,13X,A,11X,A,9X,A)') &
                     'RESULTS FOR A SIMPLE 2-BODY PROBLEM',&
                     'T','U/V','UP/VP','UPP/VPP'
        end if
        write (*, '(1P,SP,4E15.6/ 15X,3E15.6/ A)') &
                  tspecs(1), y(1), y(2), f(1), y(3), y(4), f(2), ' '

        ! check against the exact solution
        t = tspecs(1)
        n_out = n_out + 1
        max_err = max(max_err, abs(y(1)-cos(t)), abs(y(2)+sin(t)), &
                               abs(y(3)-sin(t)), abs(y(4)-cos(t)))

        end subroutine divao
    !*************************************************************************

    end module drdiva_data

    program drdiva
    use drdiva_data
    use iso_fortran_env, only: wp => real64, error_unit

    implicit none

    max_err = 0.0_wp
    n_out   = 0

    neq         = 2
    y(1:4)      = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp]
    tspecs(1:4) = [0.0_wp, 1.0_wp, 6.283185307179586477_wp, 20.0_wp]  ! t, h, delt, tfinal

    ! set option for error control, local absolute error < tol.
    iopt(1) = 16
    iopt(2) = 6;    kord(6) = 2
    iopt(3) = 3;    f(3) = tol

    ! group the system to be treated as a single unit, set tolerance value
    ! set option for second order equations
    iopt(4) = 17
    iopt(5) = 2

    ! flag end of options
    iopt(6) = 0

    ! do the integration
    kord(1) = 0
    do
        call solver%diva(tspecs, y, f, kord, neq, divaf, divao, &
                  itdim, iydim, ifdim, ikdim, iopt)
        if (kord(1) == 1) exit
    end do

    write(*,'(A,I0,A,1P,E10.3)') 'output points: ', n_out, '   max error: ', max_err
    if (abs(tspecs(1) - 20.0_wp) > 0.0_wp) then
        write(error_unit,*) 'FAILED: did not reach tfinal: ', tspecs(1)
        error stop 1
    end if
    if (n_out /= 5 .or. max_err > check_tol) then
        write(error_unit,*) 'FAILED'
        error stop 1
    end if
    write(*,'(A)') 'PASSED'

    end program drdiva
!*************************************************************************
