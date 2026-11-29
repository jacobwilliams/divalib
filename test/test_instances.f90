!*************************************************************************
!>
!  Tests that separate `diva_class` instances are independent: the results
!  of an integration must be bit-for-bit the same whether it runs alone,
!  interleaved step by step with another integration, or with another
!  complete integration nested inside one of its output calls.
!
!  Also shows extending `diva_class` to carry problem data into the
!  user's derivative routine.

    module test_instances_data
    !! the data and the user routines of [[test_instances]] (a module, so that no
    !! internal procedure is passed as an argument)
    use diva_core
    use iso_fortran_env, only: wp => real64, error_unit

    implicit none

    integer, parameter :: nf = 200, nk = 60, ny = 16, nt = 4
    integer, parameter :: nmax = 2000  !! max number of recorded outputs

    type, extends(diva_class) :: vdp_solver
        !! Van der Pol oscillator, with its parameter in the solver.
        real(wp) :: mu = 0.0_wp
    end type vdp_solver

    type :: problem
        !! Everything for one integration (arrays as required by DIVA).
        real(wp) :: tspecs(nt) = 0.0_wp
        real(wp) :: y(ny) = 0.0_wp
        real(wp) :: f(nf) = 0.0_wp
        integer :: kord(nk) = 0
        integer :: iopt(10) = 0
        integer :: neq = 0
    end type problem

    type :: record
        !! The outputs of one integration.
        integer :: nout = 0                !! number of outputs recorded
        real(wp) :: tout(nmax) = 0.0_wp    !! recorded output t values
        real(wp) :: yout(2, nmax) = 0.0_wp !! recorded y(1), y(2)
    end type record

    integer :: n_failed = 0
    type(problem) :: a1, b1, a2, b2, a3, b3
    type(record), target :: ra1, rb1, ra2, rb2, ra3, rb3
    type(record), pointer :: rec_a => null(), rec_b => null() !! where outputs go
    logical :: nest = .false.  !! run a full integration of B in A's output
    type(vdp_solver) :: sb3

    contains

    subroutine setup_a(p)
        !! circular two body orbit, as two second order equations
        type(problem), intent(out) :: p
        p%neq = 2
        p%y(1:4) = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp]
        p%tspecs = [0.0_wp, 0.1_wp, 0.5_wp, 6.0_wp]
        p%kord(50) = 2
        p%f(100) = 1.0e-10_wp
        p%iopt(1:6) = [16, 50, 100, 17, 2, 0]
    end subroutine setup_a

    subroutine setup_b(p)
        !! Van der Pol oscillator, two first order equations
        type(problem), intent(out) :: p
        p%neq = 2
        p%y(1:2) = [2.0_wp, 0.0_wp]
        p%tspecs = [0.0_wp, 0.01_wp, 0.25_wp, 8.0_wp]
        p%kord(50) = 2
        p%f(100) = 1.0e-9_wp
        p%iopt(1:4) = [16, 50, 100, 0]
    end subroutine setup_b

    subroutine run_alone(p, iprob)
        type(problem), intent(inout) :: p
        integer, intent(in) :: iprob
        type(vdp_solver) :: s
        s%mu = 2.0_wp
        p%kord(1) = 0
        do
            if (iprob == 1) then
                call s%diva(p%tspecs, p%y, p%f, p%kord, p%neq, derivs_a, output_a, &
                            nt, ny, nf, nk, p%iopt)
            else
                call s%diva(p%tspecs, p%y, p%f, p%kord, p%neq, derivs_b, output_b, &
                            nt, ny, nf, nk, p%iopt)
            end if
            if (p%kord(1) >= 1) exit
        end do
    end subroutine run_alone

    subroutine run_interleaved(pa, pb)
        !! Reverse communication (options 13 and 14): the caller evaluates
        !! derivatives and does output; alternate between the two solvers.
        type(problem), intent(inout) :: pa, pb
        type(vdp_solver) :: sa, sb
        logical :: done_a, done_b
        sb%mu = 2.0_wp
        pa%iopt(6:8) = [13, 14, 0]
        pb%iopt(4:6) = [13, 14, 0]
        pa%kord(1) = 0; pb%kord(1) = 0
        call sa%diva(pa%tspecs, pa%y, pa%f, pa%kord, pa%neq, derivs_a, output_a, &
                     nt, ny, nf, nk, pa%iopt)
        call sb%diva(pb%tspecs, pb%y, pb%f, pb%kord, pb%neq, derivs_b, output_b, &
                     nt, ny, nf, nk, pb%iopt)
        done_a = .false.; done_b = .false.
        do while (.not. (done_a .and. done_b))
            if (.not. done_a) call revcom_step(sa, pa, 1, done_a)
            if (.not. done_b) call revcom_step(sb, pb, 2, done_b)
        end do
    end subroutine run_interleaved

    subroutine revcom_step(s, p, iprob, done)
        class(diva_class), intent(inout) :: s
        type(problem), intent(inout) :: p
        integer, intent(in) :: iprob
        logical, intent(out) :: done
        done = .false.
        if (p%kord(2) == 0) then
            if (iprob == 1) then
                call derivs_a(s, p%tspecs, p%y, p%f, p%kord)
            else
                call derivs_b(s, p%tspecs, p%y, p%f, p%kord)
            end if
        else if (p%kord(2) > 0) then
            if (iprob == 1) then
                call record_t(rec_a, p%tspecs, p%y)
            else
                call record_t(rec_b, p%tspecs, p%y)
            end if
        else
            done = p%kord(1) >= 1
            if (done) return
        end if
        if (iprob == 1) then
            call s%divaa(p%tspecs, p%y, p%f, p%kord, derivs_a, output_a)
        else
            call s%divaa(p%tspecs, p%y, p%f, p%kord, derivs_b, output_b)
        end if
    end subroutine revcom_step

    subroutine compare(p, q, msg)
        type(record), intent(in) :: p, q
        character(len=*), intent(in) :: msg
        logical :: ok
        ok = p%nout == q%nout .and. p%nout > 0
        if (ok) ok = all(p%tout(1:p%nout) == q%tout(1:q%nout)) .and. &
                     all(p%yout(:, 1:p%nout) == q%yout(:, 1:q%nout))
        if (ok) then
            write (*, '(A,A)') '  ok:     ', msg
        else
            write (*, '(A,A)') '  FAILED: ', msg
            n_failed = n_failed + 1
        end if
    end subroutine compare

    subroutine derivs_a(me, t, y, f, kord)
        class(diva_class), intent(inout) :: me
        real(wp) :: t(*), y(*), f(*)
        integer :: kord(*)
        real(wp) :: r, tp
        r = y(1)**2 + y(3)**2
        tp = 1.0_wp/(r*sqrt(r))
        f(1) = -y(1)*tp
        f(2) = -y(3)*tp
    end subroutine derivs_a

    subroutine output_a(me, tspecs, y, f, kord)
        class(diva_class), intent(inout) :: me
        real(wp) :: tspecs(*), y(*), f(*)
        integer :: kord(*)
        if (nest .and. rec_a%nout == 5) then
            ! a complete, independent integration in the middle of this one
            call setup_b(b3)
            sb3%mu = 2.0_wp
            b3%kord(1) = 0
            do
                call sb3%diva(b3%tspecs, b3%y, b3%f, b3%kord, b3%neq, derivs_b, &
                              output_b, nt, ny, nf, nk, b3%iopt)
                if (b3%kord(1) >= 1) exit
            end do
        end if
        call record_t(rec_a, tspecs, y)
    end subroutine output_a

    subroutine derivs_b(me, t, y, f, kord)
        class(diva_class), intent(inout) :: me
        real(wp) :: t(*), y(*), f(*)
        integer :: kord(*)
        select type (me)
        class is (vdp_solver)
            f(1) = y(2)
            f(2) = me%mu*(1.0_wp - y(1)**2)*y(2) - y(1)
        class default
            error stop 'derivs_b: unexpected solver type'
        end select
    end subroutine derivs_b

    subroutine output_b(me, tspecs, y, f, kord)
        class(diva_class), intent(inout) :: me
        real(wp) :: tspecs(*), y(*), f(*)
        integer :: kord(*)
        call record_t(rec_b, tspecs, y)
    end subroutine output_b

    subroutine record_t(p, tspecs, y)
        type(record), intent(inout) :: p
        real(wp), intent(in) :: tspecs(*), y(*)
        if (p%nout < nmax) then
            p%nout = p%nout + 1
            p%tout(p%nout) = tspecs(1)
            p%yout(:, p%nout) = y(1:2)
        end if
    end subroutine record_t

    end module test_instances_data

    program test_instances
    use test_instances_data
    use iso_fortran_env, only: wp => real64, error_unit

    implicit none

    ! 1. each problem alone
    rec_a => ra1; rec_b => rb1
    call setup_a(a1); call run_alone(a1, 1)
    call setup_b(b1); call run_alone(b1, 2)
    write (*, '(A,2I5)') 'outputs (alone): ', ra1%nout, rb1%nout

    ! 2. interleaved, one reverse communication call at a time
    rec_a => ra2; rec_b => rb2
    call setup_a(a2); call setup_b(b2)
    call run_interleaved(a2, b2)
    call compare(ra1, ra2, 'A interleaved with B gives the same results as A alone')
    call compare(rb1, rb2, 'B interleaved with A gives the same results as B alone')

    ! 3. B integrated completely inside each output call of A
    rec_a => ra3; rec_b => rb3
    call setup_a(a3)
    nest = .true.
    call run_alone(a3, 1)
    nest = .false.
    call compare(ra1, ra3, 'A with B nested in its output gives the same results')
    call compare(rb1, rb3, 'B nested in the output of A gives the same results as B alone')

    if (n_failed > 0) then
        write (error_unit, '(I0,A)') n_failed, ' check(s) FAILED'
        error stop 1
    end if
    write (*, '(A)') 'All instance tests PASSED'

    end program test_instances
!*************************************************************************
