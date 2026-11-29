!*************************************************************************
!>
!  Tests of the checks and the less common paths of the engine,
!  `diva_core`, called directly (with the MATH77 calling sequence): the
!  errors in the options and in the storage, the errors and warnings
!  during the integration, and the option list editing of DIVAOP.  Each
!  case checks the value DIVA returns in `KORD(1)` and the text of its
!  message.  (The compatibility harness in `compat/` runs the same kinds of
!  cases, but compares only the results with the original code, not the
!  messages.)

    module test_engine_data
    !! the cases and user routines of [[test_engine]]
    use diva_core
    use iso_fortran_env, only: wp => real64, error_unit

    implicit none

    integer, parameter :: nf = 400, nk = 60, nt = 20, ny = 64  !! array sizes

    integer :: n_failed = 0           !! number of failed checks
    integer :: icase = 0              !! the current case
    integer :: nocall = 0             !! calls of the output routine
    real(wp) :: tspecs(nt), y(ny), f(nf)
    integer :: kord(nk), iopt(40)
    integer :: neq, itdim, idf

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

    subroutine derivs(me, ts, yy, ff, kk)
        !! the two-body problem, first order: y = [x, y, x', y'], a circular orbit
        class(diva_class), intent(inout) :: me !! the solver
        real(wp) :: ts(*)  !! TSPECS
        real(wp) :: yy(*)  !! the solution
        real(wp) :: ff(*)  !! the derivatives
        integer :: kk(*)   !! KORD
        real(wp) :: r3, tq(2), yq(ny), fq(nf)
        r3 = sqrt(yy(1)**2 + yy(2)**2)**3
        ff(1:4) = [yy(3), yy(4), -yy(1)/r3, -yy(2)/r3]
        if (icase == 15 .and. ts(1) > 0.5_wp) then
            ! interpolation is not allowed while derivatives are computed
            tq = [ts(1), 0.0_wp]
            yq = yy(1:ny); fq = ff(1:nf)
            call me%divain(tq, yq, fq, kk)
        end if
    end subroutine derivs

    subroutine output(me, ts, yy, ff, kk)
        !! the output routine: changes for some cases
        class(diva_class), intent(inout) :: me !! the solver
        real(wp) :: ts(*)  !! TSPECS
        real(wp) :: yy(*)  !! the solution
        real(wp) :: ff(*)  !! the derivatives
        integer :: kk(*)   !! KORD
        real(wp) :: tq(2), yq(ny), fq(nf)
        nocall = nocall + 1
        if (icase == 16 .and. nocall == 3) then
            ! far outside the last step: a warning
            tq = [ts(1) + 100.0_wp, 0.0_wp]
            yq = yy(1:ny); fq = ff(1:nf)
            call me%divain(tq, yq, fq, kk)
        end if
        if (icase == 24 .and. nocall == 4) then
            ! a weak discontinuity (after the starting phase), in f only
            kk(1) = 0
            kk(2) = 2
        end if
        if (icase == 25 .and. nocall == 4) then
            ! a weak discontinuity, also in y: no jump (all zero)
            kk(1) = 0
            kk(2) = 3
            yy(1:4) = 0.0_wp
        end if
    end subroutine output

    subroutine setup(ic)
        !! the arrays for case `ic`: the circular two-body orbit to t = 6 with
        !! absolute error 1e-9, then the changes for the case
        integer, intent(in) :: ic !! the case
        icase = ic
        nocall = 0
        tspecs = 0; y = 0; f = 0; kord = 0; iopt = 0
        neq = 4; itdim = 4; idf = nf
        tspecs(1:4) = [0.0_wp, 0.1_wp, 1.0_wp, 6.0_wp]
        y(1:4) = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp]
        kord(50) = 4
        f(300) = 1.0e-9_wp
        iopt(1:4) = [16, 50, 300, 0]
        select case (ic)
        ! ---- errors in the setup
        case (1);  neq = 0                                      ! no equations
        case (2);  iopt(1:3) = [6, 1, 0]                        ! no option 16
        case (3);  kord(50:51) = [0, 4]; f(300:301) = 1.0e-9_wp ! no error check, F /= -1
        case (4);  kord(50:51) = [-6, 4]; f(301) = 1.0_wp       ! relative code < -5
        case (5);  kord(50:51) = [3, 2]; f(301) = 1.0e-9_wp     ! groups out of order
        case (6);  iopt(4:6) = [99, 0, 0]                       ! no option 99
        case (7);  iopt(4:6) = [17, 3, 0]                       ! order 3
        case (8);  kord(40:43) = [1, 3, 1, 1]; iopt(4:6) = [17, -40, 0] ! an order 3
        case (9);  kord(45:46) = [3, 2]; iopt(4:6) = [19, 45, 0] ! option 19 out of order
        case (10); kord(45:46) = [-31, 4]; iopt(4:6) = [19, 45, 0] ! option 19 code < -30
        case (11); kord(45) = 5; iopt(4:6) = [18, 45, 0]        ! option 18 group > neq
        case (12); kord(40:41) = [3, 2]; iopt(4:7) = [10, 6, 40, 0] ! option 10 out of order
        case (13); iopt(4:6) = [5, 3, 0]                        ! option 5 with K5 < 5
        case (14); itdim = 10                                   ! option 5 blocks: bad type
            tspecs(5:7) = [0.5_wp, 1.5_wp, 2.5_wp]; tspecs(3) = 10.0_wp
            kord(30:33) = [5, 7, 2, 0]; iopt(4:6) = [5, -30, 0]
        case (17); itdim = 10                                   ! option 5 blocks out of order
            tspecs(5:8) = [0.5_wp, 1.5_wp, 2.5_wp, 3.5_wp]; tspecs(3) = 10.0_wp
            kord(30:36) = [5, 7, 0, 6, 8, 0, 0]; iopt(4:6) = [5, -30, 0]
        case (18); idf = 30; iopt(1:4) = [16, 50, 20, 0]; f(20) = 1.0e-9_wp ! F too small
        case (19); iopt(1:6) = [4, 0, 16, 50, 300, 0]           ! option 4 with K4 = 0
        case (20); iopt(1:6) = [7, -1, 16, 50, 300, 0]          ! option 7 with K7 = -1
        case (21); iopt(1:6) = [6, 600, 16, 50, 300, 0]         ! option 6 with K6 > 500
        case (22); iopt(4:6) = [5, 6, 0]                        ! TSPECS too small for option 5
        ! ---- errors during the integration
        case (15)                                               ! DIVAIN in DIVAF
        case (16)                                               ! DIVAIN extrapolating far
        case (23); f(300) = 0.0_wp                              ! zero tolerance
        case (26); f(320:323) = [0.0_wp, 0.0_wp, 0.05_wp, 0.0_wp] ! step < HMIN
            f(300) = 1.0e-12_wp; iopt(4:6) = [12, 320, 0]
        case (27); tspecs(1:4) = [1.0e17_wp, 1.0e-3_wp, 64.0_wp, 1.0e17_wp + 64.0_wp] ! t + h = t
            y(1:4) = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp]
        case (28); f(320:323) = [1.5_wp, 0.6_wp, 1.0_wp, 0.5_wp] ! HMIN > HMAX: a warning
            iopt(1:6) = [12, 320, 16, 50, 300, 0]
        ! ---- weak discontinuities, and the option list editing of DIVAOP
        case (24, 25)
        case (29); iopt(1:9) = [6, 2, -6, 0, 16, 50, 300, 8, 0] ! -6: option 6 to nominal
        case (30); iopt(1:9) = [6, -1, 8, -2, 16, 50, 300, 0, 0] ! -2: all to nominal
        case (31); f(320:323) = [1.5_wp, 0.6_wp, 1.0e-6_wp, 0.2_wp] ! -12: option 12 to nominal
            iopt(1:8) = [12, 320, -12, 0, 16, 50, 300, 0]
        case (32); iopt(1:7) = [16, 50, 300, -1111, 6, 1, 0]   ! -1111: negate the values
        case (33); f(310) = 2.7_wp; iopt(1:7) = [2, 2, 310, 16, 50, 300, 0] ! special output point
        case (34); f(310) = 2.7_wp; iopt(1:7) = [2, 3, 310, 16, 50, 300, 0] ! (types 2 and 3)
        end select
    end subroutine setup

    subroutine run(solver, k1, msg)
        !! run the current case; return `KORD(1)` and the last message
        type(diva_class), intent(inout) :: solver   !! the solver
        integer, intent(out) :: k1                  !! KORD(1) at the end
        character(len=:), allocatable, intent(out) :: msg !! the last message
        integer :: ncall
        call solver%set_message_options(print=.false.)
        kord(1) = 0
        ncall = 0
        do
            ncall = ncall + 1
            call solver%diva(tspecs, y, f, kord, neq, derivs, output, itdim, ny, idf, nk, iopt)
            if (kord(1) == 1 .or. kord(1) > 1 .or. ncall > 50) exit
        end do
        k1 = kord(1)
        msg = solver%last_message()
    end subroutine run

    subroutine error_case(ic, k1_want, text, what)
        !! case `ic` must end with `KORD(1) = k1_want` and a message with `text`
        integer, intent(in) :: ic                !! the case
        integer, intent(in) :: k1_want           !! the expected KORD(1)
        character(len=*), intent(in) :: text     !! part of the expected message
        character(len=*), intent(in) :: what     !! description
        type(diva_class) :: solver
        integer :: k1
        character(len=:), allocatable :: msg
        call setup(ic)
        call run(solver, k1, msg)
        call check(k1 == k1_want .and. index(msg, text) > 0, what)
        if (k1 /= k1_want .or. index(msg, text) == 0) &
            write (*, '(A,I0,A,A)') '          KORD(1) = ', k1, ', message: ', msg
    end subroutine error_case

    logical function on_orbit(t)
        !! the solution is on the circular orbit at `t`
        real(wp), intent(in) :: t  !! where
        on_orbit = maxval(abs(y(1:4) - [cos(t), sin(t), -sin(t), cos(t)])) < 1.0e-6_wp
    end function on_orbit

    subroutine good_case(ic, what)
        !! case `ic` must reach the final point with the right solution
        integer, intent(in) :: ic             !! the case
        character(len=*), intent(in) :: what  !! description
        type(diva_class) :: solver
        integer :: k1
        character(len=:), allocatable :: msg
        call setup(ic)
        call run(solver, k1, msg)
        call check(k1 == 1 .and. on_orbit(tspecs(1)), what)
        if (.not. (k1 == 1 .and. on_orbit(tspecs(1)))) &
            write (*, '(A,I0,A,ES12.4,A,A)') '          KORD(1) = ', k1, ', t = ', tspecs(1), ', message: ', msg
    end subroutine good_case

    subroutine message_ends(ic, text, what)
        !! the message of case `ic` must end with `text`
        integer, intent(in) :: ic                !! the case
        character(len=*), intent(in) :: text     !! the expected end of the message
        character(len=*), intent(in) :: what     !! description
        type(diva_class) :: solver
        integer :: k1, n
        character(len=:), allocatable :: msg
        call setup(ic)
        call run(solver, k1, msg)
        n = len(msg) - len(text) + 1
        call check(n >= 1 .and. msg(max(n, 1):) == text, what)
    end subroutine message_ends

    subroutine called_again(ic, what)
        !! after the error of case `ic`, calling DIVA again is an error
        integer, intent(in) :: ic             !! the case
        character(len=*), intent(in) :: what  !! description
        type(diva_class) :: solver
        integer :: k1
        character(len=:), allocatable :: msg
        call setup(ic)
        call run(solver, k1, msg)
        call solver%diva(tspecs, y, f, kord, neq, derivs, output, itdim, ny, idf, nk, iopt)
        call check(kord(1) == 23 .and. index(solver%last_message(), 'previously reported error') > 0, &
                   what // ': DIVA called again')
        call solver%divaa(tspecs, y, f, kord, derivs, output)
        call check(kord(1) == 23 .and. index(solver%last_message(), 'previously reported error') > 0, &
                   what // ': DIVAA called again')
    end subroutine called_again

    subroutine missing_routines()
        !! DIVAF and DIVAO are optional: needed only without reverse communication
        type(diva_class) :: solver
        integer :: n
        write (*, '(A)') 'the user routines are optional with reverse communication:'
        call setup(0)
        call solver%set_message_options(print=.false.)
        call solver%diva(tspecs, y, f, kord, neq, divao=output, idimt=itdim, idimy=ny, &
                         idimf=idf, idimk=nk, iopt=iopt)
        call check(kord(1) == 24 .and. index(solver%last_message(), 'DIVAF') > 0, &
                   'no DIVAF and no option 13: an error')
        call setup(0)
        call solver%diva(tspecs, y, f, kord, neq, derivs, idimt=itdim, idimy=ny, &
                         idimf=idf, idimk=nk, iopt=iopt)
        call check(kord(1) == 24 .and. index(solver%last_message(), 'DIVAO') > 0, &
                   'no DIVAO and no option 14: an error')
        ! options 13 and 14, and neither routine: reverse communication
        call setup(0)
        iopt(1:6) = [16, 50, 300, 13, 14, 0]
        call solver%diva(tspecs, y, f, kord, neq, idimt=itdim, idimy=ny, idimf=idf, &
                         idimk=nk, iopt=iopt)
        do n = 1, 100000
            if (kord(2) == 0) then
                call derivs(solver, tspecs, y, f, kord)     ! derivatives wanted
            else if (kord(2) < 0 .and. kord(1) /= 0) then
                exit                                        ! finished (1), or an error
            end if                                          ! (kord(2) > 0: output, none here)
            call solver%divaa(tspecs, y, f, kord)
        end do
        call check(kord(1) == 1 .and. on_orbit(tspecs(1)), &
                   'options 13 and 14 without the routines: the integration is right')
    end subroutine missing_routines

    subroutine fatal_interpolation()
        !! interpolation (DIVAIN) while the derivatives are computed: a fatal
        !! error in DIVAIN, which does nothing; the integration goes on
        type(diva_class) :: solver
        integer :: k1
        character(len=:), allocatable :: msg
        call setup(15)
        call run(solver, k1, msg)
        call check(index(msg, 'not allowed now') > 0 .and. solver%fatal_error(), &
                   'interpolation while computing derivatives: a fatal error')
        call check(k1 == 1 .and. on_orbit(tspecs(1)), 'the integration is not affected')
    end subroutine fatal_interpolation

    end module test_engine_data

    program test_engine
    !! Tests of the checks and the less common paths of `diva_core`.
    use test_engine_data

    implicit none

    write (*, '(A)') 'errors in the setup:'
    call error_case(1, 24, 'number of equations', 'no equations')
    call error_case(2, 24, 'option 16', 'no error control (option 16)')
    call error_case(3, 24, 'must be -1', 'no error check, but F is not -1')
    call error_case(4, 24, 'error control', 'relative error code < -5')
    call error_case(5, 24, 'error control', 'tolerance groups out of order')
    call error_case(6, 24, 'IOPT specifications', 'unknown option 99')
    call error_case(7, 24, 'order', 'equation order 3 (option 17)')
    call error_case(8, 24, 'order of a differential equation', 'an equation order 3 in KORD')
    call error_case(9, 24, 'integration order control', 'option 19 groups out of order')
    call error_case(10, 24, 'integration order control', 'option 19 code < -30')
    call error_case(11, 24, 'variational equations', 'option 18 group past the last equation')
    call error_case(12, 24, 'diagnostic print', 'option 10 equations out of order')
    call error_case(13, 24, 'option 5 argument', 'option 5 with K5 < 5')
    call error_case(14, 24, 'output type', 'option 5 block with a bad output type')
    call error_case(17, 24, 'output group for printing', 'option 5 blocks out of order')
    call error_case(18, 24, 'F', 'F too small')
    call error_case(19, 24, 'option', 'option 4 with K4 = 0')
    call error_case(20, 24, 'option', 'option 7 with K7 = -1')
    call error_case(21, 24, 'option', 'option 6 with K6 > 500')
    call error_case(22, 24, 'TSPECS', 'TSPECS too small for option 5')

    call missing_routines()

    write (*, '(A)') 'errors and warnings during the integration:'
    call fatal_interpolation()
    call error_case(23, 22, 'Tolerance 1 is F(300) = 0', 'zero tolerance')
    call error_case(26, 11, '< HMIN', 'step size needed < HMIN')
    call error_case(27, 21, 't + h = t.', 'h so small that t + h = t')
    call message_ends(27, 't + h = t.', 'no error ratio in that message (no estimate yet)')
    call called_again(6, 'after an error in the options')
    call called_again(26, 'after an error during the integration')
    call good_case(16, 'interpolation far outside the last step: a warning only')
    call error_case(28, 24, 'is > HMAX', 'HMIN > HMAX')

    write (*, '(A)') 'weak discontinuities, and option list editing:'
    call good_case(24, 'weak discontinuity in f')
    call good_case(25, 'weak discontinuity in y (a zero jump)')
    call good_case(29, 'option 6 reset to nominal (-6)')
    call good_case(30, 'all options reset to nominal (-2)')
    call good_case(31, 'option 12 reset to nominal (-12)')
    call good_case(32, 'negated option values (-1111)')
    call good_case(33, 'special output point, type 2 (option 2)')
    call good_case(34, 'special output point, type 3 (option 2)')

    if (n_failed > 0) then
        write (error_unit, '(I0,A)') n_failed, ' check(s) FAILED'
        error stop 1
    end if
    write (*, '(A)') 'All engine tests PASSED'

    end program test_engine
!*************************************************************************
