! Differential test driver for DIVA.
! Built twice: against the original MATH77 F77 objects (default) and against
! the refactored diva_core (-DNEWLIB). Each scenario is selected by a
! command-line integer; output is printed at full precision so the two
! builds can be diffed.
!
! The NEWLIB build uses the object oriented API: the solver is an instance
! of diva_class, which is passed to the user routines (ME_ / ME%).

#ifdef NEWLIB
#define ME_ me,
#define SOLVER_ solver,
#define MECALL(r) call me%r
#define SCALL(r) call solver%r
#else
#define ME_
#define SOLVER_
#define MECALL(r) call r
#define SCALL(r) call r
#endif

module prob
#ifdef NEWLIB
    use diva_core
#endif
    implicit none
    integer, parameter :: wp = kind(1.0d0)
    integer, parameter :: nf = 400, nk = 60, nt = 20, ny = 64  !! array sizes
    integer :: isc = 0      !! scenario
    integer :: iprob = 1    !! problem
    integer :: neqp = 4     !! number of equations
    integer :: nyout = 4    !! number of y values to print
    integer :: ngs = 0      !! number of interpolating g-stops
    integer :: ngx = 0      !! number of extrapolating g-stops
    integer :: nfcall = 0
    integer :: nocall = 0
    integer :: istop_at = -1 !! if >0, set kord(1)=-1 in divao at that output call
    logical :: do_interp = .false.
    logical :: restart_at_gstop = .false.
    real(wp) :: sgn = 1.0_wp
    real(wp) :: t7 = 2.5_wp    !! zero of the first extrapolating G: t - t7
    real(wp) :: t6 = -1.0_wp   !! if >= 0, the first interpolating G is t - t6
#ifndef NEWLIB
    external divag, divain, divaop
#endif
contains

    subroutine derivs(ME_ t, y, f, kord)
#ifdef NEWLIB
        class(diva_class), intent(inout) :: me
#endif
        real(wp) :: t(*), y(*), f(*)
        integer :: kord(*)
        real(wp) :: r, tp, mu
        integer :: k3, iflag, nstop
        real(wp) :: g7(2), gt7(2), tint(2), yy(ny), ff(nf)
        save g7, gt7
        nfcall = nfcall + 1
        if (ngx > 0) then
            ! extrapolating G-stop: t = 2.5
            do
                g7(1) = t(1) - t7
                if (iprob == 4) g7(1) = y(1) - 0.8_wp
                if (ngx > 1) g7(2) = y(1) + 0.3_wp
                MECALL(divag)(t, y, f, kord, iflag, nstop, g7, gt7)
                if (iflag /= 4) exit
            end do
            if (iflag > 2) then
                write (*, '(A,2I4,1P,E25.16)') ' g7', iflag, nstop, t(1)
                return
            end if
        end if
        if (isc == 38 .and. nfcall == 12) then
            ! interpolation is not allowed while computing derivatives
            tint(1) = t(1); tint(2) = 0.0_wp
            yy = y(1:ny); ff = f(1:nf)   ! (all of F: DIVAIN reads the differences)
            MECALL(divain)(tint, yy, ff, kord)
        end if
        select case (iprob)
        case (1)   ! 2-body, first order, y = [x, y, vx, vy]
            r = y(1)**2 + y(2)**2
            tp = 1.0_wp/(r*sqrt(r))
            f(1) = y(3); f(2) = y(4)
            f(3) = -y(1)*tp; f(4) = -y(2)*tp
        case (2)   ! 2-body, second order, y = [x, x', y, y']
            r = y(1)**2 + y(3)**2
            tp = 1.0_wp/(r*sqrt(r))
            f(1) = -y(1)*tp; f(2) = -y(3)*tp
        case (3)   ! mixed order: x''=-x/r^3, y''=-y/r^3, z'=x ; y=[x,x',y,y',z]
            r = y(1)**2 + y(3)**2
            tp = 1.0_wp/(r*sqrt(r))
            f(1) = -y(1)*tp; f(2) = -y(3)*tp; f(3) = y(1)
        case (4)   ! discontinuous rhs: y1' = s*y2, y2' = -y1 + s ; s flips at gstop
            f(1) = y(2)
            f(2) = -y(1) + sgn
        case (5)   ! Van der Pol, mu = 3
            mu = 3.0_wp
            f(1) = y(2)
            f(2) = mu*(1.0_wp - y(1)**2)*y(2) - y(1)
        case (6)   ! harmonic osc + variational eqs (option 18 grouping)
            k3 = kord(3)
            if (kord(1) == 3) then
                ! predicted derivatives for the second group only
                f(3) = y(4); f(4) = -(1.0_wp + 0.1_wp*y(1)**2)*y(3)
            else
                f(1) = y(2); f(2) = -y(1) - 0.1_wp*y(1)**3/3.0_wp
                f(3) = y(4); f(4) = -(1.0_wp + 0.1_wp*y(1)**2)*y(3)
            end if
        case (7)   ! exponential growth / decay, relative error tests
            f(1) = y(1)
            f(2) = -10.0_wp*y(2)
            f(3) = cos(t(1))*y(3)
        case (8)   ! 2-body, first order, with (deterministic) noise in f
            r = y(1)**2 + y(2)**2
            tp = 1.0_wp/(r*sqrt(r))
            f(1) = y(3); f(2) = y(4)
            f(3) = -y(1)*tp*(1.0_wp + 1.0e-12_wp*sin(1.0e9_wp*t(1)))
            f(4) = -y(2)*tp
        end select
    end subroutine derivs

    subroutine output(ME_ tspecs, y, f, kord)
#ifdef NEWLIB
        class(diva_class), intent(inout) :: me
#endif
        real(wp) :: tspecs(*), y(*), f(*)
        integer :: kord(*)
        real(wp) :: g(4), gt(4), tint(2), yy(ny), ff(nf)
        integer :: iflag, nstop, iop2(4)
        real(wp) :: fopt(4)
        save g, gt
        nocall = nocall + 1
        iflag = 0; nstop = 0
        if (kord(1) == 6 .or. kord(1) == 7) then
            do
                call gfun(tspecs, y, kord(1), g)
                MECALL(divag)(tspecs, y, f, kord, iflag, nstop, g, gt)
                if (iflag == 1 .or. iflag == 3 .or. iflag == 8) return
                if (iflag /= 4) exit
            end do
        end if
        write (*, '(A,4I6,2I4,1P,2E25.16)') 'O', kord(1), kord(2), kord(3), nocall, iflag, nstop, tspecs(1), tspecs(2)
        write (*, '(A,1P,4E25.16)') ' y', y(1:nyout)
        write (*, '(A,1P,4E25.16)') ' f', f(1:neqp)
        if (iflag == 5 .and. restart_at_gstop) then
            sgn = -sgn
            kord(1) = 0
            return
        end if
        if (do_interp .and. kord(1) == 2) then
            ! interpolate halfway back over the last step
            tint(1) = tspecs(1) - 0.25_wp*tspecs(2)
            tint(2) = tspecs(2)
            yy = y(1:ny); ff = f(1:nf)   ! (all of F: DIVAIN reads the differences)
            MECALL(divain)(tint, yy, ff, kord)
            write (*, '(A,1P,5E25.16)') ' i', tint(1), yy(1:nyout)
        end if
        if (isc == 39 .and. nocall == 3) then
            ! extrapolate too far: gives a warning, then the values
            tint(1) = tspecs(1) + 5.0_wp*tspecs(2)
            tint(2) = 0.0_wp
            yy = y(1:ny); ff = f(1:nf)   ! (all of F: DIVAIN reads the differences)
            MECALL(divain)(tint, yy, ff, kord)
            write (*, '(A,1P,5E25.16)') ' x', tint(1), yy(1:nyout)
        end if
        if (istop_at > 0 .and. nocall == istop_at) kord(1) = -1
        if (((isc == 56 .or. isc == 57) .and. nocall == 3) .or. &
            (isc == 81 .and. nocall == 1) .or. (isc == 82 .and. nocall == 2)) then
            ! signal a weak discontinuity (in f only, or also in y)
            kord(1) = 0
            if (isc == 56) then
                kord(2) = 2
            else
                kord(2) = 3   ! (isc 57, 81, 82)
                y(1:nyout) = 0.0_wp
                y(1) = 1.0e-3_wp   ! the jump in y(1)
            end if
            return
        end if
        if (isc == 32 .and. nocall == 3) then
            fopt(1:4) = [1.25_wp, 0.75_wp, 0.0_wp, 0.3_wp]
            iop2(1:4) = [-1111, 12, 1, 0]
            MECALL(divaop)(iop2, fopt)
        end if
    end subroutine output

    subroutine gfun(tspecs, y, k, g)
        real(wp) :: tspecs(*), y(*), g(*)
        integer :: k
        if (t6 >= 0.0_wp) then
            g(1) = tspecs(1) - t6
            g(2) = y(1) - 0.5_wp
            return
        end if
        select case (iprob)
        case (1)
            g(1) = y(2)                 ! y crosses 0
            g(2) = y(3)                 ! vx crosses 0
        case (2, 3)
            g(1) = y(3)
            g(2) = y(1) - 0.5_wp
        case (4)
            g(1) = y(1) - 0.8_wp
        case (5)
            g(1) = y(1)
        case default
            g(1) = tspecs(1) - 1.0_wp
        end select
    end subroutine gfun

end module prob

program difftest
    use prob
    implicit none
#ifdef NEWLIB
    type(diva_class) :: solver
#else
    external diva, divaa, divaco, divadb
#endif
    real(wp) :: tspecs(nt), y(ny), f(nf), rd(3)
    integer :: kord(nk), iopt(60), id(5), neq, i, ncall, itdim, idf
    character(len=16) :: arg
    logical :: revcom

    call get_command_argument(1, arg)
    read (arg, *) isc

    tspecs = 0; y = 0; f = 0; kord = 0; iopt = 0
    revcom = .false.
    itdim = 4
    idf = nf   ! dimension of f given to diva
    tspecs(1:4) = [0.0_wp, 0.1_wp, 1.0_wp, 6.0_wp]
    f(nf) = 0

    ! defaults: problem 1 with absolute error
    iprob = 1; neq = 4; neqp = 4; nyout = 4
    y(1:4) = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp]

    select case (isc)
    case (1)  ! basic first order, abs error
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (2)  ! second order direct integration
        iprob = 2; neq = 2; neqp = 2
        y(1:4) = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp]
        iopt(1:6) = [16, 50, 300, 17, 2, 0]; kord(50) = 2; f(300) = 1.0e-10_wp
    case (3)  ! mixed orders via option 17 negative
        iprob = 3; neq = 3; neqp = 3; nyout = 5
        y(1:5) = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp]
        kord(40:42) = [2, 2, 1]
        iopt(1:6) = [16, 50, 300, 17, -40, 0]; kord(50:51) = [2, 3]; f(300:301) = [1.0e-10_wp, 1.0e-8_wp]
    case (4)  ! relative error L=-3, and L=-1 groups
        iprob = 7; neq = 3; neqp = 3; nyout = 3
        y(1:3) = [1.0_wp, 1.0_wp, 1.0_wp]
        tspecs(1:4) = [0.0_wp, 0.01_wp, 0.5_wp, 3.0_wp]
        kord(50:53) = [-3, 1, -1, 3]
        f(300:303) = [1.0e-9_wp, 1.0_wp, 1.0e-8_wp, 1.0_wp]
        iopt(1:4) = [16, 50, 300, 0]
    case (5)  ! relative error L=-2,-4,-5
        iprob = 7; neq = 3; neqp = 3; nyout = 3
        y(1:3) = [1.0_wp, 1.0_wp, 1.0_wp]
        tspecs(1:4) = [0.0_wp, 0.01_wp, 0.5_wp, 3.0_wp]
        kord(50:55) = [-2, 1, -4, 2, -5, 3]
        f(300:305) = [1.0e-9_wp, 1.0_wp, 1.0e-9_wp, 1.0_wp, 1.0e-9_wp, 1.0_wp]
        iopt(1:4) = [16, 50, 300, 0]
    case (6)  ! option 3 integrate to final point, option 1 skip first output
        iopt(1:7) = [16, 50, 300, 3, 1, 1, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (7)  ! option 3 extrapolate to final point
        iopt(1:6) = [16, 50, 300, 3, -1, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (8)  ! option 4 output every 7 steps, option 8 output on step change
        iopt(1:7) = [16, 50, 300, 4, 7, 8, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (9)  ! option 5 additional output points K5 > 4
        itdim = 8
        tspecs(5:8) = [0.33_wp, 1.7_wp, 2.2_wp, 5.5_wp]
        tspecs(3) = 10.0_wp
        iopt(1:6) = [16, 50, 300, 5, 8, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (10) ! option 5 with K5 < 0 blocks
        itdim = 10
        tspecs(5:10) = [0.5_wp, 1.5_wp, 2.5_wp, 3.1_wp, 4.2_wp, 5.9_wp]
        tspecs(3) = 10.0_wp
        kord(30:36) = [5, 7, 0, 8, 10, 1, 0]
        iopt(1:6) = [16, 50, 300, 5, -30, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (11) ! option 6 = -1, output every step
        tspecs(4) = 2.0_wp
        iopt(1:6) = [16, 50, 300, 6, -1, 0]; kord(50) = 4; f(300) = 1.0e-7_wp
    case (12) ! interpolating G-stops (2) on first order problem, tolg option 21
        iopt(1:8) = [16, 50, 300, 6, 2, 21, 310, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
        f(310) = 1.0e-6_wp
    case (13) ! extrapolating G-stop (option 7)
        iprob = 2; neq = 2; neqp = 2; ngx = 1
        iopt(1:8) = [16, 50, 300, 17, 2, 7, 1, 0]; kord(50) = 2; f(300) = 1.0e-10_wp
    case (14) ! discontinuity: g-stop then restart with kord(1)=0
        iprob = 4; neq = 2; neqp = 2; nyout = 2
        y(1:2) = [0.0_wp, 1.0_wp]
        restart_at_gstop = .true.
        iopt(1:6) = [16, 50, 300, 6, 1, 0]; kord(50) = 2; f(300) = 1.0e-9_wp
    case (15) ! step size control option 12 (K12 > 0)
        f(320:323) = [1.5_wp, 0.6_wp, 1.0e-6_wp, 0.2_wp]
        iopt(1:6) = [16, 50, 300, 12, 320, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (16) ! step size control K12 < 0 (user fixed step)
        tspecs(2) = 0.05_wp; tspecs(4) = 1.0_wp; tspecs(3) = 0.25_wp
        iopt(1:6) = [16, 50, 300, 12, -1, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (17) ! reverse communication for f and output (13, 14)
        revcom = .true.
        iopt(1:6) = [16, 50, 300, 13, 14, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (18) ! option 15 return after initialization, then DIVAA
        revcom = .true.
        iopt(1:5) = [16, 50, 300, 15, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (19) ! option 18 grouping (variational equations)
        iprob = 6
        y(1:4) = [1.0_wp, 0.0_wp, 1.0_wp, 0.0_wp]
        kord(45:46) = [2, 4]
        iopt(1:6) = [16, 50, 300, 18, 45, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (20) ! option 19 order control and 20 save local error
        kord(45:47) = [-1, 2, 4]
        iopt(1:8) = [16, 50, 300, 19, 45, 20, 330, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (21) ! option 19 with L=0 (fixed order) and L=-2 / -5
        kord(45:47) = [-2, 2, 4]
        iopt(1:6) = [16, 50, 300, 19, 45, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (22) ! option 9 save solution
        iopt(1:6) = [16, 50, 300, 9, 1, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (23) ! negative direction
        tspecs(1:4) = [0.0_wp, -0.1_wp, -1.0_wp, -6.0_wp]
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (24) ! interpolation with DIVAIN from DIVAO
        do_interp = .true.
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (25) ! Van der Pol, loose tolerance, many step changes
        iprob = 5; neq = 2; neqp = 2; nyout = 2
        y(1:2) = [2.0_wp, 0.0_wp]
        tspecs(1:4) = [0.0_wp, 0.01_wp, 1.0_wp, 20.0_wp]
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 2; f(300) = 1.0e-6_wp
    case (26) ! Van der Pol, tight, with G-stops on y1 = 0
        iprob = 5; neq = 2; neqp = 2; nyout = 2
        y(1:2) = [2.0_wp, 0.0_wp]
        tspecs(1:4) = [0.0_wp, 0.01_wp, 5.0_wp, 20.0_wp]
        iopt(1:6) = [16, 50, 300, 6, 1, 0]; kord(50) = 2; f(300) = 1.0e-11_wp
    case (27) ! diagnostics option 10 with equation selection vector
        tspecs(4) = 0.5_wp
        kord(40:41) = [-1, 5]
        iopt(1:7) = [16, 50, 300, 10, 6, 40, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (28) ! user return from divao via kord(1) < 0 then continue
        istop_at = 3
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (29) ! error: zero tolerance
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 0.0_wp
    case (30) ! error: invalid option
        iopt(1:4) = [16, 50, 300, 99]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (31) ! no error control on group (L=0, eps=-1)
        iprob = 7; neq = 3; neqp = 3; nyout = 3
        y(1:3) = [1.0_wp, 1.0_wp, 1.0_wp]
        tspecs(1:4) = [0.0_wp, 0.01_wp, 0.5_wp, 2.0_wp]
        kord(50:52) = [2, 0, 3]
        f(300:302) = [1.0e-9_wp, -1.0_wp, -1.0_wp]
        iopt(1:4) = [16, 50, 300, 0]
    case (32) ! change options via DIVAOP during integration (option 12 with FOPT)
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (33) ! continue integration with new tfinal after kord(1)=1
        tspecs(4) = 2.0_wp
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (34) ! multiple tolerance groups, absolute
        kord(50:51) = [2, 4]; f(300:301) = [1.0e-10_wp, 1.0e-6_wp]
        iopt(1:4) = [16, 50, 300, 0]
    case (35) ! interpolating (2) + extrapolating (1) G-stops together
        iprob = 2; neq = 2; neqp = 2; ngx = 1
        iopt(1:10) = [16, 50, 300, 17, 2, 7, 1, 6, 2, 0]; kord(50) = 2; f(300) = 1.0e-10_wp
    case (36) ! two extrapolating G-stops, one interpolating
        iprob = 2; neq = 2; neqp = 2; ngx = 2
        iopt(1:10) = [16, 50, 300, 17, 2, 7, 2, 6, 1, 0]; kord(50) = 2; f(300) = 1.0e-10_wp
    case (37) ! extrapolating G-stop with option 21 (TOLG) and reverse communication
        iprob = 2; neq = 2; neqp = 2; ngx = 2; revcom = .true.
        f(310) = 1.0e-7_wp
        iopt(1:11) = [16, 50, 300, 17, 2, 7, 2, 21, 310, 13, 0]; kord(50) = 2; f(300) = 1.0e-10_wp
    case (38) ! error: DIVAIN called while computing derivatives
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (39) ! warning: DIVAIN extrapolating too far
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (40) ! option set, then reset to nominal with a negative option
        iopt(1:9) = [6, 2, -6, 0, 16, 50, 300, 8, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (41) ! option -2: reset all options to nominal
        iopt(1:9) = [6, -1, 8, -2, 16, 50, 300, 0, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (42) ! option 12 set, then reset with -12
        f(320:323) = [1.5_wp, 0.6_wp, 1.0e-6_wp, 0.2_wp]
        iopt(1:8) = [12, 320, -12, 0, 16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (43) ! option 12 with HMIN > HMAX (warning)
        f(320:323) = [1.5_wp, 0.6_wp, 1.0_wp, 0.5_wp]
        iopt(1:6) = [12, 320, 16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (44) ! error: option 4 with K4 = 0
        iopt(1:6) = [4, 0, 16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (45) ! error: option 7 with K7 = -1
        iopt(1:6) = [7, -1, 16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (46) ! error: option 6 with K6 > 500
        iopt(1:6) = [6, 600, 16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (47) ! -1111: negate the following option values (6, -1)
        tspecs(4) = 2.0_wp
        iopt(1:7) = [16, 50, 300, -1111, 6, 1, 0]; kord(50) = 4; f(300) = 1.0e-7_wp
    case (48) ! option 2: special output point, type 2
        f(310) = 2.7_wp
        iopt(1:7) = [2, 2, 310, 16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (49) ! option 2: special output point, type 3
        f(310) = 2.7_wp
        iopt(1:7) = [2, 3, 310, 16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (50) ! extrapolating G-stop with a zero in the first step
        iprob = 2; neq = 2; neqp = 2; ngx = 1; t7 = 0.03_wp
        iopt(1:8) = [16, 50, 300, 17, 2, 7, 1, 0]; kord(50) = 2; f(300) = 1.0e-10_wp
    case (51) ! interpolating G-stop with a zero in the first step
        iprob = 2; neq = 2; neqp = 2; t6 = 0.002_wp
        iopt(1:8) = [16, 50, 300, 17, 2, 6, 1, 0]; kord(50) = 2; f(300) = 1.0e-10_wp
    case (52) ! extrapolating G-stop just after an output point
        iprob = 2; neq = 2; neqp = 2; ngx = 1; t7 = 2.0000001_wp
        iopt(1:8) = [16, 50, 300, 17, 2, 7, 1, 0]; kord(50) = 2; f(300) = 1.0e-10_wp
    case (53) ! interpolating and extrapolating G-stops at the same t
        iprob = 2; neq = 2; neqp = 2; ngx = 1; t7 = 2.5_wp; t6 = 2.5_wp
        iopt(1:10) = [16, 50, 300, 17, 2, 7, 1, 6, 2, 0]; kord(50) = 2; f(300) = 1.0e-10_wp
    case (54) ! error: DIVAG called with bad KORD (after the integration)
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (55) ! diagnostics option 10, printing only some equations
        tspecs(4) = 0.5_wp
        kord(40:41) = [3, 4]
        iopt(1:7) = [16, 50, 300, 10, 6, 40, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (56) ! weak discontinuity in the derivatives (KORD(2) = 2 in DIVAO)
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (57) ! weak discontinuity, also in y (KORD(2) = 3 in DIVAO)
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (58) ! error: options 16 and 19 use the same space in KORD
        iopt(1:6) = [16, 50, 300, 19, 50, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (59) ! F has room for only some of the differences (fewer kept)
        idf = 60
        iopt(1:4) = [16, 50, 40, 0]; kord(50) = 4; f(40) = 1.0e-9_wp
    case (60) ! error: F too small
        idf = 30
        iopt(1:4) = [16, 50, 20, 0]; kord(50) = 4; f(20) = 1.0e-9_wp
    case (61) ! error: number of equations is 0
        neq = 0
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (62) ! error: option 5 with 0 < K5 < 5
        iopt(1:6) = [16, 50, 300, 5, 3, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (63) ! error: option 5 block with a bad output type
        itdim = 10
        tspecs(5:7) = [0.5_wp, 1.5_wp, 2.5_wp]; tspecs(3) = 10.0_wp
        kord(30:33) = [5, 7, 2, 0]
        iopt(1:6) = [16, 50, 300, 5, -30, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (64) ! error: option 5 blocks out of order
        itdim = 10
        tspecs(5:8) = [0.5_wp, 1.5_wp, 2.5_wp, 3.5_wp]; tspecs(3) = 10.0_wp
        kord(30:36) = [5, 7, 0, 6, 8, 0, 0]
        iopt(1:6) = [16, 50, 300, 5, -30, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (65) ! error: equation order (option 17) > MAXORD
        iopt(1:6) = [16, 50, 300, 17, 3, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (66) ! error: an equation order in KORD (option 17 < 0) > MAXORD
        iprob = 3; neq = 3; neqp = 3; nyout = 5
        y(1:5) = [1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp]
        kord(40:42) = [2, 3, 1]
        iopt(1:6) = [16, 50, 300, 17, -40, 0]; kord(50) = 3; f(300) = 1.0e-10_wp
    case (67) ! error: no option 16 (error tolerances)
        iopt(1:3) = [6, 1, 0]
    case (68) ! error: tolerance group with no error check, but F /= -1
        kord(50:51) = [0, 4]; f(300:301) = [1.0e-9_wp, 1.0e-9_wp]
        iopt(1:4) = [16, 50, 300, 0]
    case (69) ! error: relative error code < -5
        kord(50:51) = [-6, 4]; f(300:301) = [1.0e-9_wp, 1.0_wp]
        iopt(1:4) = [16, 50, 300, 0]
    case (70) ! error: option 19 groups out of order
        kord(45:46) = [3, 2]
        iopt(1:6) = [16, 50, 300, 19, 45, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (71) ! error: option 18 group > number of equations
        kord(45) = 5
        iopt(1:6) = [16, 50, 300, 18, 45, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (72) ! error: option 10 equation selection out of order
        kord(40:41) = [3, 2]
        iopt(1:7) = [16, 50, 300, 10, 6, 40, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (73) ! noise limits the precision (very tight tolerance)
        iprob = 8
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-15_wp
    case (74) ! noise, relative error test
        iprob = 8
        kord(50:51) = [-2, 4]; f(300:301) = [1.0e-15_wp, 1.0_wp]
        iopt(1:4) = [16, 50, 300, 0]
    case (75) ! error: step size needed < HMIN (option 12)
        f(320:323) = [0.0_wp, 0.0_wp, 0.05_wp, 0.0_wp]
        iopt(1:6) = [16, 50, 300, 12, 320, 0]; kord(50) = 4; f(300) = 1.0e-12_wp
    case (76) ! error: H so small that TN + H = TN
        tspecs(1:4) = [1.0e17_wp, 1.0e-3_wp, 1.0_wp, 1.0e17_wp + 64.0_wp]
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (77) ! option 18 (variational equation groups) with option 19 (order groups)
        iprob = 6
        y(1:4) = [1.0_wp, 0.0_wp, 1.0_wp, 0.0_wp]
        kord(45:46) = [2, 4]
        kord(40:42) = [-1, 4, 0]
        iopt(1:8) = [16, 50, 300, 18, 45, 19, 40, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (78) ! option 18 with one tolerance group (relative) over both groups
        iprob = 6
        y(1:4) = [1.0_wp, 0.0_wp, 1.0_wp, 0.0_wp]
        kord(45:46) = [2, 4]
        kord(50:51) = [-2, 4]; f(300:301) = [1.0e-9_wp, 1.0_wp]
        iopt(1:6) = [16, 50, 300, 18, 45, 0]
    case (79) ! extrapolating G-stop on a discontinuity, then restart
        iprob = 4; neq = 2; neqp = 2; nyout = 2; ngx = 1
        y(1:2) = [0.0_wp, 1.0_wp]
        tspecs(4) = 3.0_wp
        restart_at_gstop = .true.
        iopt(1:7) = [16, 50, 300, 7, 1, 1, 0]; kord(50) = 2; f(300) = 1.0e-9_wp
    case (80) ! as 79, with no output interval (TSPECS(3) large)
        iprob = 4; neq = 2; neqp = 2; nyout = 2; ngx = 1
        y(1:2) = [0.0_wp, 1.0_wp]
        tspecs(3:4) = [1.0e30_wp, 3.0_wp]
        restart_at_gstop = .true.
        iopt(1:7) = [16, 50, 300, 7, 1, 1, 0]; kord(50) = 2; f(300) = 1.0e-9_wp
    case (81) ! jump in y at the initial output (done as a restart)
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case (82) ! jump in y in the starting phase (done as a restart)
        iopt(1:4) = [16, 50, 300, 0]; kord(50) = 4; f(300) = 1.0e-9_wp
    case default
        stop 'bad scenario'
    end select

    kord(1) = 0
    ncall = 0
#ifdef NEWLIB
    ! stop after a fatal error, as MATH77 does, so both versions end at the same point
    call solver%set_message_options(stop_on_fatal=.true.)
#endif
    SCALL(diva)(tspecs, y, f, kord, neq, derivs, output, itdim, ny, idf, nk, iopt)
    do
        ncall = ncall + 1
        if (ncall > 200000) stop 'too many calls'
        if (revcom) then
            if (kord(2) == 0) then
                call derivs(SOLVER_ tspecs, y, f, kord)
            else if (kord(2) > 0) then
                call output(SOLVER_ tspecs, y, f, kord)
            else if (kord(1) == 1) then
                exit
            end if
            SCALL(divaa)(tspecs, y, f, kord, derivs, output)
            cycle
        end if
        write (*, '(A,3I6,1P,E25.16)') 'R', kord(1), kord(2), ncall, tspecs(1)
        if (kord(1) == 1) then
            if (isc == 33 .and. tspecs(4) < 4.0_wp) then
                tspecs(4) = 4.5_wp
            else
                exit
            end if
        else if (kord(1) > 1) then
            exit   ! diagnostic
        end if
        SCALL(diva)(tspecs, y, f, kord, neq, derivs, output, itdim, ny, idf, nk, iopt)
    end do

    SCALL(divaco)(id, rd)
    write (*, '(A,3I8)') 'ID', id(1:3)
    write (*, '(A,1P,E25.16)') 'RD', rd(1)
    write (*, '(A,3I8)') 'calls', nfcall, nocall, ncall
    write (*, '(A,1P,4E25.16)') 'Yend', y(1:nyout)
    if (isc == 27 .or. isc == 20) SCALL(divadb)(45, tspecs, y, f, kord, ' Final')
    if (isc == 54) then
        kord(2) = 5
        block
            integer :: iflag, nstop
            real(wp) :: g(1), gt(1)
            g = 0; gt = 0; nstop = 0
            SCALL(divag)(tspecs, y, f, kord, iflag, nstop, g, gt)
            write (*, '(A,2I4)') 'divag', iflag, nstop
        end block
    end if
end program difftest
