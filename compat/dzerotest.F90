! Differential test for the zero finder DZERO.
! Built twice: against the original MATH77 F77 dzero (default) and against
! dzero_module (-DNEWLIB).  Every iterate is printed at full precision, so
! the two builds can be diffed.  As in the F77 code (which keeps its state
! in SAVEd variables) one state is used for all the searches.

#ifdef NEWLIB
#define ZS_ zs,
#else
#define ZS_
#endif

program dzerotest
#ifdef NEWLIB
    use dzero_module
#endif
    implicit none
    integer, parameter :: wp = kind(1.0d0)
#ifdef NEWLIB
    type(dzero_state) :: zs
#else
    external dzero
#endif
    real(wp), parameter :: tols(4) = [1.0e-8_wp, 1.0e-14_wp, 0.0_wp, -1.0e-10_wp]
    real(wp) :: a(24), b(24)
    integer :: k, it

    ! starting intervals for each function
    a = [2.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, -1.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, &
         0.0_wp, 0.5_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, &
         0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]
    b = [3.0_wp, 1.0_wp, 3.0_wp, 1.0_wp, 1.0_wp, 2.0_wp, 1.0_wp, 1.0_wp, 2.0_wp, &
         1.0_wp, 1.0_wp, 0.5_wp, 1.0_wp, 1.0_wp, 1.0_wp, 1.0e3_wp, 1.0_wp, 4.0_wp, &
         1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp]

#ifdef NEWLIB
    call zs%set_message_options(stop_on_fatal=.true.)   ! as MATH77
#endif
    do k = 1, size(a)
        do it = 1, size(tols)
            call search(k, a(k), b(k), tols(it), 0)
        end do
    end do
    ! diagnostic print of the iterations
    call search(1, a(1), b(1), 1.0e-8_wp, -3)
    ! calling again after convergence is an error (mode 6)
    call misuse()

contains

    real(wp) function fun(k, x) result(f)
        integer, intent(in) :: k
        real(wp), intent(in) :: x
        select case (k)
        case (1);  f = x**3 - 2.0_wp*x - 5.0_wp            ! simple root
        case (2);  f = exp(x) - 2.0_wp
        case (3);  f = (x - 1.0_wp)**3                     ! triple root
        case (4);  f = sign(1.0_wp, x - 0.37_wp)           ! jump discontinuity
        case (5);  f = 1.0_wp / sign(max(abs(x - 0.55_wp), 1.0e-300_wp), x - 0.55_wp) ! pole
                   ! (finite: with Inf/NaN the original's arithmetic IFs branch
                   ! differently on different processors)
        case (6);  f = x**2 + 1.0_wp                       ! no zero
        case (7);  f = x - 3.0_wp                          ! zero outside [a, b]
        case (8);  f = (x - 0.3_wp)**9                     ! very flat
        case (9);  f = cos(x)
        case (10); f = x - 0.5_wp
        case (11); f = x - 0.5_wp                          ! zero at the start (x1)
        case (12); f = x - 0.5_wp                          ! zero at the start (x2)
        case (13); f = x - 0.5_wp + 1.0e-14_wp*sin(1.0e7_wp*x)   ! noisy
        case (14); f = max(0.0_wp, x - 0.6_wp) - max(0.0_wp, 0.4_wp - x) ! zero on [.4,.6]
        case (15); f = atan(50.0_wp*(x - 0.7_wp))          ! steep
        case (16); f = log(x + 1.0_wp) - 3.0_wp            ! wide interval
        case (17); f = (x - 0.25_wp)*(x - 0.26_wp)*(x - 0.9_wp) ! several roots
        case (18); f = x*exp(-x) - 0.1_wp                  ! two roots, one in [a, b]
        case (19); f = x**20 - 0.5_wp                      ! very asymmetric
        case (20); f = real(nint(x*64.0_wp), wp)/64.0_wp - 0.3_wp ! staircase
        case (21); f = x - 0.5_wp + 1.0e-9_wp*sin(1.0e9_wp*x)     ! strong noise
        case (22); f = exp(30.0_wp*x) - 2.0_wp             ! steep exponential
        case (23); f = sqrt(x) - 1.0e-6_wp                 ! root next to an end
        case (24); f = x**200 - 0.5_wp                     ! extremely steep
        case default; f = 0.0_wp
        end select
    end function fun

    subroutine search(k, xa, xb, tol, mode0)
        integer, intent(in) :: k, mode0
        real(wp), intent(in) :: xa, xb, tol
        real(wp) :: x1, f1, x2, f2
        integer :: mode, n
        if (mode0 < 0) then
            mode = mode0
            call dzero(ZS_ x1, f1, x2, f2, mode, tol)   ! turn on the print
        end if
        x1 = xa; x2 = xb
        if (k == 12) then
            x1 = xb; x2 = xa
        end if
        f1 = fun(k, x1); f2 = fun(k, x2)
        mode = 0
        write (*, '(A,I3,1P,E12.4)') 'case', k, tol
        do n = 1, 300
            call dzero(ZS_ x1, f1, x2, f2, mode, tol)
            write (*, '(I4,I3,1P,2E25.16)') n, mode, x1, f1
            if (mode /= 1) exit
            f1 = fun(k, x1)
        end do
        write (*, '(A,I3,1P,4E25.16)') ' end', mode, x1, f1, x2, f2
    end subroutine search

    subroutine misuse()
        real(wp) :: x1, f1, x2, f2
        integer :: mode
        x1 = 0.0_wp; x2 = 1.0_wp
        f1 = fun(10, x1); f2 = fun(10, x2)
        mode = 0
        do
            call dzero(ZS_ x1, f1, x2, f2, mode, 1.0e-8_wp)
            if (mode /= 1) exit
            f1 = fun(10, x1)
        end do
        write (*, '(A,I3)') 'converged, mode', mode
        call dzero(ZS_ x1, f1, x2, f2, mode, 1.0e-8_wp)
        write (*, '(A,I3)') 'called again, mode', mode
    end subroutine misuse

end program dzerotest
