!*************************************************************************
!>
!  DIVA constants.

    module diva_constants

    use iso_fortran_env, only: wp => real64

    implicit none

    public

    !++S Default KDIM = 16 [for single precision]
    !++  Default KDIM = 20
    !++  Default MAXORD = 2, MAXSTF = 1
    !++  Default INTEGO, VAREQ, OUTPUT, DUMP, GSTOP, EXTRAP
    !++  Default STIFF=.F., ARGM=.F., ERRSTO=.F.

    !++ substitute for kdim, maxord, maxstf below
    integer, parameter :: kdim = 20   !! the number of differences kept for each equation:
                                      !! the integration orders are at most `kdim - 1`
    integer, parameter :: maxord = 2  !! the largest order of a differential equation
    integer, parameter :: maxstf = 1  !! (for stiff equations, which are not supported)

    ! Environment dependent constants (formerly common block DIVAEV)
    real(wp), parameter :: eeps2  = 2.0_wp * epsilon(1.0_wp)     !! 2 * (machine epsilon).
    real(wp), parameter :: eeps16 = 16.0_wp * epsilon(1.0_wp)    !! 16 * (machine epsilon).
    real(wp), parameter :: eeps10 = 0.625_wp * eeps16            !! 10 * (machine epsilon).
    real(wp), parameter :: eept75 = epsilon(1.0_wp) ** 0.75_wp   !! (machine epsilon) ** (.75)
    real(wp), parameter :: erov10 = 10.0_wp / huge(1.0_wp)       !! 10 / (largest floating point number).
    real(wp), parameter :: eovep2 = huge(1.0_wp) * eeps2         !! EEPS2 * (largest floating point number).
    real(wp), parameter :: ovtm75 = huge(1.0_wp) ** (-0.75_wp)   !! (largest floating point number) ** (-.75)
    real(wp), parameter :: ovd10  = huge(1.0_wp) / 10.0_wp       !! (largest floating point number) / 10.

    end module diva_constants
!*************************************************************************