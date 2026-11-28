!*************************************************************************
!>
!  Holds variables that depend on the environment.

    module divaev_module

    use diva_constants, only: wp

    implicit none

    public

    real(wp) :: eeps10  !! 10 * (machine epsilon).
    real(wp) :: eeps16  !! 16 * (machine epsilon).
    real(wp) :: erov10  !! 10 / (largest floating point number).
    real(wp) :: eeps2   !! 2 * (machine epsilon).
    real(wp) :: eept75  !! (machine epsilon) ** (.75)
    real(wp) :: eovep2  !! EEPS2 * (largest floating point number).
    real(wp) :: ovtm75  !! (largest floating point number) ** (-.75)
    real(wp) :: ovd10   !! (largest floating point number) / 10.

    real(wp) :: evc(8) !! Array used for output of variables EEPS2 to EROV10 in
                               !! common block DIVAEV.

    common / divaev / eeps2, eept75, eovep2, ovtm75, ovd10, &
                      eeps10, eeps16, erov10

    equivalence (evc(1), eeps2)

    end module divaev_module
!*************************************************************************
