!*************************************************************************
!>
!  DZERO: find a zero of a function by reverse communication
!  (from MATH77, by Fred T. Krogh, JPL).
!
!  The state of a search is held in a [[dzero_state]] variable, so any
!  number of searches can be in progress at the same time.
!
!### Original Copyright
!
!  Copyright (c) 1996 California Institute of Technology, Pasadena, CA.
!  ALL RIGHTS RESERVED.
!  Based on Government Sponsored Research NAS7-03001.

    module dzero_module

    use diva_text, only: str
    use iso_fortran_env, only: output_unit
    use diva_constants, only: wp

    implicit none

    private

    type, public :: dzero_state
        !! Variables saved between the reverse communication calls of [[dzero]].
        private
        real(wp) :: div = 0.0_wp     !! if the interval is subdivided artificially, sets how much (`-xxmxo*div/(1+div)`)
        real(wp) :: fl = 0.0_wp      !! `f` of the previous iteration
        real(wp) :: flmfb = 0.0_wp   !! `ff - fl` of the previous iteration
        real(wp) :: fo = 0.0_wp      !! `f(xo)`
        integer  :: knkp(2) = 0      !! for each sign of `f` (1: `f <= 0`, 2: `f > 0`): decreased by 3 when the
                                     !! convergence is good, counted up when it is slow
        integer  :: ks = 0           !! -1 at first, 0 when `f` changes sign, else the number of times its sign has stayed the same
        integer  :: ktyp = 0         !! 1 if the last iterate came from interpolation, 0 if from an artificial subdivision
        integer  :: lmode = 2        !! the value of `mode` the last time in [[dzero]]
        integer  :: lnlp(2) = 0      !! for each sign of `f`: the state (0 to 5) of the classification of the
                                     !! convergence, see `lchg`; 5: noise limits the accuracy
        integer  :: rmode = 0  !! the MODE to be returned (2: converged, 3 to 6: see dzero)
        integer  :: np = 0           !! if > 0, the number of iterations until the diagnostic print stops
        real(wp) :: rnd = 0.0_wp     !! the largest relative difference between successive floating point numbers
        real(wp) :: small = 0.0_wp   !! `0.5 / (rnd * huge(1.0_wp))`
        real(wp) :: xl = 0.0_wp      !! `xx` of the previous iteration
        real(wp) :: xlmxb = 0.0_wp   !! `xx - xl` of the previous iteration
        real(wp) :: xo = 0.0_wp      !! the `x` on the other side of the zero from `xx`
        real(wp) :: xx = 0.0_wp      !! the current `x`: the last `x1` where `f` was computed
        real(wp) :: xxmxol = 0.0_wp  !! `xx - xo` (the length of the interval with the zero) of a previous iteration
        ! messages
        logical :: print = .true.          !! print the messages
        logical :: stop_on_fatal = .false. !! stop the program after a fatal error
        integer :: unit = output_unit      !! unit for the messages
        logical :: fatal = .false.         !! a fatal error has occurred
        character(len=:), allocatable :: last_msg !! the last message
    contains
        procedure, public :: set_message_options
        procedure, public :: fatal_error
        procedure, public :: last_message
    end type dzero_state

    public :: dzero

    contains
!*************************************************************************
!>
! Subroutine to find a bounded zero
!
!### Usage
!  Usage is as follows (of course, variations are possible.)
!  Somehow one has available X1, F1, X2, and F2 such
!  that F1 = F(X1), F2 = F(X2) and F1*F2 <= 0.
!  In addition, one should assign a value to TOL.
!
!```fortran
!     MODE = 0
! XXX call DZERO(X1,F1,X2,F2,MODE,TOL)
!     go to  (N1,N2,N3,N4,N5,N6), MODE
!  N1 COMPUTE  F1=F(X1)
!     go to XXX
!
!  N4 continue
!  N5 continue
!  N6 stop
!  N3 If you want to -- print results to note that error
!                       is too big.
!  N2 zero is found, do whatever you want to with it.
!```
!
!### History
!
!  * 2010-04-14 DZERO  Krogh  No discontinuity message if |F1-F2| small.
!  * 2010-04-12 DZERO  Krogh  Fixed KNKP to get discontinuity diagnostic.
!  * 2010-02-20 DZERO  Krogh  $G => $F for print out of iterations
!  * 2008-03-01 DZERO  Krogh  Minor change in diagnostic print.
!  * 2000-12-01 DZERO  Krogh  Removed unused variable C1P01.
!  * 1998-11-01 DZERO  Krogh  Set so errors stop less easily.
!  * 1998-11-01 DZERO  Krogh  For "mangle", INDIC replaced with MACT(3).
!  * 1996-03-30 DZERO  Krogh  Added external statement.
!  * 1995-11-09 DZERO  Krogh  Fixed so char. data at col. 72 is not ' '.
!  * 1994-11-11 DZERO  Krogh  Declared all vars.
!  * 1994-10-20 DZERO  Krogh  Changes to use M77CON
!  * 1994-09-08 DZERO  Krogh  Added CHGTYP code.
!  * 1993-04-27 DZERO  Krogh  Additions for Conversion to C.
!  * 1993-04-13 DZERO  Krogh  Minor change for new MESS.
!  * 1992-04-08 DZERO  Krogh  Unused label 400 removed.
!  * 1992-01-09 DZERO  Krogh  Moved calc. of XXMXO up (for error msg.)
!  * 1991-11-26 DZERO  Krogh  Converted to new error processor.
!  * 1988-08-14 DZERO  Krogh  Labels runumbered.
!  * 1988-03-07 DZERO  Krogh  Initial code.
!  * Algorithmic changes, vars. added to save stmt., Sept. 1987 by Krogh
!  * Modified for portability, April 1984 by Krogh.
!  * analysis and coding by Fred T.Krogh at the Jet Propulsion
!    Laboratory, Pasadena, Calif.  April 25, 1972.

    recursive subroutine DZERO(me, X1, F1, X2, F2, MODE, TOL)
      type(dzero_state), intent(inout) :: me

      integer, intent(inout) :: MODE !! is a parameter used for communication between this
                      !! subroutine and the user. (The user should set MODE
                      !! only to initialize it to 0 before the first call)
                      !!
                      !! * `=1` compute F(X1) and call $ZERO
                      !! * `=2` F(X1) is approximately 0, the iteration is finished
                      !!   and the error criterion is satisfied.
                      !! * `=3` same as MODE=2, except the error criterion can
                      !!   not be satisfied.
                      !! * `=4` apparently the function has a discontinuity
                      !!   between X1 and X2 -- No zero can be found
                      !! * `=5` F1*F2 was greater than zero on the first call, and an attempt
                      !!   to bound the zero on both sides have failed.
                      !! * `=6` fatal error -- $ZERO was called after mode was set >=2.
                      !!   If $ZERO is called again, the program will be stopped.
                      !!   (Unless MODE is set to 0)
                      !! * `<0` If MODE is set <0 and $ZERO is called, no action is taken
                      !!   except that print is turned on for -MODE calls to $ZERO.
                      !!   This print gives all values of X and F used in the iteration.
      real(wp), intent(inout) :: X1 !! independent variable
      real(wp), intent(inout) :: X2 !! second value of independent variable
      real(wp), intent(inout) :: F1 !! dependent variable --  initially   F1=F(X1).
                             !! When MODE=1 (or 5) the user is to compute F(X1) given X1
      real(wp), intent(inout) :: F2 !! F(X2) on the initial entry.  When MODE = 2-4, F2=F(X2) and
                             !! F1*F2 <= 0.
      real(wp), intent(in) :: TOL !! is the error tolerance:
                              !!
                              !! * `TOL>0` Iterate until values of X1 and X2 are known
                              !!   for which abs(X1-X2) <= tol and F1*F2 <= 0.
                              !! * `TOL<0` Iterate until a value of X1 is found for which
                              !!   abs(F1) <= abs(TOL).
                              !! * `TOL=0` Iterate until the zero is determined as
                              !!   precisely as possible.  MODE = 3 is impossible
                              !!   in this case.

    ! ************************* Usage of internal variables ****************
    !
    ! C0     Parameter = 0.
    ! C1     Parameter = 1.
    ! C1P25  Parameter = 1.25
    ! C2     Parameter = 2.
    ! C4     Parameter = 4.
    ! CP01   Parameter = 0.01
    ! CP125  Parameter = 1.25
    ! CP25   Parameter = 0.25
    ! CP5    Parameter = 0.5
    ! CP75   Parameter = 0.75
    ! CP99   Parameter = 0.99
    ! D1MACH Gets constants associated with floating point arithmetic.
    ! DFDXXX = (XXMXL/FFMFL) * (est. deriv. of f w.r.t. x at x = XX).  All
    !   derivatives are base on a second degree polynonial that interpolates
    !   the last three points generated.
    ! DFDXXX = (XXMXO/FFMFL) * (est. deriv. of f w.r.t. x at x = X0).
    ! DIV    If artificial subdivision of the interval is used, determines
    !   the amount of the sudivision.  (-XXMXOO * DIV / (1. + DIV))
    ! DXDFFF = (FFMFL/XXMXL) * (est. deriv. of x w.r.t. f at f = FF).
    ! DXDFFO = (FFMFO/XXMXL) * (est. deriv. of x w.r.t. f at f = FO).
    ! F1     (formal arg.) The last value of F computed, on return the value
    !   of F(X1).
    ! F2     (formal arg.) The other initial value provided for F.  Set to
    !   the value of F(X2) on returns.
    ! FDAT   Temporary storage for floating point values for messages.
    ! FF     Value of F1 after F is computed.
    ! FFDFO  FF / FO
    ! FFMFB  FFMFL + FLMFB = FF - value of FF 2 iterations back.
    ! FFMFL  FF - FL
    ! FL     Value of FF from the previous iteration.
    ! FLMFB  Value of FFMFL from the previous iteration
    ! FO     F(XO)
    ! I      Comments for LCHNG define how I is set.
    ! J      This is 1 if FF <= 0., and is 2 if FF > 0.
    ! KNKP   KNKP(J) (see J above) is decreased by 3 when there are signs of
    !   decent convergence.  It is counted up when convergence is slow.
    ! KS     =-1  initially,
    !        = 0  whenever F changes sign, otherwise
    !        = number of times the sign of F has remained the same
    ! KTYP   = 1 if interpolation was used to get the last iterate, = 0 if
    !   an artificial subdivision was used.
    ! LCHG  the J-th continuation in the data statement for LCHG below gives
    ! new states for the case when the state number is J-1.  State 0 is the
    ! initial state.  The I-th entry on a row gives the state for case on I
    ! as follows:  (TP is the ratio (new f) / (last f of same sign)
    !    I = 1   TP < 0.01
    !    I = 2   .01 <= TP < 1
    !    I = 3   TP = 1
    !    I = 4   1 < TP <= 4
    !    I = 5   TP > 4.
    ! States are as follows:
    !    0   initial state, or big increase, or small increase in state 0
    !    1   after big decrease, perhaps followed by small decreases
    !    2   after one or more small decreases from state 0
    !    3   one or more small increases from state 2
    !    4   one or more small decreases from state 3
    !    5   decision made that noise is a problem on this side of zero.
    ! LINIT  - the maximum number of iterations that can be taken with out
    !   getting a sign change in F.
    ! LMODE  The value of MODE the last time in this routine.
    ! LNLP
    ! MODE   (formal) See comments above.
    ! NP     If > 0, gives number of iterations till diagnostic print stops.
    ! QFM
    ! QXM
    ! RND    Largest relative difference between succesive floating point
    !   numbers.
    ! SMALL  .5 / (RND * largest floating point number)
    ! TOL    (Formal) See description above.
    ! TOLX   Actually tolerance required for accuracy in X.  Usually =
    !   max(TOL, XRND).  It can be cut by a factor of 2 for use in setting
    !   bounds on an acceptable interval.
    ! TP     Ordinarily the ratio (FF / prev. FF of the same sign.
    ! TP1    Used for temporary storage.
    ! X1     (Formal) Value of x where F is to be computed, and value
    !   returned for the zero after convergence.
    ! X2     (Formal) Initially other value of x where F is given.  After
    !   convergence gives the other closest x which gives an F of opposite
    !   sign from that given by x1.
    ! XL     Value of XX from the previous iteration.
    ! XLMXB  Value of XXMXL from the previous iteration.
    ! XO     Value of x on opposite side of the zero from the current x.
    ! XRND   Best accuracy that one could hope for based on the finite
    !   precision of floating point numbers.
    ! XX     Current x, the last value of X1 where F was computed.
    ! XXMXL  XX - XL
    ! XXMXO  XX - XO = length of interval in which 0 lies.
    ! XXMXOL Value of XXMXO from a previous iteration.

      integer J, I

      integer, parameter :: LINIT = -40

      integer LCHG(30)
      real(wp) FF, FFDFO
      real(wp) QFM, QXM, TP, TP1, XXMXO
      real(wp) XRND, TOLX
      real(wp) XXMXL, FFMFL, FFMFB
      real(wp) DXDFFF, DXDFFO, DFDXXX, DFDXXO

      real(wp), parameter :: C0 = 0.0_wp
      real(wp), parameter :: C1 = 1.0_wp
      real(wp), parameter :: C2 = 2.0_wp
      real(wp), parameter :: C4 = 4.0_wp
      real(wp), parameter :: C8 = 8.0_wp
      real(wp), parameter :: CP125 = 0.125_wp
      real(wp), parameter :: CP25 = 0.25_wp
      real(wp), parameter :: CP75 = 0.75_wp
      real(wp), parameter :: CP5 = 0.5_wp
      real(wp), parameter :: C1P25 = 1.25_wp
      real(wp), parameter :: CP01 = 0.01_wp
      real(wp), parameter :: CP001 = 0.001_wp
      real(wp), parameter :: CP99 = 0.99_wp
      real(wp), parameter :: C1P031 = 1.03125_wp
      real(wp) :: FDAT(4) !! values for the messages
!
      data LCHG /                                                       &
     &   1, 2, 0, 0, 0,                                                 &
     &   1, 1, 4, 5, 0,                                                 &
     &   1, 2, 3, 3, 0,                                                 &
     &   1, 4, 4, 3, 0,                                                 &
     &   1, 4, 5, 5, 0,                                                 &
     &   1, 5, 5, 5, 0 /

!
! INITIALIZE
!
    if (mode < 0) then
        ! turn on the diagnostic print for -mode calls
        me%np = -1 - mode
        return
    end if
    if (me%np > 0) then
        me%np = me%np - 1
        write (me%unit, '(A)') 'DZERO: x1 = ' // str(x1) // ', f1 = ' // str(f1) // &
            ', ktyp = ' // str(me%ktyp) // ', div = ' // str(me%div) // ', ks = ' // str(me%ks)
        if (mode == 0) write (me%unit, '(A)') 'DZERO: x2 = ' // str(x2) // ', f2 = ' // str(f2)
    end if
    if (mode /= 0) then
        if (me%lmode < 1) then
            call same_side()      ! still looking for a sign change
        else if (me%lmode == 1) then
            call next_iterate()   ! f has been computed for the last iterate
        else
            call bad_mode()       ! called with mode /= 1
        end if
        return
    end if

    if (me%rnd == c0) then
        me%rnd = epsilon(1.0_wp)
        me%small = cp5 / (me%rnd * huge(1.0_wp))
    end if
    me%xl = x2
    me%fl = f2
    call start()

    contains

        recursive subroutine start()
            !! start the search, with `(x1,f1)` and `(xl,fl)`
            tp = c1
            mode = 1
            me%rmode = 2
            me%xxmxol = c0
            me%knkp(1) = 0
            me%knkp(2) = 0
            me%lnlp(1) = 0
            me%lnlp(2) = 0
            me%ks = -1
            me%xx = x1
            ff = f1
            if (me%fl == 0) then
                x1 = me%xl
                f1 = me%fl
                call final_exit()
            else if (me%fl > 0) then
                if (ff < 0) then
                    call opposite_signs()
                else if (ff == 0) then
                    call zero_found()
                else
                    me%lmode = 0
                    call same_side()
                end if
            else
                if (ff < 0) then
                    me%lmode = 0
                    call same_side()
                else if (ff == 0) then
                    call zero_found()
                else
                    call opposite_signs()
                end if
            end if
        end subroutine start

        recursive subroutine same_side()
            !! take care of points on the same side of the zero
            ff = f1
            me%xx = x1
            tp = ff / me%fl
            if (tp <= c0) then
                ! found a sign change, or a zero
                call start()
                return
            end if
            me%lmode = me%lmode - 1
            if (me%lmode < linit) then
                ! can not find a sign change
                me%rmode = 5
                fdat(1) = me%xx
                fdat(2) = me%xl
                fdat(3) = ff
                fdat(4) = me%fl
                call final_exit()
                return
            end if
            if (tp > c1) then
                ff = me%fl
                me%xx = me%xl
                me%fl = f1
                me%xl = x1
            end if
            if (abs(ff) >= c8 * abs(me%fl - ff)) then
                tp = c8
            else
                tp = max(-cp25*real(me%lmode, wp), ff / (me%fl - ff))
            end if
            me%fl = ff
            me%xo = me%xl
            me%xl = me%xx
            if (me%xx == me%xo) me%xo = c1p031 * me%xx + sign(cp001, me%xx)
            me%xx = me%xx + tp * (me%xx - me%xo)
            x1 = me%xx
            mode = 1
        end subroutine same_side

        subroutine next_iterate()
            !! entry after computing f for the last iterate
            ff = f1
            tp = ff / me%fl
            if (tp == 0) then
                call zero_found()
            else if (tp > 0) then
                me%ks = me%ks + 1
                call classify()
            else
                tp = ff / me%fo
                me%ks = 0
                call opposite_signs()
            end if
        end subroutine next_iterate

        subroutine opposite_signs()
            !! `ff` and `fl` have opposite signs
            me%fo = me%fl
            me%xo = me%xl
            call classify()
        end subroutine opposite_signs

        subroutine classify()
            !! update the convergence state (see `lchg`), and test for convergence
            j = 1
            if (ff > c0) j = 2
            if (tp < c1) then
                i = 2
                if (tp < cp01) i = 1
                if (tp < cp99) then
                    me%knkp(j) = 0
                else
                    me%knkp(j) = me%knkp(j) + 1
                end if
            else
                if (tp == c1) then
                    i = 3
                else
                    i = 4
                    if (tp > c4) i = 5
                end if
                me%knkp(j) = me%knkp(j) + 1
            end if
            xxmxo = me%xx - me%xo
            me%lnlp(j) = lchg(5*me%lnlp(j) + i)
            if (me%lnlp(j) >= 4) then
                if (me%lnlp(3 - j) >= 4) then
                    ! noise on both sides of the zero
                    call converged()
                    return
                end if
            end if
            ! xxmxo gives the length of the interval inside which
            ! the zero is known to lie.
            if (c2 * abs(xxmxo) < abs(me%xxmxol)) then
                me%knkp(j) = max(0, me%knkp(1) - 3)
            end if
            me%xxmxol = xxmxo
            xrnd = me%rnd * (abs(me%xx) + abs(me%xo) + me%small)
            ! test for convergence
            if (.not. (tol >= 0)) then
                if (abs(ff) <= abs(tol)) then
                    call set_final()
                    return
                end if
            end if
            tolx = max(tol, xrnd)
            if (abs(xxmxo) > tolx) then
                call new_iterate()
            else
                call converged()
            end if
        end subroutine classify

        subroutine converged()
            !! convergence -- prepare for final exit
            if ((abs(xxmxo) > tol) .and. (tol /= c0)) then
                me%rmode = 3
                fdat(3) = tol
                if (xxmxo > 0) then
                    fdat(2) = me%xx
                    fdat(1) = me%xo
                else
                    fdat(1) = me%xx
                    fdat(2) = me%xo
                end if
            end if
            call set_final()
        end subroutine converged

        subroutine set_final()
            !! set final values for x1, f1, x2, and f2
            if (abs(ff) <= abs(me%fo)) then
                call finish()
            else
                f1 = me%fo
                x1 = me%xo
                call zero_found()
            end if
        end subroutine set_final

        subroutine zero_found()
            !! f is zero (or the final values have been chosen): the other end is the iterate
            me%fo = ff
            me%xo = me%xx
            call finish()
        end subroutine zero_found

        subroutine finish()
            !! set `x2`, `f2` and test for a discontinuity
            x2 = me%xo
            f2 = me%fo
            ! test for discontinuity
            if ((me%knkp(1) > 5) .or. (me%knkp(2) > 5)) then
                if (abs(f1 - f2) > me%rnd * max(x1, 1.0_wp)) then
                    me%rmode = 4
                    fdat(1) = me%xx
                end if
            end if
            call final_exit()
        end subroutine finish

        subroutine final_exit()
            !! set `mode` for the return; report a result other than convergence
            mode = me%rmode
            if (me%rmode <= 2) then
                me%lmode = mode
            else
                call message()
            end if
        end subroutine final_exit

        subroutine new_iterate()
            !! compute the next iterate
            xxmxl = me%xx - me%xl
            ffmfl = ff - me%fl
            ffdfo = abs(ff / me%fo)
            tolx = cp5 * tolx
            if (tp >= c1) then
                ! f not decreasing (or the first iterate): prepare to divide the interval
                tp = c1
                if (me%ks < 0) then
                    call secant()
                else if (me%ks > 0 .and. me%ktyp == 0) then
                    call divide_by_div()
                else
                    me%div = c2
                    call divide_by_div()
                end if
                return
            end if
            ! divide the interval if f has had the same sign for
            ! four or more times in succession
            if (me%ks == 4) then
                call slow()
                return
            else if (me%ks > 4) then
                call divide_by_div()
                return
            else if (me%flmfb == c0) then
                call slow()
                return
            end if
            ! determine if inverse quadratic interpolation is to be used
            ffmfb = ffmfl + me%flmfb
            if (ffmfb /= c0) then
                qfm = c1 - (ffmfl / me%flmfb) * (me%xlmxb / xxmxl)
                qxm = c1 - (xxmxl / me%xlmxb) * (me%flmfb / ffmfl)
                dxdfff = c1 + (ffmfl / ffmfb) * qfm
                dxdffo = dxdfff + c2 * ((me%fo - ff) / ffmfb) * qfm
                tp1 = xxmxl + me%xlmxb
                dfdxxx = c1 + (xxmxl / tp1) * qxm
                dfdxxo = dfdxxx + c2 * ((me%xo - me%xx) / tp1) * qxm
                tp1 = dxdfff * dfdxxx
                if (.not. ((tp1 <= cp25) .or. (tp1 >= c4))) then
                    tp1 = dxdffo * dfdxxo
                    if ((tp1 > cp25) .and. (tp1 < c4)) then
                        ! derivatives match up pretty well: inverse quadratic
                        tp1 = xxmxl * (qfm * (me%fl / ffmfb) - c1)
                        call interpolation_step()
                        return
                    end if
                end if
            end if
            ! derivatives do not match well enough
            if (me%ks == 0) then
                if (ffdfo < c1) then
                    me%div = cp5 * max(max(cp25, ffdfo), tp / (c1p25 - min(tp, c1)))
                    call divide()
                else if (ffdfo == c1) then
                    call secant()
                else
                    me%div = min(c4, cp5 * ffdfo)
                    call divide()
                end if
            else
                call slow()
            end if
        end subroutine new_iterate

        subroutine slow()
            !! slow convergence: divide the interval
            if ((me%ktyp == 0) .and. (tp >= cp75)) then
                call divide_by_div()
                return
            end if
            tp = c1 - tp
            if (tp <= ffdfo) then
                me%div = c2
            else
                ffdfo = ffdfo / tp
                me%div = cp125
            end if
            call divide_by_div()
        end subroutine slow

        subroutine divide_by_div()
            !! divide the interval using `div`, adjusted by the last change
            me%div = max(me%div, ffdfo)
            ! ktyp=0 if and only if the interval was divided (using div)
            ! on the last iteration
            if (me%ktyp == 0) me%div = me%div * (c1p25 / (c1p25 - tp))
            call divide()
        end subroutine divide_by_div

        subroutine divide()
            !! divide the interval as specified by div
            tp1 = -xxmxo * (me%div/(me%div+c1))
            me%ktyp = 0
            call step()
        end subroutine divide

        subroutine secant()
            !! interpolate with the secant method
            tp1 = -xxmxl
            call interpolation_step()
        end subroutine secant

        subroutine interpolation_step()
            !! finish an interpolation step (secant or inverse quadratic)
            tp1 = (ff/ffmfl) * tp1
            me%ktyp = 1
            call step()
        end subroutine interpolation_step

        subroutine step()
            !! exit to get f(x1)
            me%fl = ff
            me%flmfb = ffmfl
            me%xlmxb = xxmxl
            me%xl = me%xx
            ! compute x1, insuring that it is not too close to the ends of the interval
            me%xx = min(max(me%xl + tp1, min(me%xl, me%xo) + tolx), max(me%xl, me%xo) - tolx)
            x1 = me%xx
            me%lmode = mode
        end subroutine step

        subroutine bad_mode()
            !! a call to the subroutine has been made with mode /= 1
            fdat(1) = mode
            me%rmode = 6
            mode = 6
            call message()
        end subroutine bad_mode

        subroutine message()
            !! report a result other than convergence (`rmode` 3 to 6)
            character(len=:), allocatable :: text
            logical :: fatal
            fatal = .false.
            select case (me%rmode)
            case (3)
                text = 'the best bound for the zero is [' // str(fdat(1)) // ', ' // &
                       str(fdat(2)) // '], but the tolerance is ' // str(fdat(3)) // '.'
            case (4)
                text = 'apparent discontinuity in the function near x = ' // str(fdat(1)) // '.'
            case (5)
                text = 'can not find a sign change: x1 = ' // str(fdat(1)) // ', x2 = ' // &
                       str(fdat(2)) // ', f1 = ' // str(fdat(3)) // ', f2 = ' // str(fdat(4)) // '.'
            case default
                text = 'called with MODE = ' // str(nint(fdat(1))) // '.'
                fatal = .true.
            end select
            if (fatal) then
                me%last_msg = 'DZERO (fatal error): ' // text
                me%fatal = .true.
            else
                me%last_msg = 'DZERO: ' // text
            end if
            if (me%print) write (me%unit, '(A)') me%last_msg
            me%lmode = mode
            if (fatal .and. me%stop_on_fatal) stop
        end subroutine message

    end subroutine dzero
!*************************************************************************

!*************************************************************************
!>
!  Options for the messages: whether they are printed, whether the program
!  is stopped after a fatal error, and the unit.

    subroutine set_message_options(me, print, stop_on_fatal, unit)
        class(dzero_state), intent(inout) :: me
        logical, intent(in), optional :: print          !! print the messages?
        logical, intent(in), optional :: stop_on_fatal  !! stop the program after a fatal error?
        integer, intent(in), optional :: unit           !! unit for the messages
        if (present(print)) me%print = print
        if (present(stop_on_fatal)) me%stop_on_fatal = stop_on_fatal
        if (present(unit)) me%unit = unit
    end subroutine set_message_options

    logical function fatal_error(me)
        !! true if a fatal error has occurred
        class(dzero_state), intent(in) :: me
        fatal_error = me%fatal
    end function fatal_error

    function last_message(me) result(text)
        !! the last message
        class(dzero_state), intent(in) :: me
        character(len=:), allocatable :: text
        text = ''
        if (allocated(me%last_msg)) text = me%last_msg
    end function last_message
!*************************************************************************

    end module dzero_module
!*************************************************************************
