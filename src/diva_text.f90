!*************************************************************************
!>
!  Conversion of numbers to text, for messages.

    module diva_text

    use diva_constants, only: wp

    implicit none

    private

    interface str
        !! a number (or a list of numbers) as text
        module procedure str_int, str_real, str_ints, str_reals
    end interface str
    public :: str

    contains

    pure function str_int(i) result(s)
        !! an integer as text
        integer, intent(in) :: i  !! the integer
        character(len=:), allocatable :: s  !! the text
        character(len=24) :: buf
        write (buf, '(I0)') i
        s = trim(buf)
    end function str_int

    pure function str_real(x) result(s)
        !! a real as text, with enough digits to show the value exactly
        real(wp), intent(in) :: x  !! the real
        character(len=:), allocatable :: s  !! the text
        character(len=32) :: buf
        write (buf, '(G0)') x
        s = trim(adjustl(buf))
    end function str_real

    pure function str_ints(v) result(s)
        !! a list of integers as text, separated by spaces
        integer, intent(in) :: v(:)  !! the integers
        character(len=:), allocatable :: s  !! the text
        integer :: i
        s = ''
        do i = 1, size(v)
            if (i > 1) s = s // ' '
            s = s // str_int(v(i))
        end do
    end function str_ints

    pure function str_reals(v) result(s)
        !! a list of reals as text, separated by spaces
        real(wp), intent(in) :: v(:)  !! the reals
        character(len=:), allocatable :: s  !! the text
        integer :: i
        s = ''
        do i = 1, size(v)
            if (i > 1) s = s // ' '
            s = s // str_real(v(i))
        end do
    end function str_reals

    end module diva_text
!*************************************************************************
