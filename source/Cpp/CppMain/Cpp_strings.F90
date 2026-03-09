!!****if* source/Cpp/CppMain/cpp_strings
!!
!! NAME
!!   Cpp_[cf]Str
!! 
!!
!! SYNOPSIS
!!
!!
!! DESCRIPTION
!!    helper routines to convert to/from C char * arrays and fortran fixed length characters
!!   
!! NOTES
!! cStrPtr is intended to pass a char*[] back into C
!! fStr    is for taking a const char* argument from C to pass into further fortran routines
!!   
!!***

! Copy a Fortran string to an allocated C string pointer.
! If the C pointer is NULL, no action is taken. (Maybe auto allocate via libc call?)
! If the length is not passed, the C string must be at least: len(F_string)+1
! If the length is passed and F_string is too long, it is truncated.
! taken from https://fortranwiki.org/fortran/show/c_interface_module
subroutine Cpp_cStrPtr(F_string, C_string, C_string_len)
        use, intrinsic :: iso_c_binding
        character(len=*), intent(in) :: F_string
        type(C_ptr), intent(out) :: C_string ! target = intent(out)
        integer, intent(in), optional :: C_string_len  ! Max string length,
        ! INCLUDING THE TERMINAL NUL
        character(len=1,kind=C_char), dimension(:), pointer :: p_chars
        character(len=1,kind=C_char), parameter :: NUL = C_NULL_char
        integer :: i, strlen
        strlen = len(F_string)
        if (present(C_string_len)) then
            if (C_string_len <= 0) return
            strlen = min(strlen,C_string_len-1)
        end if
        if (.not. C_associated(C_string)) then
            return
        end if
        call C_F_pointer(C_string,p_chars,[strlen+1])
        forall (i=1:strlen)
                p_chars(i) = F_string(i:i)
        end forall
        p_chars(strlen+1) = NUL
end subroutine Cpp_cStrPtr

subroutine Cpp_fStr(C_string, F_string)
      !! takes in a C_string and formats it into something fortran likes
      use iso_c_binding
#include "constants.h"
      character(len=1,kind=c_char), dimension(*) :: C_string
      character(len=:), allocatable, intent(INOUT) :: F_string
      character(len=MAX_STRING_LENGTH) :: dummyStr
      character(len=1,kind=C_char), parameter :: NUL = C_NULL_char
      integer :: stringLen

      dummyStr = ""
      do i = 1, MAX_STRING_LENGTH
         if (C_string(i) == NUL) then
            stringLen = i-1
            exit
         endif
         dummyStr(i:i) = C_string(i)
      enddo

      F_string = trim(adjustl(dummyStr))

end subroutine Cpp_fStr
