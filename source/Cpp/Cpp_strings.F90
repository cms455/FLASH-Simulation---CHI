!!****if* source/Cpp/cpp_strings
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
        type(C_ptr), intent(in) :: C_string ! target = intent(out)
        integer, intent(in), optional :: C_string_len  ! Max string length,
end subroutine Cpp_cStrPtr

subroutine Cpp_fStr(C_string, F_string)
      use iso_c_binding
#include "constants.h"
      character(len=1,kind=c_char), dimension(*) :: C_string
      character(len=:), allocatable, intent(INOUT) :: F_string
end subroutine Cpp_fStr
