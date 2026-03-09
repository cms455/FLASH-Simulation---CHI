Module Cpp_interface

   interface Cpp_cStrPtr
      subroutine Cpp_cStrPtr(F_string, C_string, C_string_len)
         use, intrinsic :: iso_c_binding
         character(len=*), intent(in) :: F_string
         type(C_ptr), intent(in) :: C_string ! target = intent(out)
         integer, intent(in), optional :: C_string_len  ! Max string length,
      end subroutine Cpp_cStrPtr
   end interface Cpp_cStrPtr

   interface Cpp_fStr
      subroutine Cpp_fStr(C_string, F_string)
         use iso_c_binding
         character(len=1, kind=c_char), dimension(*) :: C_string
         character(len=:), allocatable, intent(INOUT) :: F_string
      end subroutine Cpp_fStr
   end interface Cpp_fStr

end module Cpp_interface

