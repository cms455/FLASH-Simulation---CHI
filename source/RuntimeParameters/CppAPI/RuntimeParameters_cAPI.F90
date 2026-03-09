Module RuntimeParameters_cAPI
   use iso_c_binding
   use Cpp_interface, only: Cpp_cStrPtr, Cpp_fStr

contains

subroutine rp_addReal(name, value) bind(C, name="rp_addReal")
        use RuntimeParameters_interface, ONLY: RuntimeParameters_add
        use, intrinsic :: iso_c_binding
        implicit none
        character(len=1,kind=c_char), dimension(*) :: name
        real(c_double), value, intent(in) :: value
        character(len=:), allocatable :: name_f
        real :: value_f
        call Cpp_fStr(name, name_f)
        call RuntimeParameters_add(name_f, value)
        return
end subroutine rp_addReal

subroutine rp_addInt(name, value) bind(C, name="rp_addInt")
        use RuntimeParameters_interface, ONLY: RuntimeParameters_add
        use, intrinsic :: iso_c_binding
        implicit none
        character(len=1,kind=c_char), dimension(*) :: name
        integer(c_int), value, intent(in) :: value
        character(len=:), allocatable :: name_f
        real :: value_f
        call Cpp_fStr(name, name_f)
        call RuntimeParameters_add(name_f, value)
        return
end subroutine rp_addInt

subroutine rp_addLog(name, value) bind(C, name="rp_addLog")
        use RuntimeParameters_interface, ONLY: RuntimeParameters_add
        use, intrinsic :: iso_c_binding
        implicit none
        character(len=1,kind=c_char), dimension(*) :: name
        logical(c_bool), value, intent(in) :: value
        character(len=:), allocatable :: name_f
        logical :: value_f
        call Cpp_fStr(name, name_f)
        call RuntimeParameters_add(name_f, value_f)
        return
end subroutine rp_addLog

subroutine rp_getReal(name, value) bind(C, name="rp_getReal")
        use RuntimeParameters_interface, ONLY: RuntimeParameters_get
        use, intrinsic :: iso_c_binding
        implicit none
        character(len=1,kind=c_char), dimension(*) :: name
        real(c_double), intent(OUT) :: value
        character(len=:), allocatable :: name_f
        real :: value_f
        call Cpp_fStr(name, name_f)
        call RuntimeParameters_get(name_f, value)
        return
end subroutine rp_getReal

subroutine rp_getInt(name, value) bind(C, name="rp_getInt")
        use RuntimeParameters_interface, ONLY: RuntimeParameters_get
        use, intrinsic :: iso_c_binding
        implicit none
        character(len=1,kind=c_char), dimension(*) :: name
        integer(c_int), intent(OUT) :: value
        character(len=:), allocatable :: name_f
        real :: value_f
        call Cpp_fStr(name, name_f)
        call RuntimeParameters_get(name_f, value)
        return
end subroutine rp_getInt

subroutine rp_getLog(name, value) bind(C, name="rp_getLog")
        use RuntimeParameters_interface, ONLY: RuntimeParameters_get
        use, intrinsic :: iso_c_binding
        implicit none
        character(len=1,kind=c_char), dimension(*) :: name
        logical(c_bool), intent(OUT) :: value
        character(len=:), allocatable :: name_f
        logical :: value_f
        call Cpp_fStr(name, name_f)
        call RuntimeParameters_get(name_f, value_f)
        value = value_f
        return
end subroutine rp_getLog

subroutine rp_getStr(name, value) bind(C, name="rp_getStr")
        use RuntimeParameters_interface, ONLY: RuntimeParameters_get
        use, intrinsic :: iso_c_binding
        implicit none
#include "constants.h"
        character(len=1,kind=c_char), dimension(*), intent(in) :: name
        type(c_ptr) :: value
        character(len=MAX_STRING_LENGTH) :: value_f
        character(len=:), allocatable :: name_f
        call Cpp_fStr(name, name_f)
        call RuntimeParameters_get(name_f, value_f)
        call Cpp_cStrPtr(value_f, value)
        return
end subroutine rp_getStr

subroutine rp_setStr(name, value) bind(C, name="rp_setStr")
        use RuntimeParameters_interface, ONLY : RuntimeParameters_set
        character(len=1,kind=c_char), dimension(*), intent(in) :: name, value
        character(len=:), allocatable :: name_f, value_f
        call Cpp_fStr(name, name_f)
        call Cpp_fStr(value, value_f)
        call RuntimeParameters_set(name_f, value_f)
end subroutine rp_setStr

subroutine rp_setReal(name, value) bind(C, name="rp_setReal")
        use RuntimeParameters_interface, ONLY : RuntimeParameters_set
        character(len=1,kind=c_char), dimension(*) :: name
        real            , intent(in) :: value
        character(len=:), allocatable :: name_f
        call Cpp_fStr(name, name_f)
        call RuntimeParameters_set(name_f, value)
end subroutine rp_setReal
        
subroutine rp_setInt(name, value) bind(C, name="rp_setInt")
        use RuntimeParameters_interface, ONLY : RuntimeParameters_set
        character(len=1,kind=c_char), dimension(*) :: name
        integer         , intent(in) :: value
        character(len=:), allocatable :: name_f
        call Cpp_fStr(name, name_f)
        call RuntimeParameters_set(name_f, value)
end subroutine rp_setInt   

subroutine rp_setLog(name, value) bind(C, name="rp_setLog")
        use RuntimeParameters_interface, ONLY : RuntimeParameters_set
        character(len=1,kind=c_char), dimension(*) :: name
        integer         , intent(in) :: value
        character(len=:), allocatable :: name_f
        logical :: val
        call Cpp_fStr(name, name_f)
        val = .false.
        if (value == 1) val = .true.
        call RuntimeParameters_set(name_f, val)
end subroutine rp_setLog   

subroutine rpc_getOpt(optString, hasValue, exists, optValue) bind(C, name="rpc_getOpt")
  implicit none

#include "constants.h"

  character(len=1,kind=c_char), dimension(*) :: optString
  integer(c_int), INTENT(IN) :: hasValue
  integer(c_int), INTENT(OUT) :: exists
  type(c_ptr) :: optValue

  character(len=:),  allocatable :: dummy
  character(len=20) :: optString_f
  character (len=MAX_STRING_LENGTH) :: optValue_f
  integer :: hasValue_f, exists_f

  hasValue_f = hasValue
  call Cpp_fStr(optString, dummy)
  optString_f = dummy
  call rp_getOpt(optString_f, hasValue_f, exists_f, optValue_f)
  call Cpp_cStrPtr(optValue_f, optValue)
  exists = exists_f
  return

end subroutine rpc_getOpt

subroutine rp_sync() bind(C,name="rp_sync")
      use RuntimeParameters_data, only : rp_globalMe 
      use RuntimeParameters_interface, only: RuntimeParameters_get, RuntimeParameters_bcast
      use Driver_data, only: dr_restart

      implicit none

      call RuntimeParameters_get('restart', dr_restart)
      if (rp_globalMe == MASTER_PE) then
         call RuntimeParameters_bcast ()
         call RuntimeParameters_get('restart', dr_restart)
      else
         call RuntimeParameters_bcast ()
         call RuntimeParameters_get('restart', dr_restart)
      endif

end subroutine rp_sync

end module RuntimeParameters_cAPI
