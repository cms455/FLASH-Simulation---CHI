subroutine rt_mgdEFromT(blockID, axis, trad, tradActual) bind(C, name="rt_mgdEFromT")
#include "constants.h"
      use RadTrans_interface, only: RadTrans_mgdEFromT
      use, intrinsic :: iso_c_binding
      implicit none

      integer(c_int), intent(IN) :: blockID
      integer(c_int), dimension(MDIM), intent(IN) :: axis
      real(c_double), intent(IN) :: trad
      real(c_double), intent(OUT), optional :: tradActual

      ! note axis+1 to get from 0-indexed to 1-indexed
      call RadTrans_mgdEFromT(blockID, axis+1, trad, tradActual)
end subroutine rt_mgdEFromT

subroutine rt_mgdUFromT(trad, urad) bind(C, name="rt_mgdUFromT")
#include "Flash.h"
#ifndef MGDR_NONREP_MAXLOCS
#define MGDR_NONREP_MAXLOCS 1
#endif
      use RadTrans_interface, only: RadTrans_mgdUFromT
      use, intrinsic :: iso_c_binding

      real(c_double), intent(IN) :: trad
      real(c_double), dimension(MGDR_NONREP_MAXLOCS), intent(OUT) :: urad

      call RadTrans_mgdUFromT(trad, urad)
end subroutine rt_mgdUFromT

subroutine rt_mgdSetBC(ig, bcTypes, bcValues, f, bcType, bcValue) bind(C,name="rt_mgdSetBC")
      use RadTrans_interface, only: RadTrans_mgdSetBc
      use, intrinsic :: iso_c_binding

      integer(c_int), intent(in) :: ig
      integer(c_int), optional, intent(in) :: bcTypes(6)
      real(c_double), optional, intent(in) :: bcValues(6)
      integer(c_int), optional, intent(in) :: f
      integer(c_int), optional, intent(in) :: bcType
      real(c_double), optional, intent(in) :: bcValue

      ! note ig+1 to get from 0-indexed to 1-indexed
      call RadTrans_mgdSetBc(ig+1, bcTypes, bcValues, f+1, bcType, bcValue)
end subroutine rt_mgdSetBC
