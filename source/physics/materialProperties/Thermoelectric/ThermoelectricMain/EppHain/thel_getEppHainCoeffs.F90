!!****if* source/physics/materialProperties/Conductivity/ConductivityMain/EppHain/thel_getEppHainCoeffs
!!
!! NAME
!!
!!  thel_getEppHainCoeffs
!!
!! SYNOPSIS
!!
!!  call thel_getEppHainCoeffs(real(IN)  :: zbar,
!!                             real(IN)  :: chi,
!!                             real(OUT) :: betaCross)
!!
!! DESCRIPTION
!!
!! Computes the Epperlein-Haines thermoelectric coefficients (betaCross only).
!! Values are interpolated from Table IV from Epperlein & Haines, Phys. Fluids 29, 1029, 1986.
!!
!! ARGUMENTS
!!
!!   zbar          :   average ionization [unitless]
!!   chi           :   magnetization (omega*tau) [unitless]
!!   betaCross     :   cross component of Thermoelectric tensor (Nernst effect)
!!
!! SEE ALSO
!!
!!  Thermoelectric_fullState 
!!***

#include "constants.h"

  subroutine thel_getEppHainCoeffs(zbar, chi, betaCross)
    implicit none

    real, intent(in)  :: zbar, chi
    real, intent(out) :: betaCross

    real :: beta1pp, beta0pp, b2pp, b1pp, b0pp, delta

    real, dimension(15) :: zbar_tab, beta0pp_tab, b0pp_tab, b1pp_tab, b2pp_tab
    integer :: ii, ii1, ii2
    real :: coeffInterp

    !!! Tabulated coefficients (for beta_^):
    zbar_tab = (/ 1.,2.,3.,4.,5.,6.,7.,8.,10.,12.,14.,20.,30.,60.,1000. /)
    beta0pp_tab = (/ 2.54,4.4,3.77,3.43,3.20,3.05,2.92,2.82,2.7,2.62,2.55,2.43,2.31,2.26,2.15 /)
    b0pp_tab = (/ 2.87,2.43,1.46,1.06,8.48e-1,7.18e-1,6.29e-1,5.65e-1,4.86e-1,4.36e-1,4.01e-1,3.41e-1,2.94e-1,2.58e-1,2.19e-1 /)
    b1pp_tab = (/ 3.27,5.18,4.34,3.92,3.66,3.48,3.33,3.21,3.09,3.00,2.93,2.81,2.68,2.64,2.53 /)
    b2pp_tab = (/ 7.09,9.34,8.65,8.27,8.02,7.83,7.68,7.55,7.41,7.3,7.22,7.07,6.91,6.84,6.72 /)

    beta1pp = 1.5 !! Constant coeff so no need to tables.

    !! Keep constant if zbar is greater than upper table limit or smaller than lower limit
    if (zbar >= MAXval(zbar_tab)) then
       beta0pp = beta0pp_tab(SIZE(beta0pp_tab))
       b0pp    = b0pp_tab(SIZE(b0pp_tab))
       b1pp    = b1pp_tab(SIZE(b1pp_tab))
       b2pp    = b2pp_tab(SIZE(b2pp_tab))

    else if (zbar < minval(zbar_tab)) then
       beta0pp = beta0pp_tab(1)
       b0pp    = b0pp_tab(1)
       b1pp    = b1pp_tab(1)
       b2pp    = b2pp_tab(1)    

    else
       !! Locate zbar bounds in the table
       do ii=1,SIZE(zbar_tab)-1
          if ( (zbar>=zbar_tab(ii))  .and. (zbar<zbar_tab(ii+1)) ) then
             ii1 = ii
             ii2 = ii + 1
          end if
       end do

       coeffInterp = (zbar - zbar_tab(ii1))/(zbar_tab(ii2) - zbar_tab(ii1))
       beta0pp = beta0pp_tab(ii1) + coeffInterp*(beta0pp_tab(ii2) - beta0pp_tab(ii1))
       b0pp    = b0pp_tab(ii1) + coeffInterp*(b0pp_tab(ii2) - b0pp_tab(ii1))
       b1pp    = b1pp_tab(ii1) + coeffInterp*(b1pp_tab(ii2) - b1pp_tab(ii1))
       b2pp    = b2pp_tab(ii1) + coeffInterp*(b2pp_tab(ii2) - b2pp_tab(ii1))

    end if

    delta = chi**3 + b2pp*chi**2 + b1pp*chi + b0pp 
    betacross = (beta1pp*chi + beta0pp)/delta

  end subroutine thel_getEppHainCoeffs

