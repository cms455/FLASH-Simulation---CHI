!!****if* source/physics/Diffuse/DiffuseMain/Unsplit/diff_saInit
!!
!! NAME
!!
!!  diff_saInit
!!
!!
!! SYNOPSIS
!!
!!  call diff_saInit()
!!
!! Description
!!
!!  Initializes local data for Unit Diffuse defined in Module diff_saData.
!!  All the variables here are initialized by calling the
!!  RuntimeParameters_get subroutine. These data variables are for
!!  Unit Scope ->  Diffuse.
!!
!! ARGUMENTS
!!
!!  none  
!!
!! PARAMETERS
!!
!!    diff_scaleFactThermSaTempDiff
!!        factor by which the solution is scaled.
!!    diff_scaleFactThermSaTime
!!        factor by which diffusion time step is scaled.
!!***

subroutine diff_saInit
  use RuntimeParameters_interface, ONLY: RuntimeParameters_get,RuntimeParameters_mapStrToInt
  use Logfile_interface, ONLY: Logfile_stamp
  use diff_saData, ONLY: diff_scaleFactThermSaTempDiff, &
       diff_scaleFactThermSaTime, &
       diff_eleDomainBC, diff_thetaImplct, diff_updEint, diff_xmax, diff_xmin
  use diff_saData, ONLY: diff_ionThetaImplct, diff_ionDomainBC
  use diff_saData, ONLY: diff_magxDomainBC, &
                         diff_magyDomainBC, diff_magzDomainBC
  use Diffuse_data, ONLY: diff_useEleCond, diff_anisoCondForEle
  use Diffuse_data, ONLY: diff_useIonCond
  use Grid_parabolicProblem
  use diff_saData, ONLY: diff_anisoCondForIon
  implicit none

#include "constants.h"
#include "Flash.h"

  character(len=MAX_STRING_LENGTH) :: xl_bcString,xr_bcString
  character(len=MAX_STRING_LENGTH) :: yl_bcString,yr_bcString
  character(len=MAX_STRING_LENGTH) :: zl_bcString,zr_bcString

  call RuntimeParameters_get('diff_scaleFactThermSaTempDiff',diff_scaleFactThermSaTempDiff)

  call RuntimeParameters_get('diff_scaleFactThermSaTime',diff_scaleFactThermSaTime)

  !get the boundary conditions stored as strings in the flash.par file

  ! Ion conduction
  call RuntimeParameters_get("diff_ionXlBoundaryType", xl_bcString)
  call RuntimeParameters_get("diff_ionXrBoundaryType", xr_bcString)
  call RuntimeParameters_get("diff_ionYlBoundaryType", yl_bcString)
  call RuntimeParameters_get("diff_ionYrBoundaryType", yr_bcString)
  call RuntimeParameters_get("diff_ionZlBoundaryType", zl_bcString)
  call RuntimeParameters_get("diff_ionZrBoundaryType", zr_bcString)

  !map the string boundary conditions to integer constants defined in constants.h
  call RuntimeParameters_mapStrToInt(xl_bcString,diff_ionDomainBC(1))
  call RuntimeParameters_mapStrToInt(xr_bcString,diff_ionDomainBC(2))
  call RuntimeParameters_mapStrToInt(yl_bcString,diff_ionDomainBC(3))
  call RuntimeParameters_mapStrToInt(yr_bcString,diff_ionDomainBC(4))
  call RuntimeParameters_mapStrToInt(zl_bcString,diff_ionDomainBC(5))
  call RuntimeParameters_mapStrToInt(zr_bcString,diff_ionDomainBC(6))

 
  ! Ele conduction
  call RuntimeParameters_get("diff_eleXlBoundaryType", xl_bcString)
  call RuntimeParameters_get("diff_eleXrBoundaryType", xr_bcString)
  call RuntimeParameters_get("diff_eleYlBoundaryType", yl_bcString)
  call RuntimeParameters_get("diff_eleYrBoundaryType", yr_bcString)
  call RuntimeParameters_get("diff_eleZlBoundaryType", zl_bcString)
  call RuntimeParameters_get("diff_eleZrBoundaryType", zr_bcString)

  !map the string boundary conditions to integer constants defined in constants.h
  call RuntimeParameters_mapStrToInt(xl_bcString,diff_eleDomainBC(1))
  call RuntimeParameters_mapStrToInt(xr_bcString,diff_eleDomainBC(2))
  call RuntimeParameters_mapStrToInt(yl_bcString,diff_eleDomainBC(3))
  call RuntimeParameters_mapStrToInt(yr_bcString,diff_eleDomainBC(4))
  call RuntimeParameters_mapStrToInt(zl_bcString,diff_eleDomainBC(5))
  call RuntimeParameters_mapStrToInt(zr_bcString,diff_eleDomainBC(6))


  ! magnetic diffusion
  call RuntimeParameters_get("diff_magxXlBoundaryType", xl_bcString)
  call RuntimeParameters_get("diff_magxXrBoundaryType", xr_bcString)
  call RuntimeParameters_get("diff_magxYlBoundaryType", yl_bcString)
  call RuntimeParameters_get("diff_magxYrBoundaryType", yr_bcString)
  call RuntimeParameters_get("diff_magxZlBoundaryType", zl_bcString)
  call RuntimeParameters_get("diff_magxZrBoundaryType", zr_bcString)

  !map the string boundary conditions to integer constants defined in constants.h
  call RuntimeParameters_mapStrToInt(xl_bcString,diff_magxDomainBC(1))
  call RuntimeParameters_mapStrToInt(xr_bcString,diff_magxDomainBC(2))
  call RuntimeParameters_mapStrToInt(yl_bcString,diff_magxDomainBC(3))
  call RuntimeParameters_mapStrToInt(yr_bcString,diff_magxDomainBC(4))
  call RuntimeParameters_mapStrToInt(zl_bcString,diff_magxDomainBC(5))
  call RuntimeParameters_mapStrToInt(zr_bcString,diff_magxDomainBC(6))

  call RuntimeParameters_get("diff_magyXlBoundaryType", xl_bcString)
  call RuntimeParameters_get("diff_magyXrBoundaryType", xr_bcString)
  call RuntimeParameters_get("diff_magyYlBoundaryType", yl_bcString)
  call RuntimeParameters_get("diff_magyYrBoundaryType", yr_bcString)
  call RuntimeParameters_get("diff_magyZlBoundaryType", zl_bcString)
  call RuntimeParameters_get("diff_magyZrBoundaryType", zr_bcString)

  !map the string boundary conditions to integer constants defined in constants.h
  call RuntimeParameters_mapStrToInt(xl_bcString,diff_magyDomainBC(1))
  call RuntimeParameters_mapStrToInt(xr_bcString,diff_magyDomainBC(2))
  call RuntimeParameters_mapStrToInt(yl_bcString,diff_magyDomainBC(3))
  call RuntimeParameters_mapStrToInt(yr_bcString,diff_magyDomainBC(4))
  call RuntimeParameters_mapStrToInt(zl_bcString,diff_magyDomainBC(5))
  call RuntimeParameters_mapStrToInt(zr_bcString,diff_magyDomainBC(6))

  call RuntimeParameters_get("diff_magzXlBoundaryType", xl_bcString)
  call RuntimeParameters_get("diff_magzXrBoundaryType", xr_bcString)
  call RuntimeParameters_get("diff_magzYlBoundaryType", yl_bcString)
  call RuntimeParameters_get("diff_magzYrBoundaryType", yr_bcString)
  call RuntimeParameters_get("diff_magzZlBoundaryType", zl_bcString)
  call RuntimeParameters_get("diff_magzZrBoundaryType", zr_bcString)

  !map the string boundary conditions to integer constants defined in constants.h
  call RuntimeParameters_mapStrToInt(xl_bcString,diff_magzDomainBC(1))
  call RuntimeParameters_mapStrToInt(xr_bcString,diff_magzDomainBC(2))
  call RuntimeParameters_mapStrToInt(yl_bcString,diff_magzDomainBC(3))
  call RuntimeParameters_mapStrToInt(yr_bcString,diff_magzDomainBC(4))
  call RuntimeParameters_mapStrToInt(zl_bcString,diff_magzDomainBC(5))
  call RuntimeParameters_mapStrToInt(zr_bcString,diff_magzDomainBC(6))


  call RuntimeParameters_get("diff_thetaImplct", diff_thetaImplct)
  call RuntimeParameters_get("diff_ionThetaImplct", diff_ionThetaImplct)

#ifdef FLASH_DIFFU_SUPPORTANISO
  call RuntimeParameters_get("diff_anisoCondForIon", diff_anisoCondForIon)

#ifdef TELE_VAR
     if (diff_anisoCondForEle .AND. .NOT. diff_useEleCond) then
        call Logfile_stamp("3T mode, ignoring diff_anisoCondForEle since diff_useEleCond is .FALSE." , '[diff_saInit]')
        diff_anisoCondForEle = .FALSE.
     end if
#else
     if (diff_anisoCondForEle) then
        call Logfile_stamp("No TELE variable, doing anisotropic 1T conduction. &
            Set diff_anisoCondForEle to .false. if you want isotropic 1T conduction" , '[diff_saInit]')
     end if
#endif

#ifdef TION_VAR
     if (diff_anisoCondForIon .AND. .NOT. diff_useIonCond) then
        call Logfile_stamp("3T mode, ignoring diff_anisoCondForIon since diff_useIonCond is .FALSE." , '[diff_saInit]')
        diff_anisoCondForIon = .FALSE.
     end if
#else
     if (diff_anisoCondForIon) then
        call Logfile_stamp("No TION variable, will ignore diff_anisoCondForIon" , '[diff_saInit]')
        diff_anisoCondForIon = .FALSE.
     end if
#endif

#endif

  call RuntimeParameters_get("diff_updEint",diff_updEint)

  call RuntimeParameters_get('xmin', diff_xmin)
  call RuntimeParameters_get('xmax', diff_xmax)

end subroutine diff_saInit
