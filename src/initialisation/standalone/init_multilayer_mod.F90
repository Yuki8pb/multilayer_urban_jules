#if !defined(UM_JULES)
! *****************************COPYRIGHT**************************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT**************************************
!===============================================================================
! Module: init_multilayer_mod                                         !UTK7
!
! Description:
!
! Reads the Multilayer Atmospheric Boundary Layer (MLABL) namelist
! (/jules_multilayer/) from jules_multilayer.nml and stores the
! configuration variables in multilayer_config_mod.
!
! Created by : Utkarsh Bhautmage
! Date       : 08-Aug-2026
!===============================================================================
MODULE init_multilayer_mod

IMPLICIT NONE

CONTAINS

!===============================================================================
SUBROUTINE init_multilayer(nml_dir, bl_levels)
!===============================================================================
USE io_constants, ONLY : namelist_unit
USE string_utils_mod, ONLY : to_string
USE multilayer_config_mod, ONLY : jules_multilayer, z_bl, t_bl_initial, &
        q_bl_initial, u_bl_initial, v_bl_initial
USE logging_mod, ONLY : log_info, log_fatal
USE errormessagelength_mod, ONLY : errormessagelength

IMPLICIT NONE

!-----------------------------------------------------------------------
! Arguments
!-----------------------------------------------------------------------
INTEGER, INTENT(IN) :: bl_levels
CHARACTER(LEN=*), INTENT(IN) :: nml_dir

!-----------------------------------------------------------------------
! Local variables
!-----------------------------------------------------------------------
INTEGER :: ERROR
CHARACTER(LEN=errormessagelength) :: iomessage

!-----------------------------------------------------------------------
! Allocate multilayer atmospheric configuration
!-----------------------------------------------------------------------
ALLOCATE(z_bl(bl_levels))
ALLOCATE(t_bl_initial(bl_levels))
ALLOCATE(q_bl_initial(bl_levels))
ALLOCATE(u_bl_initial(bl_levels))
ALLOCATE(v_bl_initial(bl_levels))
! WRITE(*,*) 'DEBUG: bl_levels = ', bl_levels
! WRITE(*,*) 'DEBUG: SIZE(z_bl) = ', SIZE(z_bl)
! WRITE(*,*) 'DEBUG: SIZE(t_bl_initial) = ', SIZE(t_bl_initial)
! WRITE(*,*) 'DEBUG: SIZE(q_bl_initial) = ', SIZE(q_bl_initial)
! WRITE(*,*) 'DEBUG: SIZE(u_bl_initial) = ', SIZE(u_bl_initial)
! WRITE(*,*) 'DEBUG: SIZE(v_bl_initial) = ', SIZE(v_bl_initial)

!-----------------------------------------------------------------------
! Read the multilayer atmosphere namelist
!-----------------------------------------------------------------------
CALL log_info("init_multilayer", &
              "Reading JULES_MULTILAYER namelist...")

OPEN( namelist_unit,                                                &
      FILE=(TRIM(nml_dir)//'/'//'jules_multilayer.nml'),            &
      STATUS='old',                                                 &
      POSITION='rewind',                                            &
      ACTION='read',                                                &
      IOSTAT=ERROR,                                                 &
      IOMSG=iomessage )

IF (ERROR /= 0) THEN
   CALL log_fatal("init_multilayer",                                &
      "Error opening jules_multilayer.nml " //                      &
      "(IOSTAT=" // TRIM(to_string(ERROR)) //                       &
      " IOMSG=" // TRIM(iomessage) // ")" )
END IF


READ( namelist_unit,                                                &
      NML=jules_multilayer,                                         &
      IOSTAT=ERROR,                                                 &
      IOMSG=iomessage )

IF (ERROR /= 0) THEN
   CALL log_fatal("init_multilayer",                                &
      "Error reading namelist JULES_MULTILAYER " //                 &
      "(IOSTAT=" // TRIM(to_string(ERROR)) //                       &
      " IOMSG=" // TRIM(iomessage) // ")" )
END IF

CLOSE( namelist_unit,                                               &
       IOSTAT=ERROR,                                                &
       IOMSG=iomessage )

IF (ERROR /= 0) THEN
   CALL log_fatal("init_multilayer",                                &
      "Error closing jules_multilayer.nml " //                      &
      "(IOSTAT=" // TRIM(to_string(ERROR)) //                       &
      " IOMSG=" // TRIM(iomessage) // ")" )
END IF

END SUBROUTINE init_multilayer

END MODULE init_multilayer_mod

#endif
