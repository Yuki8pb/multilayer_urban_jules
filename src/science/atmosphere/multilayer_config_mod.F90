!===============================================================================
! Module: multilayer_config_mod                                         !UTK7
!
! Description:
!
! This module defines the configuration parameters for the Multilayer
! Atmospheric Boundary Layer (MLABL) model implemented within JULES.
!
! The module stores user-defined namelist variables controlling the
! initialization and configuration of the multilayer atmosphere. These
! parameters are read once during model initialization and are subsequently
! accessed by the multilayer atmospheric solver.
!
! Current functionality:
!   - Initial boundary-layer temperature (t_bl_initial)
!   - Initial boundary-layer specific humidity (q_bl_initial)
!   - Initial zonal wind component (u_bl_initial)
!   - Initial meridional wind component (v_bl_initial)
!
! Future extensions may include:
!   - Vertical diffusion options
!   - Turbulent mixing scheme selection
!   - Eddy diffusivity (Kh/Km) options
!   - Boundary-layer initialization profiles
!   - Numerical solver controls
!   - Debugging and diagnostic switches
!
! Created by : Utkarsh Bhautmage
! Date       : 08-Aug-2026
!===============================================================================
MODULE multilayer_config_mod

USE um_types, ONLY : real_jlslsm

IMPLICIT NONE

!-----------------------------------------------------------------------
! Initial atmospheric state
!-----------------------------------------------------------------------
REAL(KIND=real_jlslsm), ALLOCATABLE :: z_bl(:)
REAL(KIND=real_jlslsm), ALLOCATABLE :: t_bl_initial(:)
REAL(KIND=real_jlslsm), ALLOCATABLE :: q_bl_initial(:)
REAL(KIND=real_jlslsm), ALLOCATABLE :: u_bl_initial(:)
REAL(KIND=real_jlslsm), ALLOCATABLE :: v_bl_initial(:)

!-----------------------------------------------------------------------
! Namelist definition
!-----------------------------------------------------------------------
NAMELIST /jules_multilayer/ &
     z_bl,         & 
     t_bl_initial, &
     q_bl_initial, &
     u_bl_initial, &
     v_bl_initial

END MODULE multilayer_config_mod
