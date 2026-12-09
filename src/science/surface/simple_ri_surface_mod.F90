!-----------------------------------------------------------------------
! Created by utkarsh7 on 12-May-2026  !UTK7
!-----------------------------------------------------------------------
!
!------------- MODULE: simple_ri_surface_mod ---------------------------
! Description:
! This module implements a simple Richardson number (Ri)-based
! surface layer turbulence scheme for estimating turbulent mixing,
! surface exchange coefficients, and sensible heat fluxes.
!
! The scheme uses wind shear and surface-to-air temperature
! differences to determine atmospheric stability and compute
! momentum and heat diffusivities using a first-order
! K-diffusion approach.
!
! This version is adapted for integration with JULES and uses
! the existing JULES wind-speed difference variable (vshr),
! consistent with the formulation used in FCDCH.
!
! This version is extended to estimate a diagnostic latent heat
! flux using the surface specific humidity (q_surf).
!
!-----------------------------------------------------------------------
!
!------------- SUBROUTINE SIMPLE_RI_SURFACE_POINT ----------------------
! Description:
! Computes turbulent momentum and heat diffusivities together with
! bulk transfer coefficients and diagnostic sensible and latent
! heat fluxes using a Richardson number dependent turbulence
! formulation.
!
! Inputs:
!   t_air, t_surf, q_air, q_surf, p_air, p_surf, z, z0m, z0h, vshr
!
! Outputs:
!   km, kh, cd, ch, ri, h_ri, le_ri
!
!-----------------------------------------------------------------------
MODULE simple_ri_surface_mod

USE um_types, ONLY: real_jlslsm

IMPLICIT NONE
PRIVATE
PUBLIC :: simple_ri_surface_point

! Physical constants
REAL(KIND=real_jlslsm), PARAMETER :: g     = 9.81      ! Gravity (m s-2)
REAL(KIND=real_jlslsm), PARAMETER :: kappa = 0.4       ! von Karman constant (-)
REAL(KIND=real_jlslsm), PARAMETER :: rd    = 287.05    ! Rd, Gas constant (J kg-1 K-1)
REAL(KIND=real_jlslsm), PARAMETER :: cp    = 1004.0    ! Specific heat of air (J kg-1 K-1)
REAL(KIND=real_jlslsm), PARAMETER :: rho   = 1.2       ! Air density (kg m-3)
REAL(KIND=real_jlslsm), PARAMETER :: lv    = 2.5E6     ! Latent heat of vaporization (J kg-1)
REAL(KIND=real_jlslsm), PARAMETER :: p0    = 100000.0  ! Surface pressure 1000 hPa
REAL(KIND=real_jlslsm), PARAMETER :: rd_cp = rd/cp     ! Rd/Cp


! Louis/UM-type unstable constants
REAL(KIND=real_jlslsm), PARAMETER :: g0 = 10.0
REAL(KIND=real_jlslsm), PARAMETER :: dm = 10.0

CONTAINS

SUBROUTINE simple_ri_surface_point( &
    t_air, t_surf, q_air, q_surf, z, p_air, p_surf, z0m, z0h, vshr, &
    km, kh, cd, ch, ri, h_ri, le_ri)

IMPLICIT NONE

!-------------------------------------------------------------------
! INPUTS
!-------------------------------------------------------------------
REAL(KIND=real_jlslsm), INTENT(IN) :: t_air   ! Air temperature at lowest level (K)
REAL(KIND=real_jlslsm), INTENT(IN) :: t_surf  ! Surface temperature (K)
REAL(KIND=real_jlslsm), INTENT(IN) :: q_air   ! Air specific humidity at lowest level (kg kg-1)
REAL(KIND=real_jlslsm), INTENT(IN) :: q_surf  ! Surface specific humidity (kg kg-1)
REAL(KIND=real_jlslsm), INTENT(IN) :: z       ! Height of lowest level (m)
REAL(KIND=real_jlslsm), INTENT(IN) :: z0m     ! Roughness length for momentum (m)
REAL(KIND=real_jlslsm), INTENT(IN) :: z0h     ! Roughness length for heat and moisture (m)
REAL(KIND=real_jlslsm), INTENT(IN) :: vshr    ! Wind-speed difference (m s-1)
REAL(KIND=real_jlslsm), INTENT(IN) :: p_air   ! Air pressure at lowest level (Pa)
REAL(KIND=real_jlslsm), INTENT(IN) :: p_surf  ! Surface pressure (Pa)

!-------------------------------------------------------------------
! OUTPUTS
!-------------------------------------------------------------------
REAL(KIND=real_jlslsm), INTENT(OUT) :: km     ! Momentum diffusivity (m2 s-1)
REAL(KIND=real_jlslsm), INTENT(OUT) :: kh     ! Heat/moisture diffusivity (m2 s-1)
REAL(KIND=real_jlslsm), INTENT(OUT) :: cd     ! Bulk drag coefficient for momentum (-)
REAL(KIND=real_jlslsm), INTENT(OUT) :: ch     ! Bulk transfer coefficient for heat/moisture (-)
REAL(KIND=real_jlslsm), INTENT(OUT) :: ri     ! Bulk Richardson number (-)
REAL(KIND=real_jlslsm), INTENT(OUT) :: h_ri   ! Diagnostic sensible heat flux (W m-2)
REAL(KIND=real_jlslsm), INTENT(OUT) :: le_ri  ! Diagnostic latent heat flux (W m-2)

!-------------------------------------------------------------------
! LOCAL VARIABLES
!-------------------------------------------------------------------
REAL(KIND=real_jlslsm) :: dz           ! Effective layer depth (m)
REAL(KIND=real_jlslsm) :: wind         ! Effective wind speed (m s-1)
REAL(KIND=real_jlslsm) :: dqdz         ! Specific humidity gradient (kg kg-1 m-1)
REAL(KIND=real_jlslsm) :: shear        ! Vertical shear magnitude (s-1)
REAL(KIND=real_jlslsm) :: lambda_m     ! Mixing length for momentum (m)
REAL(KIND=real_jlslsm) :: lambda_h     ! Mixing length for heat/moisture (m)
REAL(KIND=real_jlslsm) :: fri          ! Stability correction function (-)
REAL(KIND=real_jlslsm) :: theta_air    ! Air potential temperature (K)
REAL(KIND=real_jlslsm) :: theta_v_air  ! Virtual air potential temperature (K)
REAL(KIND=real_jlslsm) :: theta_surf   ! Surface potential temperature (K)
REAL(KIND=real_jlslsm) :: theta_v_surf ! Virtual surface potential temperature (K)
REAL(KIND=real_jlslsm) :: theta_v_mean ! Mean virtual potential temperature (K)
REAL(KIND=real_jlslsm) :: dtheta_v_dz  ! Virtul potential temperature gradient (K m-1)
REAL(KIND=real_jlslsm) :: dthetadz     ! Potential temperature gradient (K m-1)
REAL(KIND=real_jlslsm) :: rho_air      ! Air density


!-------------------------------------------------------------------
! BASIC GEOMETRY
!-------------------------------------------------------------------
dz = MAX(z, 1.0)

!-------------------------------------------------------------------
! EFFECTIVE WIND SPEED
!-------------------------------------------------------------------
wind = MAX(vshr, 0.1)

!-------------------------------------------------------------------
! VERTICAL SHEAR MAGNITUDE
!-------------------------------------------------------------------
shear = MAX(wind / dz, 1.0E-4)

!-------------------------------------------------------------------
! POTENTIAL TEMPERATURE
!-------------------------------------------------------------------
theta_air  = t_air  * (p0 / p_air)**rd_cp
theta_surf = t_surf * (p0 / p_surf)**rd_cp

!-------------------------------------------------------------------
! POTENTIAL TEMPERATURE GRADIENT
!-------------------------------------------------------------------
dthetadz = (theta_air - theta_surf) / dz

!-------------------------------------------------------------------
! VIRTUAL POTENTIAL TEMPERATURE
!-------------------------------------------------------------------
theta_v_air  = theta_air  * (1.0 + 0.61 * q_air)
theta_v_surf = theta_surf * (1.0 + 0.61 * q_surf)

theta_v_air  = MAX(theta_v_air,  200.0)
theta_v_surf = MAX(theta_v_surf, 200.0)

theta_v_mean = MAX(0.5 * (theta_v_air + theta_v_surf), 200.0)

!-------------------------------------------------------------------
! VIRTUAL POTENTIAL TEMPERATURE GRADIENT
! Positive dthetadz indicates stable conditions.
!-------------------------------------------------------------------
dtheta_v_dz = (theta_v_air - theta_v_surf) / dz

!-------------------------------------------------------------------
! SPECIFIC HUMIDITY GRADIENT
! Positive dqdz indicates air is moister than the surface.
!-------------------------------------------------------------------
dqdz = (q_air - q_surf) / dz

!-------------------------------------------------------------------
! BULK RICHARDSON NUMBER
!-------------------------------------------------------------------
ri = (g / theta_v_mean) * dtheta_v_dz / (shear * shear)

!-------------------------------------------------------------------
! STABILITY FUNCTION
!-------------------------------------------------------------------
IF (ri < 0.0) THEN
  ! Unstable conditions
  fri = 1.0 - (g0 * ri) / &
        (1.0 + dm * SQRT(ABS(ri)))
ELSE
  ! Stable conditions
  fri = 1.0 / (1.0 + &
        5.0 * ri)**2
END IF

! Prevent negative values
fri = MAX(fri, 0.0)

!-------------------------------------------------------------------
! MIXING LENGTH
! Below formulation Accounts for:
! Aerodynamic resistance implied by the log law.
! Naturally reduces mixing over smoother surfaces.
! Gives more realistic dependence on roughness length.
!-------------------------------------------------------------------
lambda_m = kappa * (dz + MAX(z0m,1.0E-6)) / &
           LOG((dz + MAX(z0m,1.0E-6)) / MAX(z0m,1.0E-6))

lambda_h = kappa * (dz + MAX(z0h,1.0E-6)) / &
           LOG((dz + MAX(z0h,1.0E-6)) / MAX(z0h,1.0E-6))

! Optional limiter for numerical stability
lambda_m = MIN(lambda_m, 100.0)
lambda_h = MIN(lambda_h, 100.0)

!-------------------------------------------------------------------
! EDDY DIFFUSIVITIES
!-------------------------------------------------------------------
km = lambda_m * lambda_m * shear * fri
kh = lambda_m * lambda_h * shear * fri

! Optional upper bounds
km = MIN(km, 200.0)
kh = MIN(kh, 200.0)

!-------------------------------------------------------------------
! BULK TRANSFER COEFFICIENTS (dimensionless)
!-------------------------------------------------------------------
cd = km / (wind * dz)
ch = kh / (wind * dz)

! Ensure non-negative coefficients
cd = MAX(cd, 0.0)
ch = MAX(ch, 0.0)

!-------------------------------------------------------------------
! DYNAMIC DENSITY CALCULATION
!-------------------------------------------------------------------
rho_air = p_air / (rd * t_air)

!-------------------------------------------------------------------
! DIAGNOSTIC SENSIBLE HEAT FLUX
! Positive upward when the surface is warmer than the air.
!-------------------------------------------------------------------
h_ri = - rho_air * cp * kh * dthetadz

! Limit unrealistic values
h_ri = MAX(MIN(h_ri, 1000.0), -1000.0)

!-------------------------------------------------------------------
! DIAGNOSTIC LATENT HEAT FLUX
! Positive upward when the surface is moister than the air.
!-------------------------------------------------------------------
le_ri = - rho_air * lv * kh * dqdz

! Limit unrealistic values
le_ri = MAX(MIN(le_ri, 2000.0), -2000.0)

END SUBROUTINE simple_ri_surface_point

END MODULE simple_ri_surface_mod
