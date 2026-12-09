!-----------------------------------------------------------------------
! Module: simple_ri_layer_mod
!
! Description:
! Computes Richardson-number based turbulent mixing coefficients
! between two adjacent atmospheric levels.
!
! This routine is intended for the internal atmospheric layers of the
! Multilayer Atmospheric Boundary-Layer (MLABL) / UCL component.
!
! It is distinct from simple_ri_surface_point(), which represents
! turbulent exchange between the land surface and the lowest
! atmospheric level.
!
! The routine calculates:
!
!   Ri  = Gradient Richardson number
!   Km  = Turbulent momentum diffusivity
!   Kh  = Turbulent heat/moisture diffusivity
!
! No surface exchange coefficients (Cd/Ch) or surface fluxes are
! calculated here.
!
! Created by : Utkarsh Bhautmage
! Date       : 13-Aug-2026
! Updated    : 18-Aug-2026
!-----------------------------------------------------------------------
MODULE simple_ri_layer_mod

USE um_types, ONLY : real_jlslsm

IMPLICIT NONE

PRIVATE
PUBLIC :: simple_ri_layer_point

!-----------------------------------------------------------------------
! Physical constants
!-----------------------------------------------------------------------
REAL(KIND=real_jlslsm), PARAMETER :: g     = 9.81       ! Gravity (m s-2)
REAL(KIND=real_jlslsm), PARAMETER :: kappa = 0.40       ! von Karman constant (-)

!-----------------------------------------------------------------------
! Louis/UM-type stability-function constants
!-----------------------------------------------------------------------
REAL(KIND=real_jlslsm), PARAMETER :: g0 = 10.0          ! Unstable stability coefficient (-)
REAL(KIND=real_jlslsm), PARAMETER :: dm = 10.0          ! Unstable stability parameter (-)

!-----------------------------------------------------------------------
! Numerical limits
!-----------------------------------------------------------------------
REAL(KIND=real_jlslsm), PARAMETER :: min_dz = 1.0E-3    ! Minimum layer separation (m)
REAL(KIND=real_jlslsm), PARAMETER :: min_shear = 1.0E-4 ! Minimum shear (s-1)
REAL(KIND=real_jlslsm), PARAMETER :: max_km = 200.0     ! Maximum Km (m2 s-1)
REAL(KIND=real_jlslsm), PARAMETER :: max_kh = 200.0     ! Maximum Kh (m2 s-1)

CONTAINS

!=======================================================================
! SUBROUTINE: SIMPLE_RI_LAYER_POINT
!
! Description:
! Computes Richardson-number based turbulent mixing coefficients
! between two adjacent atmospheric levels.
!
! Inputs:
!   t_lower, t_upper = temperature at lower/upper levels (K)
!   q_lower, q_upper = specific humidity at lower/upper levels (kg kg-1)
!   u_lower, u_upper = zonal wind at lower/upper levels (m s-1)
!   v_lower, v_upper = meridional wind at lower/upper levels (m s-1)
!   z_lower, z_upper = height of lower/upper levels (m)
!
! Outputs:
!   km = turbulent momentum diffusivity (m2 s-1)
!   kh = turbulent heat/moisture diffusivity (m2 s-1)
!   ri = gradient Richardson number (-)
!
!-----------------------------------------------------------------------
SUBROUTINE simple_ri_layer_point( &
    theta_lower, theta_upper, &
    q_lower, q_upper, &
    u_lower, u_upper, &
    v_lower, v_upper, &
    z_lower, z_upper, &
    km, kh, ri)

IMPLICIT NONE

!-----------------------------------------------------------------------
! INPUTS
!-----------------------------------------------------------------------
REAL(KIND=real_jlslsm), INTENT(IN) :: theta_lower    ! Pot. temperature at lower level (K)
REAL(KIND=real_jlslsm), INTENT(IN) :: theta_upper    ! Pot. temperature at upper level (K)

REAL(KIND=real_jlslsm), INTENT(IN) :: q_lower    ! Specific humidity at lower level (kg kg-1)
REAL(KIND=real_jlslsm), INTENT(IN) :: q_upper    ! Specific humidity at upper level (kg kg-1)

REAL(KIND=real_jlslsm), INTENT(IN) :: u_lower    ! Zonal wind at lower level (m s-1)
REAL(KIND=real_jlslsm), INTENT(IN) :: u_upper    ! Zonal wind at upper level (m s-1)

REAL(KIND=real_jlslsm), INTENT(IN) :: v_lower    ! Meridional wind at lower level (m s-1)
REAL(KIND=real_jlslsm), INTENT(IN) :: v_upper    ! Meridional wind at upper level (m s-1)

REAL(KIND=real_jlslsm), INTENT(IN) :: z_lower    ! Height of lower level above surface (m)
REAL(KIND=real_jlslsm), INTENT(IN) :: z_upper    ! Height of upper level above surface (m)

!-----------------------------------------------------------------------
! OUTPUTS
!-----------------------------------------------------------------------
REAL(KIND=real_jlslsm), INTENT(OUT) :: km        ! Turbulent momentum diffusivity (m2 s-1)
REAL(KIND=real_jlslsm), INTENT(OUT) :: kh        ! Turbulent heat/moisture diffusivity (m2 s-1)
REAL(KIND=real_jlslsm), INTENT(OUT) :: ri        ! Gradient Richardson number (-)

!-----------------------------------------------------------------------
! LOCAL VARIABLES
!-----------------------------------------------------------------------
REAL(KIND=real_jlslsm) :: dz                     ! Vertical separation between levels (m)
REAL(KIND=real_jlslsm) :: z_mid                  ! Midpoint height between levels (m)

REAL(KIND=real_jlslsm) :: theta_v_lower          ! Virtual potential temperature at lower level (K)
REAL(KIND=real_jlslsm) :: theta_v_upper          ! Virtual potential temperature at upper level (K)
REAL(KIND=real_jlslsm) :: theta_v_mean           ! Mean virtual potential temperature (K)

REAL(KIND=real_jlslsm) :: dthetav_dz             ! Vertical virtual potential temperature gradient (K m-1)

REAL(KIND=real_jlslsm) :: du_dz                  ! Vertical zonal wind gradient (s-1)
REAL(KIND=real_jlslsm) :: dv_dz                  ! Vertical meridional wind gradient (s-1)
REAL(KIND=real_jlslsm) :: shear                  ! Magnitude of horizontal wind shear (s-1)

REAL(KIND=real_jlslsm) :: lambda_m               ! Momentum mixing length (m)
REAL(KIND=real_jlslsm) :: lambda_h               ! Heat/moisture mixing length (m)

REAL(KIND=real_jlslsm) :: fri                    ! Richardson-number stability function (-)

!-----------------------------------------------------------------------
! 1. BASIC GEOMETRY
!
! The actual vertical separation is obtained from z_bl.
! This therefore supports both uniform and non-uniform vertical grids.
!-----------------------------------------------------------------------
dz = z_upper - z_lower
dz = MAX(dz, min_dz)

z_mid = 0.5 * (z_lower + z_upper)

!-----------------------------------------------------------------------
! 2. VIRTUAL POTENTIAL TEMPERATURE
!-----------------------------------------------------------------------
theta_v_lower = MAX(theta_lower * (1.0 + 0.61 * q_lower), 200.0)
theta_v_upper = MAX(theta_upper * (1.0 + 0.61 * q_upper), 200.0)

theta_v_mean = MAX(0.5 * (theta_v_lower + theta_v_upper), 200.0)

!-----------------------------------------------------------------------
! 3. VIRTUAL POTENTIAL TEMPERATURE GRADIENT
!-----------------------------------------------------------------------
dthetav_dz = (theta_v_upper - theta_v_lower) / dz

!-----------------------------------------------------------------------
! 4. VERTICAL WIND SHEAR
!-----------------------------------------------------------------------
du_dz = (u_upper - u_lower) / dz
dv_dz = (v_upper - v_lower) / dz

shear = SQRT(du_dz * du_dz + dv_dz * dv_dz)

! Prevent division by zero for very weak shear
shear = MAX(shear, min_shear)

!-----------------------------------------------------------------------
! 5. GRADIENT RICHARDSON NUMBER
!
! Ri > 0  : stable stratification
! Ri = 0  : neutral
! Ri < 0  : unstable stratification
!-----------------------------------------------------------------------
ri = (g / theta_v_mean) * dthetav_dz / (shear * shear)

!-----------------------------------------------------------------------
! 6. STABILITY CORRECTION
!-----------------------------------------------------------------------
IF (ri < 0.0) THEN
   !---------------------------------------------------------------
   ! Unstable conditions
   !---------------------------------------------------------------
   fri = 1.0 - (g0 * ri) / (1.0 + dm * SQRT(ABS(ri)))
ELSE
   !---------------------------------------------------------------
   ! Stable conditions
   !---------------------------------------------------------------
   fri = 1.0 / (1.0 + 5.0 * ri)**2
END IF

! Prevent negative stability function
fri = MAX(fri, 0.0)

!-----------------------------------------------------------------------
! 7. MIXING LENGTH
!
! For internal atmospheric layers, the surface roughness length is
! not used.
!
! The mixing length is based on the local midpoint height but is also
! limited by the local vertical separation. This is important when
! using the new non-uniform z_bl grid.
!
!-----------------------------------------------------------------------
lambda_m = kappa * MAX(z_mid, 1.0)

! Do not allow the mixing length to become larger than the local
! vertical separation.
lambda_m = MIN(lambda_m, dz)
lambda_h = lambda_m

! Additional numerical upper limit
lambda_m = MIN(lambda_m, 100.0)
lambda_h = MIN(lambda_h, 100.0)

!-----------------------------------------------------------------------
! 8. EDDY DIFFUSIVITIES
!
! K = l^2 |dU/dz| f(Ri)
!-----------------------------------------------------------------------
km = lambda_m * lambda_m * shear * fri
kh = lambda_m * lambda_h * shear * fri

!-----------------------------------------------------------------------
! 9. NUMERICAL UPPER LIMITS
!-----------------------------------------------------------------------
km = MIN(km, max_km)
kh = MIN(kh, max_kh)

!-----------------------------------------------------------------------
! 10. ENSURE NON-NEGATIVE DIFFUSIVITIES
!-----------------------------------------------------------------------
km = MAX(km, 0.0)
kh = MAX(kh, 0.0)

!-----------------------------------------------------------------------

END SUBROUTINE simple_ri_layer_point

END MODULE simple_ri_layer_mod
