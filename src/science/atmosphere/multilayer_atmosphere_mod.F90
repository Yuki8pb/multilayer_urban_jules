!------------------------------------------------------------------------
! Created by Utkarsh Bhautmage on 09-Jul-2026                     !UTK7
!------------------------------------------------------------------------
!
!------------- MODULE: multilayer_atmosphere_mod -------------------------
!
! Description:
!
! This module introduces a multilayer prognostic atmospheric boundary-layer
! column within JULES. Unlike the standard JULES configuration, where
! atmospheric variables are prescribed entirely from external forcing,
! this module stores and updates the near-surface atmospheric state
! prognostically.
!
! Version 3:
!
!   • Multilevel prognostic atmospheric boundary-layer column
!   • Explicit Euler time integration
!   • Surface sensible heat forcing
!   • Surface latent heat forcing
!   • Surface momentum forcing
!   • Vertical turbulent diffusion of heat
!   • Vertical turbulent diffusion of momentum
!   • Richardson-number-based calculation of Km and Kh
!   • Prognostic evolution of temperature, specific humidity,
!     and horizontal wind components (u and v)
!   • Turbulent sensible heat flux represented by H_bl
!   • Turbulent momentum fluxes represented by tauu_bl and tauv_bl
!   • Hydrostatic pressure update
!   • Consistent update of air density and potential temperature
!   • No horizontal advection
!
! Current implementation:
!
!   • Surface sensible heat flux from JULES provides the lower boundary
!     condition for the vertical sensible heat-flux profile H_bl.
!
!   • Surface latent heat flux from JULES provides the moisture forcing
!     for the prognostic specific-humidity field.
!
!   • Surface momentum stress from JULES is resolved into zonal and
!     meridional components and provides the lower boundary conditions
!     for tauu_bl and tauv_bl.
!
!   • Richardson number is calculated at the interfaces between
!     atmospheric levels to determine Km and Kh.
!
!   • Vertical turbulent sensible heat flux is calculated from Kh and
!     the vertical temperature gradient.
!
!   • Vertical turbulent momentum fluxes are calculated from Km and
!     the vertical gradients of u and v.
!
!   • Temperature, specific humidity and horizontal momentum tendencies
!     are calculated from the vertical divergence of their respective
!     turbulent fluxes.
!
!   • The prognostic atmospheric variables are updated explicitly using
!     the model timestep.
!
!   • The pressure profile is updated hydrostatically after the
!     temperature update.
!
!   • Air density and potential temperature are updated consistently
!     with the new temperature and pressure profiles.
!
! Array convention:
!
!   Atmospheric variables are stored for every land point and
!   atmospheric boundary-layer level.
!
!   Surface tiles exchange heat, moisture and momentum with a common
!   atmospheric column through the aggregated surface fluxes computed
!   by JULES.
!
!   Array dimensions:
!
!       (land point, vertical level)
!
!   Interface turbulent flux arrays:
!
!       H_bl     : sensible heat flux
!       LE_bl    : latent heat flux
!       tauu_bl  : zonal momentum flux
!       tauv_bl  : meridional momentum flux
!
! Future versions will include:
!
!   - Upper boundary relaxation
!   - Horizontal advection
!   - Non-local turbulent mixing
!   - Entrainment processes
!   - TKE-based turbulence closure
!   - Stability-dependent turbulent Prandtl number
!   - Additional urban-canopy effects
!
!-----------------------------------------------------------------------
MODULE multilayer_atmosphere_mod

USE um_types, ONLY : real_jlslsm
USE timestep_mod, ONLY : timestep
USE nlsizes_namelist_mod, ONLY : bl_levels
USE multilayer_config_mod, ONLY : z_bl, t_bl_initial, & 
        q_bl_initial, u_bl_initial, v_bl_initial
USE simple_ri_layer_mod, ONLY : simple_ri_layer_point

IMPLICIT NONE

PRIVATE

!=======================================================================
! Public routines
!=======================================================================
PUBLIC :: atmosphere_allocate
PUBLIC :: atmosphere_initialise
PUBLIC :: atmosphere_update
PUBLIC :: atmosphere_deallocate
PUBLIC :: atmosphere_is_allocated
PUBLIC :: atmosphere_is_initialised

!=======================================================================
! Physical constants
!=======================================================================
REAL(KIND=real_jlslsm), PARAMETER :: cp   = 1004.0_real_jlslsm     ! Specific heat of air at constant pressure (J kg-1 K-1)
REAL(KIND=real_jlslsm), PARAMETER :: rho0 = 1.225_real_jlslsm      ! Reference air density (kg m-3)
REAL(KIND=real_jlslsm), PARAMETER :: lv   = 2.50E6_real_jlslsm     ! Latent heat of vaporisation (J kg-1)
REAL(KIND=real_jlslsm), PARAMETER :: grav = 9.81_real_jlslsm       ! Acceleration due to gravity (m s-2)
REAL(KIND=real_jlslsm), PARAMETER :: rd   = 287.05_real_jlslsm     ! Gas constant for dry air (J kg-1 K-1)
REAL(KIND=real_jlslsm), PARAMETER :: rv   = 461.50_real_jlslsm     ! Gas constant for water vapour (J kg-1 K-1)

!=======================================================================
! For atmospheric grid definition
!=======================================================================
REAL(KIND=real_jlslsm), ALLOCATABLE :: dz_bl(:)               ! Thickness of atmospheric layers (m)

!=======================================================================
! Prognostic atmospheric state variables
!
! Dimensions:
!   (land_point, vertical level)
!=======================================================================
REAL(KIND=real_jlslsm), ALLOCATABLE :: t_bl(:,:)              ! Air temperature (K)
REAL(KIND=real_jlslsm), ALLOCATABLE :: tv_bl(:,:)             ! Virtual air temperature (K)
REAL(KIND=real_jlslsm), ALLOCATABLE :: q_bl(:,:)              ! Specific humidity (kg kg-1)
REAL(KIND=real_jlslsm), ALLOCATABLE :: u_bl(:,:)              ! Zonal wind component (m s-1)
REAL(KIND=real_jlslsm), ALLOCATABLE :: v_bl(:,:)              ! Meridional wind component (m s-1)

!=======================================================================
! Diagnostic atmospheric variables
!
! Dimensions:
!   (land_point, vertical level)
!=======================================================================
REAL(KIND=real_jlslsm), ALLOCATABLE :: rho_bl(:,:)            ! Air density (kg m-3)
REAL(KIND=real_jlslsm), ALLOCATABLE :: p_bl(:,:)              ! Air pressure (Pa)
REAL(KIND=real_jlslsm), ALLOCATABLE :: p_bl_z1(:)             ! Air pressure at lowest BL level z_bl(1) (Pa)
REAL(KIND=real_jlslsm), ALLOCATABLE :: theta_bl(:,:)          ! Potential temperature (K)
REAL(KIND=real_jlslsm), ALLOCATABLE :: theta_s_bl(:,:)        ! Dry static-energy temperature (K)

!=======================================================================
! Blending-height information
!=======================================================================
REAL(KIND=real_jlslsm), PARAMETER :: zb_fixed = 150.0_real_jlslsm
! Prescribed blending height (m); change to a value within z_bl range

REAL(KIND=real_jlslsm), ALLOCATABLE :: zb_land(:)
INTEGER, ALLOCATABLE :: k_bl_lower(:)
REAL(KIND=real_jlslsm), ALLOCATABLE :: zb_fraction(:)

! Atmospheric variables interpolated to the blending height
REAL(KIND=real_jlslsm), ALLOCATABLE :: t_bl_zb(:)
REAL(KIND=real_jlslsm), ALLOCATABLE :: q_bl_zb(:)
REAL(KIND=real_jlslsm), ALLOCATABLE :: u_bl_zb(:)
REAL(KIND=real_jlslsm), ALLOCATABLE :: v_bl_zb(:)

!=======================================================================
! Prognostic tendencies
!
! Dimensions:
!   (land_point, vertical level)
!=======================================================================
REAL(KIND=real_jlslsm), ALLOCATABLE :: dTdt(:,:)              ! Temperature tendency (K s-1)
REAL(KIND=real_jlslsm), ALLOCATABLE :: dQdt(:,:)              ! Humidity tendency (kg kg-1 s-1)
REAL(KIND=real_jlslsm), ALLOCATABLE :: dUdt(:,:)              ! Zonal wind tendency (m s-2)
REAL(KIND=real_jlslsm), ALLOCATABLE :: dVdt(:,:)              ! Meridional wind tendency (m s-2)

!=======================================================================
! Turbulent exchange coefficients
!
! Dimensions:
!   (land_point, vertical level)
!=======================================================================
REAL(KIND=real_jlslsm), ALLOCATABLE :: km_bl(:,:)             ! Eddy diffusivity for momentum (m2 s-1)
REAL(KIND=real_jlslsm), ALLOCATABLE :: kh_bl(:,:)             ! Eddy diffusivity for heat/moisture (m2 s-1)

!=======================================================================
! Turbulent fluxes
!
! Dimensions:
!   (land_point, vertical level)
!=======================================================================
! For BL levels
REAL(KIND=real_jlslsm), ALLOCATABLE :: H_bl(:,:)              ! Sensible heat flux (W m-2)
REAL(KIND=real_jlslsm), ALLOCATABLE :: LE_bl(:,:)             ! Latent heat flux (W m-2)
REAL(KIND=real_jlslsm), ALLOCATABLE :: tauu_bl(:,:)           ! Zonal momentum flux (N m-2)
REAL(KIND=real_jlslsm), ALLOCATABLE :: tauv_bl(:,:)           ! Meridional momentum flux (N m-2)

!=======================================================================
! Surface forcing supplied by JULES
!
! Dimensions:
!   (land point)
!
! These arrays receive the aggregated surface fluxes calculated by
! JULES and provide the lower boundary condition for the atmospheric
! column.
!=======================================================================
REAL(KIND=real_jlslsm), ALLOCATABLE :: shf_surf(:)            ! Surface sensible heat flux (W m-2)
REAL(KIND=real_jlslsm), ALLOCATABLE :: lhf_surf(:)            ! Surface latent heat flux (W m-2)
REAL(KIND=real_jlslsm), ALLOCATABLE :: taux_surf(:)           ! Surface zonal momentum flux (N m-2)
REAL(KIND=real_jlslsm), ALLOCATABLE :: tauy_surf(:)           ! Surface meridional momentum flux (N m-2)
REAL(KIND=real_jlslsm), ALLOCATABLE :: tau_surf(:)            ! Surface momentum flux (N m-2)

!=======================================================================
! Upper boundary forcing
!
! Dimensions:
!   (land point)
!
! These variables are supplied from the external forcing (e.g. ERA5)
! and are used to relax the uppermost atmospheric level.
!=======================================================================
REAL(KIND=real_jlslsm), ALLOCATABLE :: T_top(:)               ! Air temperature (K)
REAL(KIND=real_jlslsm), ALLOCATABLE :: Q_top(:)               ! Specific humidity (kg kg-1)
REAL(KIND=real_jlslsm), ALLOCATABLE :: U_top(:)               ! Zonal wind (m s-1)
REAL(KIND=real_jlslsm), ALLOCATABLE :: V_top(:)               ! Meridional wind (m s-1)

!=======================================================================
! Turbulence diagnostics
!
! Dimensions:
!   (land_point, vertical level)
!=======================================================================
REAL(KIND=real_jlslsm), ALLOCATABLE :: ri_bl(:,:)             ! Bulk Richardson number
REAL(KIND=real_jlslsm), ALLOCATABLE :: cd_bl(:,:)             ! Bulk drag coefficient
REAL(KIND=real_jlslsm), ALLOCATABLE :: ch_bl(:,:)             ! Bulk heat transfer coefficient
REAL(KIND=real_jlslsm), ALLOCATABLE :: ustar_bl(:,:)          ! Friction velocity (m s-1)
REAL(KIND=real_jlslsm), ALLOCATABLE :: lmo_bl(:,:)            ! Monin-Obukhov length (m)

!=======================================================================
! Module status
!=======================================================================
LOGICAL :: atmosphere_is_allocated   = .FALSE.                ! Allocation staus flag
LOGICAL :: atmosphere_is_initialised = .FALSE.                ! Initialisation staus flag

!-----------------------------------------------------------------------
! Atmosphere diagnostic timestep counter
!-----------------------------------------------------------------------
INTEGER :: atmosphere_ntimestep = 0
LOGICAL :: do_atmosphere_diagnostics = .FALSE.


!=======================================================================
! Begin procedures
!=======================================================================
CONTAINS
!=======================================================================
! Module procedures
!=======================================================================

!=======================================================================
! SUBROUTINE: atmosphere_allocate
!=======================================================================
!
! Description:
!
! Allocates all atmospheric boundary-layer arrays required by the
! prognostic atmospheric column model.
!
! One atmospheric column is stored for each land point.
!
! Array dimensions:
!
!   Prognostic/diagnostic variables:
!       (land_pts, bl_levels)
!
!   Surface forcing:
!       (land_pts)
!
! Inputs:
!
!   land_pts    Number of land points
!
!=======================================================================
SUBROUTINE atmosphere_allocate(land_pts)

IMPLICIT NONE

!-----------------------------------------------------------------------
! Input arguments
!-----------------------------------------------------------------------
INTEGER, INTENT(IN) :: land_pts      ! Number of land points

!-----------------------------------------------------------------------
! Prevent accidental double allocation
!-----------------------------------------------------------------------
IF (atmosphere_is_allocated) THEN
   WRITE(*,*)
   WRITE(*,*) 'multilayer_atmosphere_mod: Already allocated.'
   RETURN
END IF

!-----------------------------------------------------------------------
! Check input dimensions
!-----------------------------------------------------------------------
IF (land_pts <= 0) THEN
   WRITE(*,*) 'ERROR: atmosphere_allocate: land_pts must be positive.'
   STOP
END IF

!-----------------------------------------------------------------------
! Allocation of prognostic atmospheric BL variables
!-----------------------------------------------------------------------
!WRITE(*,*)
!WRITE(*,*) '=================================================='
!WRITE(*,*) ' Allocating prognostic atmospheric BL variables...'
!WRITE(*,*) '=================================================='
!WRITE(*,*)
!-----------------------------------------------------------------------
! Allocate atmospheric grid spacing
!-----------------------------------------------------------------------
ALLOCATE(dz_bl(bl_levels))              ! Atmospheric layer thickness (m)

!-----------------------------------------------------------------------
! Allocate prognostic atmospheric variables
!-----------------------------------------------------------------------
ALLOCATE(t_bl(land_pts, bl_levels))     ! Air temperature (K)
ALLOCATE(tv_bl(land_pts, bl_levels))    ! Virtual air temperature (K)
ALLOCATE(q_bl(land_pts, bl_levels))     ! Specific humidity (kg kg-1)
ALLOCATE(u_bl(land_pts, bl_levels))     ! Zonal wind component (m s-1)
ALLOCATE(v_bl(land_pts, bl_levels))     ! Meridional wind component (m s-1)

!-----------------------------------------------------------------------
! Allocate diagnostic atmospheric variables
!-----------------------------------------------------------------------
ALLOCATE(theta_bl(land_pts, bl_levels))   ! Potential temperature (K)
ALLOCATE(theta_s_bl(land_pts, bl_levels)) ! Dry static-energy temperature (K)
ALLOCATE(rho_bl(land_pts, bl_levels))     ! Air density (kg m-3)
ALLOCATE(p_bl(land_pts, bl_levels))       ! Air pressure (Pa)
ALLOCATE(p_bl_z1(land_pts))               ! Air pressure at lowest BL level z_bl(1) (Pa)

!-----------------------------------------------------------------------
! Allocate prognostic tendencies
!-----------------------------------------------------------------------
ALLOCATE(dTdt(land_pts, bl_levels))     ! Temperature tendency (K s-1)
ALLOCATE(dQdt(land_pts, bl_levels))     ! Humidity tendency (kg kg-1 s-1)
ALLOCATE(dUdt(land_pts, bl_levels))     ! Zonal wind tendency (m s-2)
ALLOCATE(dVdt(land_pts, bl_levels))     ! Meridional wind tendency (m s-2)

!-----------------------------------------------------------------------
! Allocate blending-height variables
!-----------------------------------------------------------------------
ALLOCATE(zb_land(land_pts))
ALLOCATE(k_bl_lower(land_pts))
ALLOCATE(zb_fraction(land_pts))

ALLOCATE(t_bl_zb(land_pts))
ALLOCATE(q_bl_zb(land_pts))
ALLOCATE(u_bl_zb(land_pts))
ALLOCATE(v_bl_zb(land_pts))

!-----------------------------------------------------------------------
! Allocate turbulent exchange coefficients
!-----------------------------------------------------------------------
ALLOCATE(km_bl(land_pts, bl_levels))    ! Momentum diffusivity (m2 s-1)
ALLOCATE(kh_bl(land_pts, bl_levels))    ! Heat/moisture diffusivity (m2 s-1)

!-----------------------------------------------------------------------
! Allocate turbulent fluxes
!-----------------------------------------------------------------------
! For BL levels
ALLOCATE(H_bl(land_pts, bl_levels+1))     ! Sensible heat flux (W m-2)
ALLOCATE(LE_bl(land_pts, bl_levels+1))    ! Latent heat flux (W m-2)
ALLOCATE(tauu_bl(land_pts, bl_levels+1))  ! Zonal momentum flux (N m-2)
ALLOCATE(tauv_bl(land_pts, bl_levels+1))  ! Meridional momentum flux (N m-2)

!-----------------------------------------------------------------------
! Allocate lower boundary forcing
!-----------------------------------------------------------------------
ALLOCATE(shf_surf(land_pts))            ! Surface sensible heat flux (W m-2)
ALLOCATE(lhf_surf(land_pts))            ! Surface latent heat flux (W m-2)
ALLOCATE(taux_surf(land_pts))           ! Surface zonal momentum flux (N m-2)
ALLOCATE(tauy_surf(land_pts))           ! Surface meridional momentum flux (N m-2)
ALLOCATE(tau_surf(land_pts))            ! Surface momentum flux (N m-2)

!-----------------------------------------------------------------------
! Allocate upper boundary forcing
!-----------------------------------------------------------------------
ALLOCATE(T_top(land_pts))               ! Upper boundary temperature (K)
ALLOCATE(Q_top(land_pts))               ! Upper boundary humidity (kg kg-1)
ALLOCATE(U_top(land_pts))               ! Upper boundary zonal wind (m s-1)
ALLOCATE(V_top(land_pts))               ! Upper boundary meridional wind (m s-1)

!-----------------------------------------------------------------------
! Allocate turbulence diagnostics
!-----------------------------------------------------------------------
ALLOCATE(ri_bl(land_pts, bl_levels))    ! Bulk Richardson number
ALLOCATE(cd_bl(land_pts, bl_levels))    ! Bulk drag coefficient
ALLOCATE(ch_bl(land_pts, bl_levels))    ! Bulk heat transfer coefficient
ALLOCATE(ustar_bl(land_pts, bl_levels)) ! Friction velocity (m s-1)
ALLOCATE(lmo_bl(land_pts, bl_levels))   ! Monin-Obukhov length (m)

!-----------------------------------------------------------------------
! Initialise all allocated arrays to zero
!-----------------------------------------------------------------------
tv_bl     = 0.0_real_jlslsm
theta_bl  = 0.0_real_jlslsm
theta_s_bl= 0.0_real_jlslsm
rho_bl    = 0.0_real_jlslsm
p_bl      = 0.0_real_jlslsm
p_bl_z1   = 0.0_real_jlslsm

zb_land     = zb_fixed
k_bl_lower  = 0
zb_fraction = 0.0_real_jlslsm

t_bl_zb   = 0.0_real_jlslsm
q_bl_zb   = 0.0_real_jlslsm
u_bl_zb   = 0.0_real_jlslsm
v_bl_zb   = 0.0_real_jlslsm

dTdt      = 0.0_real_jlslsm
dQdt      = 0.0_real_jlslsm
dUdt      = 0.0_real_jlslsm
dVdt      = 0.0_real_jlslsm

km_bl     = 0.0_real_jlslsm
kh_bl     = 0.0_real_jlslsm

H_bl      = 0.0_real_jlslsm
LE_bl     = 0.0_real_jlslsm

tauu_bl   = 0.0_real_jlslsm
tauv_bl   = 0.0_real_jlslsm

shf_surf  = 0.0_real_jlslsm
lhf_surf  = 0.0_real_jlslsm

taux_surf = 0.0_real_jlslsm
tauy_surf = 0.0_real_jlslsm

T_top     = 0.0_real_jlslsm
Q_top     = 0.0_real_jlslsm
U_top     = 0.0_real_jlslsm
V_top     = 0.0_real_jlslsm

ri_bl     = 0.0_real_jlslsm
cd_bl     = 0.0_real_jlslsm
ch_bl     = 0.0_real_jlslsm

ustar_bl  = 0.0_real_jlslsm
lmo_bl    = 0.0_real_jlslsm

!-----------------------------------------------------------------------
! Mark module as successfully allocated
!-----------------------------------------------------------------------
atmosphere_is_allocated = .TRUE.

!-----------------------------------------------------------------------
! Status message
!-----------------------------------------------------------------------
!WRITE(*,*)
!WRITE(*,*) '==============================================='
!WRITE(*,*) ' multilayer_atmosphere_mod successfully allocated'
!WRITE(*,*) '-----------------------------------------------'
!WRITE(*,*) ' Number of BL levels  = ', bl_levels
!WRITE(*,*) ' Number of land points = ', land_pts
!WRITE(*,*) '==============================================='
!WRITE(*,*)

END SUBROUTINE atmosphere_allocate



!=======================================================================
! SUBROUTINE: atmosphere_initialise
!=======================================================================
!
! Description:
!
! Initialises the prognostic atmospheric boundary-layer state from
! atmospheric variables prepared by the JULES interface.
!
! This routine intentionally knows nothing about the UM/JULES grid
! structure (i,j) or tile indexing. All mapping from the atmospheric
! grid to land points is performed outside this module.
!
! Version 1:
!
!   • Single atmospheric model level
!   • One atmospheric column per land point
!   • Thermodynamic variables initialised from JULES forcing
!   • Momentum initialised using temporary wind approximation
!   • Ready for future multilayer extension
!
!=======================================================================
SUBROUTINE atmosphere_initialise( &
     pstar_land,   &
     land_pts,     &
     land_index,   &
     t_i_length,   &
     t_j_length,   &
     t_bl_out,     &
     q_bl_out,     &
     u_bl_out,     &
     v_bl_out)

IMPLICIT NONE

!-----------------------------------------------------------------------
! Input arguments
!-----------------------------------------------------------------------
INTEGER, INTENT(IN) :: land_pts
INTEGER, INTENT(IN) :: land_index(land_pts)
INTEGER, INTENT(IN) :: t_i_length,t_j_length

REAL(KIND=real_jlslsm), INTENT(IN) :: pstar_land(land_pts)   ! Surface pressure

!-----------------------------------------------------------------------
! JULES prognostic atmospheric BL fields
!-----------------------------------------------------------------------
REAL(KIND=real_jlslsm), INTENT(INOUT) :: &
     t_bl_out(t_i_length,t_j_length,bl_levels), &
     q_bl_out(t_i_length,t_j_length,bl_levels), &
     u_bl_out(t_i_length,t_j_length,bl_levels), &
     v_bl_out(t_i_length,t_j_length,bl_levels)

!-----------------------------------------------------------------------
! Local variables
!-----------------------------------------------------------------------
INTEGER :: i
INTEGER :: j
INTEGER :: l
INTEGER :: k
INTEGER :: land_pts_local

REAL(KIND=real_jlslsm) :: tv_mean

!-----------------------------------------------------------------------
! Safety checks
!-----------------------------------------------------------------------
IF (.NOT. atmosphere_is_allocated) THEN
   WRITE(*,*)
   WRITE(*,*) 'ERROR: atmosphere_initialise called before atmosphere_allocate.'
   STOP
END IF

land_pts_local = SIZE(pstar_land)

IF (land_pts_local /= land_pts) THEN
   WRITE(*,*)
   WRITE(*,*) 'ERROR: atmosphere_initialise: inconsistent land-point count.'
   WRITE(*,*) 'land_pts argument = ', land_pts
   WRITE(*,*) 'pstar_land size   = ', land_pts_local
   STOP
END IF

!WRITE(*,*)
!WRITE(*,*) '======================================================'
!WRITE(*,*) ' Initialising prognostic atmospheric boundary layer...'
!WRITE(*,*) '======================================================'
!WRITE(*,*)


!-----------------------------------------------------------------------
! Initialise atmospheric state (T, q, u, v)
!-----------------------------------------------------------------------
DO l = 1, land_pts_local
   DO k = 1, bl_levels
      WRITE(*,*) 'Reading initial BL temperature from jules_multilayer.nml: Level', k
      t_bl(l,k) = t_bl_initial(k)
      WRITE(*,*) 'Reading initial BL specific humidity from jules_multilayer.nml: Level', k
      q_bl(l,k) = q_bl_initial(k)
      WRITE(*,*) 'Reading initial BL zonal wind component from jules_multilayer.nml: Level', k
      u_bl(l,k) = u_bl_initial(k)
      WRITE(*,*) 'Reading initial BL meridional wind component from jules_multilayer.nml: Level', k
      v_bl(l,k) = v_bl_initial(k)
      WRITE(*,*) '==============================================='
      WRITE(*,*)
   END DO
END DO


DO k = 1, bl_levels-1
   !------------------------------------------------------------
   ! Vertical separation between adjacent levels
   !------------------------------------------------------------
   dz_bl(k) = z_bl(k+1) - z_bl(k)

   IF (dz_bl(k) <= 0.0_real_jlslsm) THEN
      WRITE(*,*) 'ERROR: Invalid vertical spacing'
      WRITE(*,*) 'k       = ', k
      WRITE(*,*) 'z_lower = ', z_bl(k)
      WRITE(*,*) 'z_upper = ', z_bl(k+1)
      WRITE(*,*) 'dz      = ', dz_bl(k)
      STOP
   END IF
END DO

!---------------------------------------------------------------
! For the top/last level, use the spacing of the layer below
!---------------------------------------------------------------
dz_bl(bl_levels) = dz_bl(bl_levels-1)

!------------------------------------------------------------------
! Initialization of pressure at levels
!------------------------------------------------------------------
DO l = 1, land_pts_local
   !---------------------------------------------------------------
   ! Calculate virtual air temperature at each BL level
   !
   ! Tv = T * (1 + 0.61*q)
   !---------------------------------------------------------------
   DO k = 1, bl_levels
      tv_bl(l,k) = t_bl(l,k) * &
           (1.0_real_jlslsm + &
            0.61_real_jlslsm*q_bl(l,k))
   END DO
   !---------------------------------------------------------------
   ! Pressure at the lowest BL level
   !
   ! Estimate hydrostatic pressure at z_bl(1) from surface
   ! pressure and the initial lowest-level virtual temperature.
   !
   ! p(z) = pstar * EXP[-g*z/(Rd*Tv)]
   !---------------------------------------------------------------
   p_bl_z1(l) = pstar_land(l) * EXP( &
        -grav * z_bl(1) / &
        (rd * tv_bl(l,1)) )

   p_bl(l,1) = p_bl_z1(l)
   !---------------------------------------------------------------
   ! Hydrostatic pressure profile above the lowest BL level
   !
   ! dp/dz = -rho*g
   !
   ! rho = p/(Rd*Tv)
   !
   ! Therefore:
   !
   ! p(k) = p(k-1) * EXP[-g*dz/(Rd*Tv_mean)]
   !---------------------------------------------------------------
   DO k = 2, bl_levels
      tv_mean = 0.5_real_jlslsm * &
           (tv_bl(l,k-1) + tv_bl(l,k))

      p_bl(l,k) = p_bl(l,k-1) * EXP( &
           -grav * (z_bl(k) - z_bl(k-1)) / &
           (rd * tv_mean) )
   END DO
   !---------------------------------------------------------------
   ! Calculate density and potential temperature using the
   ! pressure at each individual BL level.
   !---------------------------------------------------------------
   DO k = 1, bl_levels
      ! Moist-air density using virtual temperature
      rho_bl(l,k) = p_bl(l,k) / &
           (rd * tv_bl(l,k))

      ! Dry-air potential temperature
      theta_bl(l,k) = t_bl(l,k) * &
           (100000.0_real_jlslsm / p_bl(l,k))**(rd/cp)
   END DO
END DO


DO k = 1, bl_levels
   WRITE(*,'(A,I3,A,F10.3)') &
        ' Air temperature (K) at level ', k, ' is = ', t_bl(1,k)
   WRITE(*,'(A,I3,A,F10.3)') &
        ' Virtual air temperature (K) at level ', k, ' is = ', tv_bl(1,k)
   WRITE(*,'(A,I3,A,F10.6)') &
        ' Specific humidity (kg/kg) at level ', k, ' is = ', q_bl(1,k)
   WRITE(*,'(A,I3,A,F10.3)') &
        ' Zonal wind component (m/s) at level ', k, ' is = ', u_bl(1,k)
   WRITE(*,'(A,I3,A,F10.3)') &
        ' Meridional wind component (m/s) at level ', k, ' is = ', v_bl(1,k)
   WRITE(*,'(A,I3,A,F10.3)') &
        ' Air pressure (Pa) at level ', k, ' is = ', p_bl(1,k)
   WRITE(*,*) '=============================================================='
   WRITE(*,*)
END DO

!-----------------------------------------------------------------------
! Initialise tendencies
!-----------------------------------------------------------------------
dTdt = 0.0_real_jlslsm
dQdt = 0.0_real_jlslsm
dUdt = 0.0_real_jlslsm
dVdt = 0.0_real_jlslsm

!-----------------------------------------------------------------------
! Initialise turbulence variables
!-----------------------------------------------------------------------
km_bl = 0.0_real_jlslsm
kh_bl = 0.0_real_jlslsm

ri_bl = 0.0_real_jlslsm
cd_bl = 0.0_real_jlslsm
ch_bl = 0.0_real_jlslsm

ustar_bl = 0.0_real_jlslsm
lmo_bl   = 0.0_real_jlslsm

!-----------------------------------------------------------------------
! Initialise turbulent fluxes
!-----------------------------------------------------------------------
H_bl    = 0.0_real_jlslsm
LE_bl   = 0.0_real_jlslsm

tauu_bl = 0.0_real_jlslsm
tauv_bl = 0.0_real_jlslsm

theta_s_bl = 0.0_real_jlslsm

!-----------------------------------------------------------------------
! Copy initial multilayer profiles to JULES prognostic arrays
!-----------------------------------------------------------------------
DO l = 1, land_pts_local
   j = (land_index(l)-1)/t_i_length + 1
   i = land_index(l) - (j-1)*t_i_length
   DO k = 1, bl_levels
      t_bl_out(i,j,k) = t_bl(l,k)
      q_bl_out(i,j,k) = q_bl(l,k)
      u_bl_out(i,j,k) = u_bl(l,k)
      v_bl_out(i,j,k) = v_bl(l,k)
   END DO
   ! Diagnostic for the first land point only
   IF (l == 1) THEN
      WRITE(*,*)
      WRITE(*,*) '===== INITIAL PROGNOSTIC FIELDS COPIED ====='
      WRITE(*,*) 'land_index = ', land_index(l)
      WRITE(*,*) 'i, j       = ', i, j

      WRITE(*,*) 'Internal module fields:'
      WRITE(*,*) 't_bl = ', t_bl(l,1)
      WRITE(*,*) 'q_bl = ', q_bl(l,1)
      WRITE(*,*) 'u_bl = ', u_bl(l,1)
      WRITE(*,*) 'v_bl = ', v_bl(l,1)

      WRITE(*,*) 'JULES prognostic fields:'
      WRITE(*,*) 't_bl_out = ', t_bl_out(i,j,1)
      WRITE(*,*) 'q_bl_out = ', q_bl_out(i,j,1)
      WRITE(*,*) 'u_bl_out = ', u_bl_out(i,j,1)
      WRITE(*,*) 'v_bl_out = ', v_bl_out(i,j,1)
      WRITE(*,*) '============================================'
   END IF
END DO

!-----------------------------------------------------------------------
! Calculate atmospheric variables at the blending height
!-----------------------------------------------------------------------
CALL atmosphere_interpolate_to_zb()

!-----------------------------------------------------------------------
! Mark module as successfully initialised
!-----------------------------------------------------------------------
atmosphere_is_initialised = .TRUE.

!-----------------------------------------------------------------------
! Status message
!-----------------------------------------------------------------------
WRITE(*,*)
WRITE(*,*) '================================================'
WRITE(*,*) 'multilayer_atmosphere_mod successfully initialised'
WRITE(*,*) '------------------------------------------------'
WRITE(*,*) ' Number of BL levels   = ', bl_levels
WRITE(*,*) ' Number of land points = ', land_pts_local
WRITE(*,*) '================================================'
WRITE(*,*)

END SUBROUTINE atmosphere_initialise



!=======================================================================
! SUBROUTINE: atmosphere_update
!
! Description:
!
! Updates the prognostic multilevel atmospheric boundary-layer state
! using the surface fluxes computed by JULES and the internally
! calculated vertical turbulent fluxes.
!
! Version 3:
!
!   • Multilevel atmospheric boundary layer
!   • Explicit Euler time integration
!   • Surface sensible heat flux forcing
!   • Surface latent heat flux forcing
!   • Surface momentum stress forcing
!   • Vertical turbulent transport of heat
!   • Vertical turbulent transport of momentum
!   • Richardson-number-based calculation of Km and Kh
!   • Prognostic evolution of T, q, u and v
!   • Hydrostatic pressure-profile update
!   • Consistent update of air density and potential temperature
!
! Current implementation:
!
!   • JULES surface sensible heat flux provides the lower boundary
!     condition for the vertically distributed sensible heat flux H_bl.
!
!   • JULES surface momentum stress is resolved into zonal and
!     meridional components and used as the lower boundary conditions
!     for the distributed momentum fluxes tauu_bl and tauv_bl.
!
!   • Vertical turbulent sensible heat flux is calculated from Kh and
!     the vertical temperature gradient.
!
!   • Vertical turbulent momentum fluxes are calculated from Km and
!     the vertical gradients of u and v.
!
!   • Temperature and momentum tendencies are calculated from the
!     vertical divergence of their corresponding turbulent fluxes.
!
!   • Moisture is evolved using the aggregated surface latent heat
!     flux supplied by JULES.
!
!   • The atmospheric prognostic variables are updated explicitly
!     using the model timestep.
!
!   • The pressure profile is updated hydrostatically after the
!     prognostic temperature update.
!
!   • Air density and potential temperature are updated consistently
!     with the updated temperature and pressure.
!
!   • The upper boundary turbulent fluxes are currently set to zero,
!     providing a zero-flux upper boundary condition.
!
! Future versions will include:
!
!   - Upper boundary relaxation
!   - Horizontal advection
!   - Non-local turbulent mixing
!   - Entrainment processes
!   - TKE-based turbulence closure
!   - Stability-dependent turbulent Prandtl number
!   - Additional urban-canopy effects
!
!=======================================================================
SUBROUTINE atmosphere_update( &
     land_pts,          &
     nsurft,            &
     surft_pts,         &
     surft_index,       &
     ftl_surft,         &
     fqw_surft,         &
     tau_surft,         &
     tile_frac,         &
     land_index,        &
     t_i_length,        &
     t_j_length,        &
     t_bl_out,          &
     q_bl_out,          &
     u_bl_out,          &
     v_bl_out)

IMPLICIT NONE

!-----------------------------------------------------------------------
! Input arguments
!-----------------------------------------------------------------------
INTEGER, INTENT(IN) :: land_pts
INTEGER, INTENT(IN) :: nsurft

INTEGER, INTENT(IN) :: surft_pts(nsurft)
INTEGER, INTENT(IN) :: surft_index(land_pts,nsurft)

INTEGER, INTENT(IN) :: land_index(land_pts)
INTEGER, INTENT(IN) :: t_i_length,t_j_length

REAL(KIND=real_jlslsm), INTENT(IN) :: ftl_surft(land_pts,nsurft)
REAL(KIND=real_jlslsm), INTENT(IN) :: fqw_surft(land_pts,nsurft)
REAL(KIND=real_jlslsm), INTENT(IN) :: tau_surft(land_pts,nsurft)
REAL(KIND=real_jlslsm), INTENT(IN) :: tile_frac(land_pts,nsurft)


!-----------------------------------------------------------------------
! Prognostic multilayer temperature field                       
!-----------------------------------------------------------------------
REAL(KIND=real_jlslsm), INTENT(INOUT) ::                            &
    t_bl_out(t_i_length, t_j_length, bl_levels)
REAL(KIND=real_jlslsm), INTENT(INOUT) ::                            &
    q_bl_out(t_i_length, t_j_length, bl_levels)
REAL(KIND=real_jlslsm), INTENT(INOUT) ::                            &
    u_bl_out(t_i_length, t_j_length, bl_levels)
REAL(KIND=real_jlslsm), INTENT(INOUT) ::                            &
    v_bl_out(t_i_length, t_j_length, bl_levels)


!-----------------------------------------------------------------------
! Local variables
!-----------------------------------------------------------------------
INTEGER :: n
INTEGER :: m
INTEGER :: k
INTEGER :: l
INTEGER :: i
INTEGER :: j

REAL(KIND=real_jlslsm) :: shf
REAL(KIND=real_jlslsm) :: lhf
REAL(KIND=real_jlslsm) :: tau

REAL(KIND=real_jlslsm) :: wind_speed
REAL(KIND=real_jlslsm) :: taux_surf
REAL(KIND=real_jlslsm) :: tauy_surf
REAL(KIND=real_jlslsm) :: tv_mean


!-----------------------------------------------------------------------
! Safety checks
!-----------------------------------------------------------------------
IF (.NOT. atmosphere_is_allocated) THEN
   WRITE(*,*)
   WRITE(*,*) 'ERROR: atmosphere_update called before atmosphere_allocate.'
   STOP
END IF

IF (.NOT. atmosphere_is_initialised) THEN
   WRITE(*,*)
   WRITE(*,*) 'ERROR: atmosphere_update called before atmosphere_initialise.'
   STOP
END IF


!-----------------------------------------------------------------------
! Atmosphere timestep counter and diagnostic control
!-----------------------------------------------------------------------
! Update diagnostic timestep counter                  
! Model timestep = 10 s
! Print diagnostics every 6 steps = 1 min
!-----------------------------------------------------------------------
atmosphere_ntimestep = atmosphere_ntimestep + 1
do_atmosphere_diagnostics = MOD(atmosphere_ntimestep,1) == 0


!-----------------------------------------------------------------------
! Initialise aggregated surface fluxes
!-----------------------------------------------------------------------
shf_surf = 0.0_real_jlslsm
lhf_surf = 0.0_real_jlslsm
tau_surf = 0.0_real_jlslsm


!-----------------------------------------------------------------------
! Aggregate tile surface fluxes to each land point
!-----------------------------------------------------------------------
DO n = 1, nsurft
   DO m = 1, surft_pts(n)
      l = surft_index(m,n)
!       IF (l == 1 .AND. do_atmosphere_diagnostics) THEN
!          WRITE(*,*)
!          WRITE(*,*) '=========== atmosphere_update =========='
!          WRITE(*,*) 'Tile (n)        = ', n
!          WRITE(*,*) 'tile_frac       = ', tile_frac(l,n)
!          WRITE(*,*) 'ftl_surft       = ', ftl_surft(l,n)
!          WRITE(*,*) 'fqw_surft       = ', fqw_surft(l,n)
!          WRITE(*,*) 'tau_surft       = ', tau_surft(l,n)
!          WRITE(*,*) 'SHF contribution= ', tile_frac(l,n) * cp * ftl_surft(l,n)
!          WRITE(*,*) 'LHF contribution= ', tile_frac(l,n) * fqw_surft(l,n)
!          WRITE(*,*) 'Tau contribution= ', tile_frac(l,n) * tau_surft(l,n)
!       END IF

      shf_surf(l) = shf_surf(l) + tile_frac(l,n) * cp * ftl_surft(l,n)
      lhf_surf(l) = lhf_surf(l) + tile_frac(l,n) * lv * fqw_surft(l,n)
      tau_surf(l) = tau_surf(l) + tile_frac(l,n) * tau_surft(l,n)

!       IF (l == 1 .AND. do_atmosphere_diagnostics) THEN
!          WRITE(*,*) 'Running SHF = ', shf_surf(l)
!          WRITE(*,*) 'Running LHF = ', lhf_surf(l)
!          WRITE(*,*) 'Running Tau = ', tau_surf(l)
!       END IF
   END DO
END DO


!-----------------------------------------------------------------------
! Update prognostic atmospheric state
!-----------------------------------------------------------------------
DO l = 1, land_pts
   !---------------------------------------------------------------
   ! Aggregated land-point surface forcing
   !---------------------------------------------------------------
   shf = shf_surf(l)
   lhf = lhf_surf(l)
   tau = tau_surf(l)

   !---------------------------------------------------------------
   ! Calculate Ri, Km and Kh at interfaces
   !---------------------------------------------------------------
   DO k = 1, bl_levels - 1
      CALL simple_ri_layer_point(        &        ! Variables here are used from the previous timestep
          theta_bl(l,k),theta_bl(l,k+1), &
          q_bl(l,k),       q_bl(l,k+1),  &
          u_bl(l,k),       u_bl(l,k+1),  &
          v_bl(l,k),       v_bl(l,k+1),  &
          z_bl(k),         z_bl(k+1),    &
          km_bl(l,k),      kh_bl(l,k),   &
          ri_bl(l,k))
   
      !------------------------------------------------------------
      ! DEBUG: experiment
      !------------------------------------------------------------
      !km_bl(l,k) = 0.5_real_jlslsm
      !kh_bl(l,k) = 0.5_real_jlslsm
   
      !------------------------------------------------------------
      ! DEBUG: Print turbulence quantities and gradients
      !------------------------------------------------------------
      IF (do_atmosphere_diagnostics) THEN
         WRITE(*,'(A,I8,A,I3,A,I3,A,ES18.8,A,ES18.8,A,ES18.8,A,ES18.8,A,ES18.8,A,ES18.8,A,ES18.8,A,ES18.8)') &    
            ' Timestep=', atmosphere_ntimestep, &
            ' l=', l, &
            ' k=', k, &
            ' Ri=', ri_bl(l,k), &
            ' Km=', km_bl(l,k), &
            ' Kh=', kh_bl(l,k), &
            ' dtheta_dz=', (theta_bl(l,k+1)-theta_bl(l,k)) / (z_bl(k+1)-z_bl(k)), &    ! From previous timestep
            ' dT_dz=', (t_bl(l,k+1)-t_bl(l,k)) / (z_bl(k+1)-z_bl(k))                   ! From previous timestep
      END IF
   END DO
  
   !---------------------------------------------------------------
   ! Calculate dry static-energy temperature at each BL level
   !
   !   theta_s = T + g*z/cp
   !
   ! This is the conserved dry static-energy variable used by
   ! the Richardson-number and turbulent heat-flux calculations.
   !---------------------------------------------------------------
   DO k = 1, bl_levels
      theta_s_bl(l,k) = t_bl(l,k) + grav * z_bl(k) / cp         ! Based on previous timestep t_bl
   END DO

   !---------------------------------------------------------------
   ! Distributed turbulent sensible heat flux
   !
   ! H_bl(l,k) is the flux at the interface between levels k and k+1.
   !
   ! The flux is calculated using the gradient of the conserved
   ! dry static-energy variable:
   !
   !   theta_s = T + g*z/cp
   !
   ! Therefore:
   !
   !   H = -rho * cp * Kh * d(theta_s)/dz
   !
   ! This is consistent with the scalar used by the turbulence
   ! closure and avoids using dT/dz independently of the conserved
   ! variable.
   !---------------------------------------------------------------
   H_bl(l,1) = shf

   DO k = 1, bl_levels - 1
!       H_bl(l,k+1) = -rho_bl(l,k) * cp * kh_bl(l,k) * &
!                      (t_bl(l,k+1)-t_bl(l,k)) / &
!                      (z_bl(k+1)-z_bl(k))
!  
!       H_bl(l,k+1) = -rho_bl(l,k) * cp * kh_bl(l,k) * &
!                      (theta_bl(l,k+1)-theta_bl(l,k)) / &
!                      (z_bl(k+1)-z_bl(k))
! 
      H_bl(l,k+1) = -rho_bl(l,k) * cp * kh_bl(l,k) * &
                     (theta_s_bl(l,k+1)-theta_s_bl(l,k)) / &
                     (z_bl(k+1)-z_bl(k))
    
      !------------------------------------------------------------
      ! DEBUG: Check components contributing to H_bl
      !------------------------------------------------------------
      IF (do_atmosphere_diagnostics) THEN
         !WRITE(*,*)
         WRITE(*,'(A,I8,A,I3,A,I3,A,ES18.8,A,ES18.8,A,ES18.8,A,ES18.8,A,ES18.8,A,ES18.8,A,ES18.8,A,ES18.8)') &
            ' Timestep=', atmosphere_ntimestep, &
            ' l=', l, &
            ' k=', k, &
            ' Kh=', kh_bl(l,k), &
            ' dtheta_s_dz=', (theta_s_bl(l,k+1)-theta_s_bl(l,k)) / &
                             (z_bl(k+1)-z_bl(k)), &
            ' dT_dz=', (t_bl(l,k+1)-t_bl(l,k)) / &
                      (z_bl(k+1)-z_bl(k)), &
            ' rho=', rho_bl(l,k), &
            ' H_calc=', -rho_bl(l,k)*cp*kh_bl(l,k) * &
                        (theta_s_bl(l,k+1)-theta_s_bl(l,k)) / &
                        (z_bl(k+1)-z_bl(k)), &
            ' H_bl=', H_bl(l,k+1), &
            ' theta_s_bl = ', theta_s_bl(l,k)         ! From previous timestep
      END IF
   END DO

   H_bl(l,bl_levels+1) = 0.0_real_jlslsm

   IF (do_atmosphere_diagnostics) THEN
      WRITE(*,*)
      WRITE(*,*) '============================================================'
      WRITE(*,*) 'DISTRIBUTED SENSIBLE HEAT FLUX'
      WRITE(*,*) 'Land point = ', l
      WRITE(*,*) 'Surface SHF = ', shf
      WRITE(*,*) '============================================================'

      DO k = 1, bl_levels
         WRITE(*,'(A,I4,A,F10.3,A,ES18.8,A,ES18.8)') &
            'Level ', k, ' z = ', z_bl(k), &
            ' m, H_lower = ', H_bl(l,k), &
            ' H_upper = ', H_bl(l,k+1)
      END DO
      WRITE(*,*) '============================================================'
   END IF

   !---------------------------------------------------------------
   ! Distributed turbulent latent heat flux
   !
   ! LE_bl(l,k) is the latent heat flux at the interface
   ! between levels k and k+1.
   !---------------------------------------------------------------
   LE_bl(l,1) = lhf

   DO k = 1, bl_levels - 1
      LE_bl(l,k+1) = -rho_bl(l,k) * lv * kh_bl(l,k) * &
                     (q_bl(l,k+1) - q_bl(l,k)) / &
                     (z_bl(k+1) - z_bl(k))
   END DO

   LE_bl(l,bl_levels+1) = 0.0_real_jlslsm

   !---------------------------------------------------------------
   ! Resolve scalar surface stress into horizontal components
   !
   ! tau is the scalar surface-stress magnitude.
   ! The lowest atmospheric-level wind defines the stress direction.
   !---------------------------------------------------------------
   wind_speed = SQRT( u_bl(l,1)**2 + v_bl(l,1)**2 )

   IF (wind_speed > 1.0e-12_real_jlslsm) THEN
      taux_surf = tau * u_bl(l,1) / wind_speed
      tauy_surf = tau * v_bl(l,1) / wind_speed
   ELSE
      taux_surf = 0.0_real_jlslsm
      tauy_surf = 0.0_real_jlslsm
   END IF

   !---------------------------------------------------------------
   ! Distributed turbulent momentum flux
   !
   ! tauu_bl(l,k) is the zonal momentum flux at the interface
   ! between levels k and k+1.
   !
   ! tauv_bl(l,k) is the meridional momentum flux at the interface
   ! between levels k and k+1.
   !---------------------------------------------------------------
   tauu_bl(l,1) = taux_surf
   tauv_bl(l,1) = tauy_surf
   !tauu_bl(l,1) = 0.0
   !tauv_bl(l,1) = 0.0

   DO k = 1, bl_levels - 1
      tauu_bl(l,k+1) = rho_bl(l,k) * km_bl(l,k) * &
                         (u_bl(l,k+1)-u_bl(l,k)) / &
                         (z_bl(k+1)-z_bl(k))

      tauv_bl(l,k+1) = rho_bl(l,k) * km_bl(l,k) * &
                         (v_bl(l,k+1)-v_bl(l,k)) / &
                         (z_bl(k+1)-z_bl(k))

      ! To check and debug
      !tauu_bl(l,k+1) = 0.0
      !tauv_bl(l,k+1) = 0.0

      !------------------------------------------------------------
      ! DEBUG: Momentum flux and wind
      !------------------------------------------------------------
      IF (do_atmosphere_diagnostics) THEN
         WRITE(*,'(A,I8,A,I3,A,I4)') &
            ' MOMENTUM: Timestep=', atmosphere_ntimestep, &
            ' l=', l, ' k=', k

         WRITE(*,'(A,ES14.6,A,ES14.6)') &
            '   taux_surf = ', tauu_bl(l,1), &
            '   tauv_surf = ', tauv_bl(l,1)
     
         WRITE(*,'(A,ES18.8,A,ES18.8)') &
               'tauu_lower = ', tauu_bl(l,k), &
               '   tauu_upper = ', tauu_bl(l,k+1)

         WRITE(*,'(A,ES18.8,A,ES18.8)') &
               'tauv_lower = ', tauv_bl(l,k), &
               '   tauv_upper = ', tauv_bl(l,k+1)
    
         WRITE(*,'(A,ES14.6,A,ES14.6)') &
            '   u_lower = ', u_bl(l,k), &
            '   u_upper = ', u_bl(l,k+1)

         WRITE(*,'(A,ES14.6,A,ES14.6)') &
            '   v_lower = ', v_bl(l,k), &
            '   v_upper = ', v_bl(l,k+1)

         WRITE(*,'(A,ES14.6,A,ES14.6)') &
            '   Km = ', km_bl(l,k), &
            '   rho = ', rho_bl(l,k)

         WRITE(*,'(A,ES14.6,A,ES14.6)') &
            '   du_dz = ', &
            (u_bl(l,k+1)-u_bl(l,k)) / &
            (z_bl(k+1)-z_bl(k)), &
            '   dv_dz = ', &
            (v_bl(l,k+1)-v_bl(l,k)) / &
            (z_bl(k+1)-z_bl(k))
         WRITE(*,*)
      END IF
   END DO

   !---------------------------------------------------------------
   ! Upper boundary condition
   !
   ! Assume zero turbulent momentum flux at the top of the
   ! multilayer boundary layer.
   !---------------------------------------------------------------
   tauu_bl(l,bl_levels+1) = 0.0_real_jlslsm
   tauv_bl(l,bl_levels+1) = 0.0_real_jlslsm

   
   !---------------------------------------------------------------
   ! Apply turbulent flux-divergence tendencies to all
   ! boundary-layer levels.
   !
   ! Temperature, moisture and momentum tendencies are calculated
   ! from the difference between the turbulent flux entering
   ! and leaving each atmospheric layer.
   !---------------------------------------------------------------
   DO k = 1, bl_levels
      !---------------------------------------------------------
      ! Tendencies
      !
      ! Update T, q, u, and v only for levels below the top
      ! atmospheric level.
      !
      ! k = bl_levels corresponds to 300 m and is held fixed.
      !---------------------------------------------------------
      IF (k < bl_levels) THEN
         !------------------------------------------------------------
         ! Temperature tendency
         !------------------------------------------------------------
         dTdt(l,k) = (H_bl(l,k) - H_bl(l,k+1)) / (rho_bl(l,k) * cp * dz_bl(k))
         t_bl(l,k) = t_bl(l,k) + timestep * dTdt(l,k)
   
         !------------------------------------------------------------
         ! Moisture tendency
         !------------------------------------------------------------
         dQdt(l,k) = (LE_bl(l,k) - LE_bl(l,k+1)) / (rho_bl(l,k) * lv * dz_bl(k))
         q_bl(l,k) = q_bl(l,k) + timestep * dQdt(l,k)

         !------------------------------------------------------------
         ! Zonal momentum tendency
         !------------------------------------------------------------
         dUdt(l,k) = (tauu_bl(l,k+1) - tauu_bl(l,k)) / (rho_bl(l,k) * dz_bl(k))
         u_bl(l,k) = u_bl(l,k) + timestep * dUdt(l,k)
         !------------------------------------------------------------
         ! Meridional momentum tendency
         !------------------------------------------------------------
         dVdt(l,k) = (tauv_bl(l,k+1) - tauv_bl(l,k)) / (rho_bl(l,k) * dz_bl(k))
         v_bl(l,k) = v_bl(l,k) + timestep * dVdt(l,k)
      ELSE              
         !------------------------------------------------------
         ! Fixed upper boundary condition for momentum.
         !
         ! u_bl and v_bl at 300 m retain their initialized
         ! values from the multilayer namelist.
         !------------------------------------------------------
         dTdt(l,k) = 0.0_real_jlslsm
         dQdt(l,k) = 0.0_real_jlslsm
         dUdt(l,k) = 0.0_real_jlslsm
         dVdt(l,k) = 0.0_real_jlslsm
      END IF


      IF (do_atmosphere_diagnostics) THEN
         WRITE(*,*) '============================================'
         WRITE(*,*) 'MULTILAYER ATMOSPHERE TENDENCIES'
         WRITE(*,*) 'l = ', l
         WRITE(*,'(A,I3,4ES18.8)') &
                 'k, dTdt, dQdt, dUdt, dVdt = ', k, &
                 dTdt(l,k), dQdt(l,k), dUdt(l,k), dVdt(l,k)
         WRITE(*,*) '============================================'
         WRITE(*,*) 'ftl_surft aggregated = ', shf
         WRITE(*,*) 'fqw_surft aggregated = ', lhf
         WRITE(*,*) 'tau_surft aggregated = ', tau
         WRITE(*,*) 'rho level 1 = ', rho_bl(l,1)
         WRITE(*,*) 'rho level 30 = ', rho_bl(l,30)
         WRITE(*,*) '============================================'
         !---------------------------------------------------------
         ! Momentum flux entering this layer
         !---------------------------------------------------------
         WRITE(*,*) '--- MOMENTUM FLUX ---'
         WRITE(*,'(A,ES18.8,A,ES18.8)') &
               'tauu_lower = ', tauu_bl(l,k), &
               '   tauu_upper = ', tauu_bl(l,k+1)

         WRITE(*,'(A,ES18.8,A,ES18.8)') &
               'tauv_lower = ', tauv_bl(l,k), &
               '   tauv_upper = ', tauv_bl(l,k+1)

         !---------------------------------------------------------
         ! Tendencies
         !---------------------------------------------------------
         WRITE(*,*) '--- TENDENCIES ---'
         WRITE(*,'(A,I3)') &
               'k = ', k

         WRITE(*,'(A,ES18.8)') &
               'dTdt = ', dTdt(l,k)

         WRITE(*,'(A,ES18.8)') &
               'dQdt = ', dQdt(l,k)

         WRITE(*,'(A,ES18.8)') &
               'dUdt = ', dUdt(l,k)

         WRITE(*,'(A,ES18.8)') &
               'dVdt = ', dVdt(l,k)

         !---------------------------------------------------------
         ! Wind after update
         !---------------------------------------------------------
         WRITE(*,*) '--- WIND ---'
         WRITE(*,'(A,ES18.8)') &
               'u = ', u_bl(l,k)

         WRITE(*,'(A,ES18.8)') &
               'v = ', v_bl(l,k)

         WRITE(*,'(A,ES18.8)') &
               'rho = ', rho_bl(l,k)

         WRITE(*,'(A,ES18.8)') &
               'dz  = ', dz_bl(k)
         WRITE(*,*) '============================================'
         WRITE(*,*)
      END IF 
   END DO


   DO k = 1, bl_levels-1
      IF (do_atmosphere_diagnostics) THEN
         ! U zero crossing
         IF (u_bl(l,k) * u_bl(l,k+1) < 0.0_real_jlslsm) THEN
            WRITE(*,*) ' '
            WRITE(*,*) '*** U ZERO CROSSING ***'
            WRITE(*,*) 'levels = ', k, k+1
            WRITE(*,*) 'z      = ', z_bl(k), z_bl(k+1)
            WRITE(*,*) 'U(k)   = ', u_bl(l,k)
            WRITE(*,*) 'U(k+1) = ', u_bl(l,k+1)
            WRITE(*,*) 'du_dz  = ', (u_bl(l,k+1)-u_bl(l,k)) / &
                                     (z_bl(k+1)-z_bl(k))
            WRITE(*,*) 'Km(k)  = ', km_bl(l,k)
            WRITE(*,*) 'taux_surf = ', tauu_bl(l,1)
            WRITE(*,*) 'tauv_surf = ', tauv_bl(l,1)
            WRITE(*,*) 'tauu_lower = ', tauu_bl(l,k)
            WRITE(*,*) 'tauu_upper = ', tauu_bl(l,k+1)
            WRITE(*,*) 'dUdt   = ', dUdt(l,k)
         END IF

         ! V zero crossing
         IF (v_bl(l,k) * v_bl(l,k+1) < 0.0_real_jlslsm) THEN
            WRITE(*,*) ' '
            WRITE(*,*) '*** V ZERO CROSSING ***'
            WRITE(*,*) 'levels = ', k, k+1
            WRITE(*,*) 'z      = ', z_bl(k), z_bl(k+1)
            WRITE(*,*) 'V(k)   = ', v_bl(l,k)
            WRITE(*,*) 'V(k+1) = ', v_bl(l,k+1)
            WRITE(*,*) 'dv_dz  = ', (v_bl(l,k+1)-v_bl(l,k)) / &
                                     (z_bl(k+1)-z_bl(k))
            WRITE(*,*) 'Km(k)  = ', km_bl(l,k)
            WRITE(*,*) 'taux_surf = ', tauu_bl(l,1)
            WRITE(*,*) 'tauv_surf = ', tauv_bl(l,1)
            WRITE(*,*) 'tauv_lower = ', tauv_bl(l,k)
            WRITE(*,*) 'tauv_upper = ', tauv_bl(l,k+1)
            WRITE(*,*) 'dVdt   = ', dVdt(l,k)
            WRITE(*,*) '============================================'
            WRITE(*,*)
         END IF
      END IF
   END DO


   !---------------------------------------------------------------
   ! Update hydrostatic pressure profile after updating
   ! prognostic atmospheric temperature t_bl.
   !
   ! p_bl(l,1) remains anchored to the hydrostatic pressure supplied
   ! by JULES at the lowest atmospheric level.
   !---------------------------------------------------------------
   p_bl(l,1) = p_bl_z1(l)
   
   !---------------------------------------------------------------
   ! Calculate virtual temperature from updated t_bl and q_bl
   !---------------------------------------------------------------
   DO k = 1, bl_levels
      tv_bl(l,k) = t_bl(l,k) * &
           (1.0_real_jlslsm + &
            0.61_real_jlslsm * q_bl(l,k))
   END DO
   
   !---------------------------------------------------------------
   ! Hydrostatic pressure update using layer-mean virtual temperature
   !---------------------------------------------------------------
   DO k = 2, bl_levels
      tv_mean = 0.5_real_jlslsm * &
           (tv_bl(l,k-1) + tv_bl(l,k))
   
      p_bl(l,k) = p_bl(l,k-1) * EXP( &
           -grav * (z_bl(k) - z_bl(k-1)) / &
           (rd * tv_mean) )
   END DO
   
   !---------------------------------------------------------------
   ! Update density and potential temperature consistently with
   ! the new pressure, temperature and moisture profiles.
   !---------------------------------------------------------------
   DO k = 1, bl_levels
      !rho_bl(l,k) = 1.2_real_jlslsm   
      ! Moist-air density
      rho_bl(l,k) = p_bl(l,k) / &
           (rd * tv_bl(l,k))
   
      ! Dry potential temperature
      theta_bl(l,k) = t_bl(l,k) * &
           (100000.0_real_jlslsm / p_bl(l,k))**(rd/cp)
   END DO

   !-----------------------------------------------------------------------
   ! Diagnostic: Multilayer Atmospheric Profiles
   !-----------------------------------------------------------------------
   IF (l == 1 .AND. do_atmosphere_diagnostics) THEN
      WRITE(*,*)
      WRITE(*,*) '======================================================================'
      WRITE(*,*) 'MULTILAYER ATMOSPHERIC PROFILES'
      WRITE(*,*) '======================================================================'
   
      DO k = 1, bl_levels
         WRITE(*,'(A,I4,A,F10.3,A,F12.5,A,F12.5,A,F12.5,A,F12.5,A,F12.5,A,F12.5,A,F12.5)') &
              'Level ', k, &
              ' z = ', z_bl(k), &
              ' T_bl = ', t_bl(l,k), &
              ' Tv_bl = ', tv_bl(l,k), &
              ' theta_bl = ', theta_bl(l,k), &
              ' p_bl = ', p_bl(l,k), &
              ' q_bl = ', q_bl(l,k), &
              ' u_bl = ', u_bl(l,k), &
              ' v_bl = ', v_bl(l,k)
      END DO
   
      WRITE(*,*) '======================================================================'
   END IF

   !---------------------------------------------------------------
   ! Debug output for first land point
   !---------------------------------------------------------------
   IF (l == 1 .AND. do_atmosphere_diagnostics) THEN
      WRITE(*,*) '=============================================='
      WRITE(*,*) 'DEBUG: Multilayer RI turbulence'
      WRITE(*,*) '=============================================='

      WRITE(*,*) 'Surface forcing:'
      WRITE(*,*) '  SHF   = ', shf
      WRITE(*,*) '  LHF   = ', lhf
      WRITE(*,*) '  Tau   = ', tau

      WRITE(*,*) 'Stress components:'
      WRITE(*,*) '  Taux_surf = ', taux_surf
      WRITE(*,*) '  Tauy_surf = ', tauy_surf
      WRITE(*,*) '=============================================='

      DO k = 1, bl_levels - 1
         WRITE(*,*) 'Interface = ', k, &
                    ' z_lower = ', z_bl(k), &
                    ' z_upper = ', z_bl(k+1), &
                    ' Ri = ', ri_bl(l,k), &
                    ' Km = ', km_bl(l,k), &
                    ' Kh = ', kh_bl(l,k)
      END DO
      WRITE(*,*) '=============================================='
   END IF
END DO


!-----------------------------------------------------------------------
! Copy multilayer atmospheric temperature to JULES prognostic field 
!-----------------------------------------------------------------------
DO l = 1, land_pts
   j = (land_index(l)-1)/t_i_length + 1
   i = land_index(l) - (j-1)*t_i_length
   DO k = 1, bl_levels
      t_bl_out(i,j,k) = t_bl(l,k)
      q_bl_out(i,j,k) = q_bl(l,k)
      u_bl_out(i,j,k) = u_bl(l,k)
      v_bl_out(i,j,k) = v_bl(l,k)
   END DO
END DO


!-----------------------------------------------------------------------
! Update atmospheric variables at the blending height
!-----------------------------------------------------------------------
CALL atmosphere_interpolate_to_zb()


!-----------------------------------------------------------------------
! Verify copy to JULES prognostic field                          
!-----------------------------------------------------------------------
! IF (do_atmosphere_diagnostics) THEN
!    WRITE(*,*)
!    WRITE(*,*) '==========================================================='
!    WRITE(*,*) ' Verification of copied prognostics'
!    WRITE(*,*) '==========================================================='
!    WRITE(*,'(A)') ' Level   Module_var_bl(K)   Prognostic_var_bl_out(K)'
!    WRITE(*,'(A)') '----------------------------------------------'
! 
!    DO k = 1, bl_levels
!       WRITE(*,'(I5,2F18.3)') k, t_bl(1,k), t_bl_out(1,1,k)
!       WRITE(*,'(I5,2F18.3)') k, q_bl(1,k), q_bl_out(1,1,k)
!       WRITE(*,'(I5,2F18.3)') k, u_bl(1,k), u_bl_out(1,1,k)
!       WRITE(*,'(I5,2F18.3)') k, v_bl(1,k), v_bl_out(1,1,k)
!    END DO
! 
!    WRITE(*,*) '==========================================================='
!    WRITE(*,*)
! END IF


!-----------------------------------------------------------------------
! Print atmospheric profile every timestep
!-----------------------------------------------------------------------
IF (do_atmosphere_diagnostics) THEN
   WRITE(*,*)
   WRITE(*,*) '=============================================================================================='
   WRITE(*,*) ' Multilayer Atmosphere Debug Information'
   WRITE(*,*) '=============================================================================================='
   WRITE(*,*) ' Atmosphere timestep = ', atmosphere_ntimestep
   WRITE(*,*) ' Simulation time (s) = ', atmosphere_ntimestep * timestep
   WRITE(*,*)

   WRITE(*,'(A)') &
      ' Level     z(m)    dz(m)       T(K)       Tv(K)       theta(K)       p(Pa)    rho(kg/m3)    q(kg/kg)     u(m/s)     v(m/s)'

   WRITE(*,*) &
      '------------------------------- ------------------------------------------------------------------------------------------'

   DO k = 1, bl_levels

      WRITE(*,'(I5,2F10.3,2F12.3,F14.6,F14.2,2F14.4,2F12.3)') &
           k, z_bl(k), dz_bl(k), &
           t_bl(1,k), tv_bl(1,k), theta_bl(1,k), &
           p_bl(1,k), rho_bl(1,k), q_bl(1,k), &
           u_bl(1,k), v_bl(1,k)

   END DO

   WRITE(*,*) '=============================================================================================='
   WRITE(*,*)
END IF

!-----------------------------------------------------------------------
! Status message
!-----------------------------------------------------------------------
IF (do_atmosphere_diagnostics) THEN
   WRITE(*,*)
   WRITE(*,*) '===================================================================='
   WRITE(*,*) ' multilayer_atmosphere_mod: Prognostic atmosphere successfully updated'
   WRITE(*,*) '===================================================================='
   WRITE(*,*) ' Atmospheric timestep      : ', atmosphere_ntimestep
   WRITE(*,*) ' JULES timestep (s)        : ', timestep
   WRITE(*,*) ' Elapsed simulation (s)    : ', atmosphere_ntimestep*timestep
   WRITE(*,*) ' Elapsed simulation (h)    : ', &
                 REAL(atmosphere_ntimestep*timestep,real_jlslsm)/3600.0_real_jlslsm
   WRITE(*,*) ' BL levels                 : ', bl_levels
   WRITE(*,*) ' Land points               : ', land_pts
   WRITE(*,*)
END IF

END SUBROUTINE atmosphere_update


!=======================================================================
! SUBROUTINE: atmosphere_interpolate_to_zb
!
! Description:
! Finds the two vertical levels surrounding the blending height
! and interpolates T, q, u and v to that height.
!
!=======================================================================
SUBROUTINE atmosphere_interpolate_to_zb()

IMPLICIT NONE

INTEGER :: l
INTEGER :: k

REAL(KIND=real_jlslsm) :: z_lower
REAL(KIND=real_jlslsm) :: z_upper

!-----------------------------------------------------------------------
! Safety checks
!-----------------------------------------------------------------------
IF (.NOT. atmosphere_is_allocated) THEN
   WRITE(*,*) 'ERROR: Blending-height interpolation before allocation.'
   STOP
END IF

IF (bl_levels < 2) THEN
   WRITE(*,*) 'ERROR: At least two BL levels are required.'
   STOP
END IF

!-----------------------------------------------------------------------
! Check that the blending height is within the vertical domain
!-----------------------------------------------------------------------
IF (zb_fixed < z_bl(1) .OR. zb_fixed > z_bl(bl_levels)) THEN
   WRITE(*,*) 'ERROR: Blending height is outside the BL vertical domain.'
   WRITE(*,*) 'zb_fixed = ', zb_fixed
   WRITE(*,*) 'z_bl(1)  = ', z_bl(1)
   WRITE(*,*) 'z_bl(top)= ', z_bl(bl_levels)
   STOP
END IF

!-----------------------------------------------------------------------
! Find the two levels surrounding Zb and interpolate
!-----------------------------------------------------------------------
DO l = 1, SIZE(zb_land)
   zb_land(l) = zb_fixed

   DO k = 1, bl_levels - 1
      IF (zb_land(l) >= z_bl(k) .AND. &
          zb_land(l) <= z_bl(k+1)) THEN
         k_bl_lower(l) = k
         EXIT
      END IF
   END DO

   z_lower = z_bl(k_bl_lower(l))
   z_upper = z_bl(k_bl_lower(l)+1)

   ! Fractional distance between the two levels
   zb_fraction(l) = (zb_land(l) - z_lower) / &
                    (z_upper - z_lower)

   ! Linear interpolation of atmospheric variables
   t_bl_zb(l) = t_bl(l,k_bl_lower(l)) + &
        zb_fraction(l) * &
        (t_bl(l,k_bl_lower(l)+1) - t_bl(l,k_bl_lower(l)))

   q_bl_zb(l) = q_bl(l,k_bl_lower(l)) + &
        zb_fraction(l) * &
        (q_bl(l,k_bl_lower(l)+1) - q_bl(l,k_bl_lower(l)))

   u_bl_zb(l) = u_bl(l,k_bl_lower(l)) + &
        zb_fraction(l) * &
        (u_bl(l,k_bl_lower(l)+1) - u_bl(l,k_bl_lower(l)))

   v_bl_zb(l) = v_bl(l,k_bl_lower(l)) + &
        zb_fraction(l) * &
        (v_bl(l,k_bl_lower(l)+1) - v_bl(l,k_bl_lower(l)))
END DO

!-----------------------------------------------------------------------
! Diagnostic output for the first landpoint
!-----------------------------------------------------------------------
WRITE(*,*)
WRITE(*,*) '===== BLENDING-HEIGHT INTERPOLATION ====='
WRITE(*,*) 'Blending height (m)       = ', zb_land(1)
WRITE(*,*) 'Lower level index         = ', k_bl_lower(1)
WRITE(*,*) 'Lower level height (m)    = ', z_bl(k_bl_lower(1))
WRITE(*,*) 'Upper level height (m)    = ', z_bl(k_bl_lower(1)+1)
WRITE(*,*) 'Interpolation fraction    = ', zb_fraction(1)
WRITE(*,*) 'Temperature at Zb (K)     = ', t_bl_zb(1)
WRITE(*,*) 'Humidity at Zb (kg/kg)    = ', q_bl_zb(1)
WRITE(*,*) 'Zonal wind at Zb (m/s)    = ', u_bl_zb(1)
WRITE(*,*) 'Meridional wind at Zb(m/s)= ', v_bl_zb(1)
WRITE(*,*) '========================================='
WRITE(*,*)

END SUBROUTINE atmosphere_interpolate_to_zb


!=======================================================================
! SUBROUTINE: atmosphere_deallocate
!
! Description:
!
! Deallocates all atmospheric boundary-layer arrays and resets the
! module allocation status.
!
!=======================================================================
SUBROUTINE atmosphere_deallocate()

IMPLICIT NONE

!-----------------------------------------------------------------------
! Return immediately if nothing has been allocated
!-----------------------------------------------------------------------
IF (.NOT. atmosphere_is_allocated) THEN
   WRITE(*,*)
   WRITE(*,*) 'multilayer_atmosphere_mod: Nothing to deallocate.'
   RETURN
END IF

!-----------------------------------------------------------------------
! Deallocation of prognostic atmospheric variables 
!-----------------------------------------------------------------------
WRITE(*,*)
WRITE(*,*) '==============================================='
WRITE(*,*) ' Deallocating prognostic atmospheric variables'
WRITE(*,*) '==============================================='
WRITE(*,*)
!-----------------------------------------------------------------------
! Deallocate atmospheric grid
!-----------------------------------------------------------------------
IF (ALLOCATED(dz_bl))     DEALLOCATE(dz_bl)

!-----------------------------------------------------------------------
! Deallocate prognostic atmospheric variables
!-----------------------------------------------------------------------
IF (ALLOCATED(t_bl))      DEALLOCATE(t_bl)
IF (ALLOCATED(q_bl))      DEALLOCATE(q_bl)
IF (ALLOCATED(u_bl))      DEALLOCATE(u_bl)
IF (ALLOCATED(v_bl))      DEALLOCATE(v_bl)

!-----------------------------------------------------------------------
! Deallocate diagnostic atmospheric variables
!-----------------------------------------------------------------------
IF (ALLOCATED(theta_bl))    DEALLOCATE(theta_bl)
IF (ALLOCATED(tv_bl))       DEALLOCATE(tv_bl)
IF (ALLOCATED(theta_s_bl))  DEALLOCATE(theta_s_bl)
IF (ALLOCATED(rho_bl))      DEALLOCATE(rho_bl)
IF (ALLOCATED(p_bl))        DEALLOCATE(p_bl)
IF (ALLOCATED(p_bl_z1))     DEALLOCATE(p_bl_z1)

!-----------------------------------------------------------------------
! Deallocate blending-height variables
!-----------------------------------------------------------------------
IF (ALLOCATED(zb_land))     DEALLOCATE(zb_land)
IF (ALLOCATED(k_bl_lower))  DEALLOCATE(k_bl_lower)
IF (ALLOCATED(zb_fraction)) DEALLOCATE(zb_fraction)

IF (ALLOCATED(t_bl_zb))     DEALLOCATE(t_bl_zb)
IF (ALLOCATED(q_bl_zb))     DEALLOCATE(q_bl_zb)
IF (ALLOCATED(u_bl_zb))     DEALLOCATE(u_bl_zb)
IF (ALLOCATED(v_bl_zb))     DEALLOCATE(v_bl_zb)

!-----------------------------------------------------------------------
! Deallocate prognostic tendencies
!-----------------------------------------------------------------------
IF (ALLOCATED(dTdt))      DEALLOCATE(dTdt)
IF (ALLOCATED(dQdt))      DEALLOCATE(dQdt)
IF (ALLOCATED(dUdt))      DEALLOCATE(dUdt)
IF (ALLOCATED(dVdt))      DEALLOCATE(dVdt)

!-----------------------------------------------------------------------
! Deallocate turbulent exchange coefficients
!-----------------------------------------------------------------------
IF (ALLOCATED(km_bl))     DEALLOCATE(km_bl)
IF (ALLOCATED(kh_bl))     DEALLOCATE(kh_bl)

!-----------------------------------------------------------------------
! Deallocate turbulent fluxes
!-----------------------------------------------------------------------
IF (ALLOCATED(H_bl))      DEALLOCATE(H_bl)
IF (ALLOCATED(LE_bl))     DEALLOCATE(LE_bl)
IF (ALLOCATED(tauu_bl))   DEALLOCATE(tauu_bl)
IF (ALLOCATED(tauv_bl))   DEALLOCATE(tauv_bl)

!-----------------------------------------------------------------------
! Deallocate lower boundary forcing
!-----------------------------------------------------------------------
IF (ALLOCATED(shf_surf))  DEALLOCATE(shf_surf)
IF (ALLOCATED(lhf_surf))  DEALLOCATE(lhf_surf)
IF (ALLOCATED(taux_surf)) DEALLOCATE(taux_surf)
IF (ALLOCATED(tauy_surf)) DEALLOCATE(tauy_surf)
IF (ALLOCATED(tau_surf)) DEALLOCATE(tau_surf)

!-----------------------------------------------------------------------
! Deallocate upper boundary forcing
!-----------------------------------------------------------------------
IF (ALLOCATED(T_top))     DEALLOCATE(T_top)
IF (ALLOCATED(Q_top))     DEALLOCATE(Q_top)
IF (ALLOCATED(U_top))     DEALLOCATE(U_top)
IF (ALLOCATED(V_top))     DEALLOCATE(V_top)

!-----------------------------------------------------------------------
! Deallocate turbulence diagnostics
!-----------------------------------------------------------------------
IF (ALLOCATED(ri_bl))     DEALLOCATE(ri_bl)
IF (ALLOCATED(cd_bl))     DEALLOCATE(cd_bl)
IF (ALLOCATED(ch_bl))     DEALLOCATE(ch_bl)
IF (ALLOCATED(ustar_bl))  DEALLOCATE(ustar_bl)
IF (ALLOCATED(lmo_bl))    DEALLOCATE(lmo_bl)

!-----------------------------------------------------------------------
! Reset allocation status
!-----------------------------------------------------------------------
atmosphere_is_allocated = .FALSE.
atmosphere_is_initialised = .FALSE.
atmosphere_ntimestep = 0

WRITE(*,*)
WRITE(*,*) '===================================================='
WRITE(*,*) ' multilayer_atmosphere_mod successfully deallocated'
WRITE(*,*) '===================================================='
WRITE(*,*)

END SUBROUTINE atmosphere_deallocate


END MODULE multilayer_atmosphere_mod
