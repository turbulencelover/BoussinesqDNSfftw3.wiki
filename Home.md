Welcome to the BoussinesqDNSfftw3 wiki!

This is a Boussinesq solver, the code was originally written by Peter Bartello and then rewritten by Michael Waite.

The code solves the Boussinesq equations on an $f$-plane with constant buoyancy frequency $N$:

$\frac{D\mathbf{u}}{Dt}+f\mathbf{z}\times\mathbf{u}=-\nabla p +b \mathbf{\hat{z}}+\mathbf{F}_u+\mathbf{D}_u$, 

$\frac{Db}{Dt}+N^2w=F_b+D_b$, 

$\nabla \cdot \mathbf{u}=0$,

where $u$ is the velocity, $p$ is the pressure scaled by a reference density, $b$ is the buoyancy, $\mathbf{F}_u$ and $F_b$ are the velocity and buoyancy forcing, and $\mathbf{D}_u$ and $D_b$ are the diffusion.

The domain is triply periodic and the equations are solved in the spectral domain.




# Scripts and dependencies

## *param.F90*:

Dependencies -> *iso_c_binding*

This is the script where the user can set the simulation parameters and global variables.

```.f90'
! -----------------------------------------------------------------

! Set Model Resolution
  integer(C_INTPTR_T), parameter :: n1=2048, n2=2048, n3=256

! -----------------------------------------------------------------
```
The resolution can be set by changing n1 and n2 for the horizontal coordinates and n3 for the vertical.

```.f90'
! -----------------------------------------------------------------

! Set Domain Size
  real, parameter :: L1=8e6, L2=8e6
  real, parameter :: L3=2e4                           
! -----------------------------------------------------------------
```

The physical domain size is set by L1, L2, and L3 and the effective grid spacings are (see Waite 2017 for full details)

$\Delta x = \Delta y \approx 1.5L/n_h,$

$\Delta z \approx 1.5H/n_v$.

The time integration step *delt* and length of integration *tstop* are specified in the following code segment:

```.f90'
 -----------------------------------------------------------------
! Time
  real, save         :: time                                       ! global variable showing time
  real,    parameter :: delt  =  5                                ! timestep
  real,    parameter :: tstop =  12*3600                         ! length of integration
  integer, parameter :: nstop  = int(tstop/delt)                   ! number of timesteps

! -----------------------------------------------------------------
```

The Brunt-Vaisala frequency *bf* $N = (gb/\rho_0)^{1/2}$ and Coriolis parameter *cor* $f = 2 \Omega$ are defined in the following:
```.f90'
 -----------------------------------------------------------------
! Stratification and Rotation
  real, parameter :: PrRa =   100                                  ! Prandtle Ratio  N/f
  real, parameter :: aj   =   1e-2                                 ! thermal expansivity, N^2 = aj*bj
  real, parameter :: bj   =   aj                                   ! background theta gradient
  real, parameter :: bf2  =   aj*bj                                ! Brunt-Vaisala freq squared
  real, parameter :: bf   =   sqrt(bf2)                            ! Brunt-Vaisala frequency
  real, parameter :: cor  =   1.1e-4                                   ! Coriolis parameter
  real, parameter :: cor2 =   cor*cor                              ! Coriolis parameter squared
! -----------------------------------------------------------------
```
The code uses hyperviscosity and hyperdiffusion to dissipate energy at small scales. The dissipation operators are

$D_u = −\nu \nabla^{ilap2}_h u,$

$D_b = −\kappa \nabla^{ilap2}_h b.$

*ilap* sets the power of hyperviscosity of the Laplacian. For *ilap*=2, the regular Boussinesq equations are set.

In addition to the hyperviscosity, there is also a weak linear damping term *ek* applied to modes with horizontal wavenumber *damping*, which should be set to balance any inverse cascade.

```.f90'
! -----------------------------------------------------------------
! Dissipation
  integer, parameter :: ilap = 4, ilap2 = 2*ilap                   ! hyperviscosity order (ilap=1 regular visc)

! -----------------------------------------------------------------
  real, parameter    :: vischtmp = 5.e-5 * (10./ktrunc_x ) **2.
  real, parameter    :: viscztmp = 5.e-5 * (10./ktrunc_z ) **2.
  real, parameter    :: visch = vischtmp * ktrunc_x **(2-2*ilap) ! viscosity coeff horizontal
  real, parameter    :: viscz = 1. !!viscztmp * ktrunc_z **(2-2*ilap) ! viscosity coeff vertical
! -----------------------------------------------------------------
! Linear Damping
  real, parameter    :: ek       =  1./(32000.)*delt               ! kh=0 damping time scale
  real, parameter    :: kdamping =  2.                             ! damping on k <= kdamping
! -----------------------------------------------------------------
```

