**FSILBM3D**: Fluid-structure interaction solver based on Lattice Boltzmann method

## Table of contents

  * [Installation](#installation)
  * [MPI and OpenMP](#mpi-and-openmp)
  * [Run solver](#run-solver)
  * [Circular VFIFE cantilever](#circular-vfife-cantilever)
  * [Input file description](#input-file-description)
  * [Simulation parameters description](#simulation-parameters-description)
  * [Output file description](#output-file-description)
  * [License](License)

## Installation

### Linux

Clone FSIBLM3D to a local machine,

```
git clone git@github.com:gaoak/FSILBM3D.git
cd FSILBM3D
```

To compile FSILBM3D in linux system, run

```
make
```

The executable file is **FSILBM3D**

The default compiler is **intel fortran**. To use a GNU gfortran compiler **gcc**, you need to change the first line in the Makefile

```
CMP = intel# intel,gcc
```

to

```
CMP = gcc# intel,gcc
```

## MPI and OpenMP

Build the distributed MPI executable using an MPI installation whose Fortran
wrapper uses the compiler selected by `CMP`:

```sh
make -j MPI=1 CMP=gfortran
```

The executable is `FSILBM3D_mpi`. Build artifacts are isolated under
`build-<CMP>-mpi<MPI>[-<BUILD>]` (with MagTense vendor objects and modules under
`build-<CMP>-mpi<MPI>[-<BUILD>]/magtense`), so OpenMP (`FSILBM3D`), standalone
solid (`solid_driver`), and MPI (`FSILBM3D_mpi`) builds do not clobber one
another. Use `BUILD=debug` for GNU runtime checks
(`-ffpe-trap=invalid,zero -fbounds-check`), or override `MPIFC` to select a
custom wrapper. Run from a case directory:

```sh
mpirun -np 2 /path/to/FSILBM3D_mpi
```

- **Domain decomposition.** `npsize` in `Parallel` is the number of OpenMP
  threads **per MPI rank**. Each fluid block (including nested refinement blocks)
  is partitioned into contiguous `x` slabs. Every slab must contain at least
  `npsize` `x` planes; slabs touching a physical `x` boundary also need enough
  planes for their extrapolation or WALE/Vreman stencil. MRT-Smagorinsky (model
  16) uses local non-equilibrium populations and does not require a velocity halo.
- **IBM, magnetic cilia, and MagTense coupling.** Every rank advances the
  identical deterministic circular VFIFE beam state and external magnetic
  torque. During IBM coupling, ranks use `global_BndConds` and `global_nx` so
  stencils remain identical across splits, reduce marker velocity interpolation
  via `MPI_Allreduce`, and apply velocity corrections, fluid volume force
  spreading, and `SyncSubstepImpedanceForce` updates strictly on owned `x`
  planes. When `MagTense` is enabled with `interact_mode = 1`, inter-cilia
  field and Kelvin-gradient evaluations (`evaluate_inter_cilia_loads`) are
  partitioned across MPI ranks and reduced in a single batched `MPI_Allreduce`.
  `MagneticSensor` Mode `3` output on rank 0 evaluates read-only tile states
  without mutating structural loads or calling MPI collectives.
- **Output and restart.** Rank 0 gathers one field per block at a time to write
  `DatFlow/` (without `fork()`), writes all solid, `MagneticSensor_XXX.dat`, and
  `DatMag/MagDipoles_*.dat` files, and prints summary diagnostics. Checkpoints
  store the full global block geometry plus circular-rod state, followed by a
  backward-compatible `FLUID-EXT-V1` trailer (`tau_all` for every block,
  `uuu_ave` when `outputtype >= 2`, and `start_ave`) and an optional
  `MAGTENSE-EXT-V1` trailer (`m_magTenseStepCount`, cached tile magnetizations,
  and per-rod mutual magnetic loads for exact mid-stride restarts when
  `update_stride > 1`). Whenever the checkpoint matches the active block layout,
  both single-rank (`FSILBM3D` / `np=1`) and multi-rank (`np>1`) runs read their
  local slabs directly by byte offset, making multi-level LES and MagTense
  restarts exact across arbitrary rank counts (`1 <-> N` and `MPI <-> OpenMP`).
  Older checkpoints without either trailer remain supported by reconstructing
  LES `tau_all` and recomputing MagTense state on the first step. Single-rank
  runs still fall back to trilinear interpolation when restarting onto a
  different grid layout.

To run the MPI verification suite (comparing `MPI=0` vs `np=1,2,3`, variable-rank
checkpoint restarts, 2-level nested refinement, WALE/halfway walls, legacy
checkpoints, and 2-cilia MagTense Mode-3 mid-stride nested restarts):

```sh
make test-mpi
```

## Circular VFIFE cantilever

Set the body model/type line in `SolidBody` to `3 2` for a flexible circular rod. Use `1 2` for a fixed rigid cylinder with the same IBM surface. The legacy implicit FEM model (`2`) has been removed; only the rigid body (`1`) and circular VFIFE (`3`) models remain. The circular options require a straight `Frame3D` chain ordered from the fully clamped root to the free tip. Specify `Lref` explicitly, set `isKB=0`, and enter `rho_s/rho_f`, Poisson's ratio, `E/(rho_f Uref²)` and `D/Lref` in the existing material lines. The root has zero prescribed translation and rotation rates and amplitudes. A static initial orientation is supported.

- **Centreline.** The elastic Fortran beam follows the VFIFE point equations with virtual rigid-motion removal at each element. It uses a circular Euler–Bernoulli section, lumped nodal mass and rotary inertia, and explicit integration with automatic structural substeps. `dampM` is the mass-proportional damping rate, and `dampK` sets the corotated Kelvin–Voigt stiffness-proportional damping time scale in VFIFE.
- **Fluid surface.** One ring of IBM markers is attached to each structural node. Each ring is normal to the current centreline tangent and inherits the beam's twist. The clamped root ring uses the prescribed root director. The differentiated marker motion and its transpose transfer velocity, force and moment between grids. A body stays on one Eulerian carrier block. Allow room for the four-point IBM kernel and expected deflection when setting block boundaries.
- **Marker counts.** `3 2` defaults to 256 points per ring and 8 annular bands on the free-end cap. `3 2 256 0` omits the cap. The fourth entry specifies the number of annular bands, with four times its square in equal-area cap markers. The wall-mounted root has no cap. `DatBodySpan` writes the cylindrical side surface and the cap markers. `check.dat` records their counts and the structural timestep limit. The run log prints the IBM iteration count and the residual mean and maximum slip after the correction.

The [example inputs](examples/circular_vfife/) use 160 beam elements, 161 rings, 41,216 side markers and 256 free-end cap markers at `L/D=10`. Chen and Li describe the side discretization and show the tip cap in Fig. 4(c). The cap rule, carrier grid and LBM penalty coupling are specific to this implementation. The 20-step example exercises both solvers at `Re_D=2`. Its IBM residual exceeds the input tolerance. During VFIFE structural substeps, a linearized substep fluid impedance (`SubstepImpedance`) damps relative velocity excursions and `SyncSubstepImpedanceForce` synchronizes the mean substep impedance force and velocity correction back to the carrier fluid block at the end of the step. Stronger IBM correction at the same density ratio can still destabilize explicit coupling. With GNU Fortran on Linux or WSL, build and run the example from a fresh directory.

```sh
make CMP=gcc -j
make CMP=gcc test-vfife
repo="$PWD"
run=$(mktemp -d "$repo/build-circular-vfife.XXXXXX")
cp "$repo"/examples/circular_vfife/*.dat "$run/"
cd "$run"
mkdir DatBodySpan DatInfo DatBody DatFlow DatContinue
"$repo/FSILBM3D" > run.log
```

To resume, copy the desired `DatContinue/continue<time>` checkpoint to `DatContinue/continue` and set `isConCmpt=1`. Circular-rod snapshots include the nodal positions, orientations and velocities. Resume with the same body order, mesh, material parameters and marker discretization.

The 3D beam workflow uses [openVFIFE](https://gitee.com/ginkgoltd/openvfife) as an algorithm reference. The surface discretization follows [Chen and Li (2025), §§2.3–2.4](https://doi.org/10.1017/jfm.2025.10199).

To run the VFIFE circular rod without LBM or IBM (linking only `VFIFEBeam.o` and `SolidSolver.o`), build the standalone solid driver with `make CMP=gcc solid` and pass an optional namelist configuration file (defaults to `solid.nml` if present in the working directory):

```sh
make CMP=gcc solid
repo="$PWD"
run=$(mktemp -d "$repo/build-solid-vfife.XXXXXX")
cp "$repo"/examples/circular_vfife/cilia.dat "$repo"/examples/circular_vfife/solid.nml "$run/"
cd "$run"
"$repo/solid_driver" solid.nml
```

Custom loads (e.g., magnetic dipole torques, virtual sensors, analytical fluid drag, or load replay) can be plugged into `apply_external_loads` in `src/solid_driver.f90`.

## Run solver

### prepare work direcotry and input files

Copy input parameter file (**inFlow.dat** in examples), body mesh file (**plate.dat** in examples) and create or clean directories bash script (**cleanfiles.sh** in examples) to the work directory.

Create data folders in the work directory by running bash script (**cleanfiles.sh**)

```
for folder in DatBodySpan DatInfo DatBody DatFlow 
do
  if [[ -d $folder ]]; then
    rm -r $folder
    mkdir $folder
    echo Clear $folder
  else
    mkdir $folder
    echo Create $folder
  fi
done

for folder in DatContinue 
do
  if [[ ! -d $folder ]]; then
    mkdir $folder
    echo Create $folder
  fi
done

for file in check.dat log.* *.txt
do
  if [[ -e $file ]]; then
    rm $file
    echo Delete $file
  fi
done
```

### Running on local linux machine

Run the solve using bash script

```
nohup /your/local/path/FSILBM3D/FSILBM3D &>log
```

### Runing on the compute node

Submit the PBS script (2 threads for example)

```
#!/bin/sh 
#PBS -N LBM3D-Test
#PBS -e stderr.txt 
#PBS -o stdout.txt
#PBS -l nodes=1:ppn=2
#PBS -l walltime=1:59:00
#PBS -q CPU_Small
PBS_WDIR=`pwd`/FSILBM3D/FSILBM3D
PBS_ENAME=FSILBM3D
#########################################
echo Working directory is $PBS_O_WORKDIR
echo test is $PBS_O_HOST
echo Running on host `hostname`
echo Time is `date`
echo Directory is `pwd`
echo This jobs runs on the following processors:
echo `cat $PBS_NODEFILE`
NPROCS=`wc -l < $PBS_NODEFILE`
echo This job has allocated $NPROCS nodes
cd $PBS_O_WORKDIR
$PBS_WDIR/$PBS_ENAME
```

## Input file description

- **inFlow.dat**     Simulation control parameters
- **plate.dat**      Body mesh file
- **cleanfiles.sh**  Bash script to create/clean output directories

## Simulation parameters description

(A line starting with # indicates a comment)

- **Parallel**

  1. *npsize* : The core number used in the simulaion

- **FlowCondition**

  1. *isConCmpt* : Determining new simulation or continue simulaion
     + 0 : Calculate from the beginning
     + 1 : Calculate from the continue file(in **DatContinue**), the calculating time is continuous  
     + 2 : Calculate from the continue file(in **DatContinue**), the calculating time is reset to zero

  2. *numsubstep*: Number of sub-steps for solid time-stepping solution

  3. *timeSimTotal*: Dimensionless total simulation time (time/Tref <= timeSimTotl)

  4. *timeContiDelta*: Dimensionless time interval for writing continue files (`continue*` in **DatContinue**) which used for continue simulation

  5. *timeWriteBegin*: Dimensionless time to start fluid mesh (in DatFlow) and body mesh (in DatBody) writing, also is the start time for fluid averaging

  6. *timeWriteEnd*: Dimensionless time to end fluid mesh (in DatFlow) and body mesh (in DatBody) writing (timeOutBegin should less than timeOutEnd)

  7. *timeWriteFlow*: Dimensionless time interval for fluid mesh (in DatFlow) writing

  8. *timeWriteBody*  : Dimensionless time interval for body mesh (in DatBody) writing

  9. *timeWriteInfo*  : Dimensionless time interval for post procesing information (such as force, velocity *et. al.* in DatInfo)

  10. *Re*: Dimensionless Reynolds Number 

  11. *denIn*: Fluid density  (Usually it's 1 )  

  12. *uvwIn*: The given incoming Velocity $(U_\infty, V_\infty, W_\infty)$

      (determined by the velocity control parameters **velocityKind**)

  13. *shearRateIn*, *velocityKind* : the velocity control parameters
      * 0 : if *velocityKind* equals 0, *shearRateIn* are the shear rate for incoming flow

        $U_\infty = U_{\mathrm{in}} + 0 \cdot \mathrm{shearRate}(1) + y \cdot \mathrm{shearRate}(2) + z \cdot \mathrm{shearRate}(3)$

        $V_\infty = V_{\mathrm{in}} + x \cdot \mathrm{shearRate}(1) + 0 \cdot \mathrm{shearRate}(2) + z \cdot \mathrm{shearRate}(3)$

        $W_\infty = W_{\mathrm{in}} + x \cdot \mathrm{shearRate}(1) + y \cdot \mathrm{shearRate}(2) + 0 \cdot \mathrm{shearRate}(3)$

      * 1 : if *velocityKind* equals 2, *shearRateIn* are the oscillatory parameter for incoming flow

        $U_\infty = U_{\mathrm{in}} + \mathrm{shearRate}(1) \cdot \cos(2\pi \cdot \mathrm{shearRate}(2) \cdot t + \mathrm{shearRate}(3) \cdot \pi / 180)$

        $V_\infty = V_{\mathrm{in}}$

        $W_\infty = W_{\mathrm{in}}$

  14. *VolumeForceIn,VolumeForceAmp,VolumeForceFreq,VolumeForcePhi* : Parameters for Volume Force

      According to the NS equation:

      $\rho Du/Dt = \rho f_x - dp/dx$

      The volume force is calculated as following:

      $\mathrm{volumeForce}(1) = \mathrm{VolumeForceIn}(1) + \mathrm{VolumeForceAmp} \cdot \sin(2\pi \cdot \mathrm{VolumeForceFreq} \cdot t + \mathrm{VolumeForcePhi})$

      $\mathrm{volumeForce}(2) = \mathrm{VolumeForceIn}(2)$

      $\mathrm{volumeForce}(3) = \mathrm{VolumeForceIn}(3)$

  15. *TrefType*: Determining the definition of reference time

      * 0 : Calculated by reference length and reference velocity

        $T_{\mathrm{ref}} = L_{\mathrm{ref}} / U_{\mathrm{ref}}$

      * 1 : Calculated by the maximum frequency of the bodies

        $T_{\mathrm{ref}} = 1 / \max(\mathrm{frequency})$

      * *else* : The input value `Tref` in parameter file `inFlow.dat`

  16. *UrefType*: Determining the definition of reference velocity

      * 0 : X-incoming flow velocity: $U_\infty$
      * 1 : Y-incoming flow velocity: $V_\infty$
      * 2 : Z-incoming flow velocity: $W_\infty$
      * 3 : Incoming flow velocity magnitude: $\sqrt{U_\infty^2 + V_\infty^2}$
      * 4 : The velocity amplitude only for **velocityKind** 2: $|\mathrm{shearRateIn}(1)|$
      * 5 : Flapping frequency velocity: $L f$
      * 6 : Maximum plunging velocity: $2\pi f a$
      * 7 : Twice maximum plunging velocity used by Park et al. (2017) PoF: $2\pi f a \cdot 2$
      * *else* : The input value `Uref` in parameter file `inFlow.dat`

  17. *ntolLBM*: Maximum number of iterations for the LBM method

  18. *dtolLBM*: Error tolerance for the LBM method

  19. *interpolateScheme*: Interpolate Scheme for multi-block communication.

      - 1  : Linear interpolation.

      - 2  : Third-(boundary) and fourth-order(inner) mix interpolation.
  
- **FluidBlocks**

  1. *nblock*: Number of fluid grid partitions
  2. *ID*: The ID of  fluid grid
  3. *iCollideModel*:  Determines the LBM model used in simualtion  
     + 1 : *SRT* : Single Relaxation Time
     + 2 : *TRT* : Double Relaxation Time (only for single fluid block)
     + 3 : *MRT* : Multiple Relaxation Time (only for single fluid block)
     + 11 : *SMAG-SRT*: Single Relaxation Time With Smagorinsky Model
     + 12 : *Regular-SRT*: Regularised Single Relaxation Time
     + 13 : *ELBM-SRT*: Single Relaxation Time In ELBM 
     + 14 : *WALE-SRT*: WALE Single Relaxation Time
     + 15 : *Vremann-SRT*: Vremann Single Relaxation Time
     + 16 : MRT + Smagorinsky LES (Cs from params(1))
  4. *offsetOutput*: The computation domain moves with first body if this equals 1
  5. *outputtype*: Determines output type of the relative flow grid and body
     + 0 : no fluid output
     + 1 : output fluid instantaneous velocity
     + 2 : output fluid average velocity
     + 3 : output fluid instantaneous and average velocity
  6. *xDim,yDim,zDim*: Number of nodes in the x, y, and z directions of the fluid block
  7. *dh*: For uniform grid dh=dx=dy=dz
  8. *xmin,ymin,zmin*: Starting position of the fluid block
  9. *boundaryConditions(1:6) (xmin,xmax,ymin,ymax,zmin,zmax)*: Boundary conditions parameters on six directions
     + 0:  Fluid boundary conditions
     + 1:  Fluid boundary conditions of the father bolck, only appear with fluid boundary conditions at the same time and not appearing alone
     + 101: Dirichlet boundary condition (velocity equal to a specified value)
     + 102: Dirichlet boundary condition (The value of velocity at the boundary is not a fixed constant, but a non-uniform distribution of function values)
     + 103: First order extrapolation boundary conditions
     + 104: Second-order extrapolation boundary conditions
     + 201: Fixed wall(full way bounce back)
     + 202: Moving wall, only for the top and bottom boundaries $(y_{\min}, y_{\max})$
     + 203: Fixed wall(half way bounce back, good choice for turbulent in LES compute)
     + 204: Moving wall(half way bounce back, good choice for turbulent in LES compute)
     + 301: Periodic Boundary(For the son block, the xDim/yDim/zDim should have have one more layer than the father block)
     + 302: Symmetric boundary
  10. *params*: Pending Parameters

- **SolidBody**

  1. *IBPenaltyalpha* *[dampK [dampM]]* : Velocity correction parameter of the penalty function in the IBM method, followed by optional stiffness-proportional Kelvin–Voigt damping time scale `dampK` and mass damping rate `dampM` (both default to `0`)

  2. *nFish, nfishGroup* *[0]* : Total number of solid bodies and number of body groups (legacy `isKB /= 0`, `alphaf`, `NewmarkGamma/NewmarkBeta`, and `dtolFEM/ntolFEM` lines have been removed; trailing `0` is accepted for backward compatibility)

  3. *fishnum (fishGroup)* : Number of solid bodies in the specific group

  4. *numX,numY,numZ* : Number of arrangements of multiple bodies in the x, y, and z directions

  5. *FEmeshName(iFish)* : The name of the body mesh file in the specific group (`Frame3D` `.dat`)

  6. *iBodyModel(iFish)* : Choose for the body models

      + 1: rigid body
      + 3: flexible circular rod with VFIFE (legacy implicit FEM model `2` has been removed)

  7. *iBodyType(iFish)* : Type of virtual object

      + -1: surface mesh object (need gmsh file, .msh is written in "version 2 ASCII")
      +  0: rod (.dat)
      +  1: plate (.dat)
      +  2: circular rod surface generated from a `Frame3D` centreline (.dat)

  8. *isMotionGiven* : Degrees of freedom in six directions

  9. *denR(iFish)* : Density ratio. For circular VFIFE rods (`iBodyType = 2`), `denR` is the bulk density ratio $\rho_s/\rho_f$. For non-circular bodies, it is $(\rho_b h)/(\rho_f L)$, where $L$ is the virtual plate thickness.

  10. *psR(iFish)* : Poisson ratio

  11. *EmR(iFish), tcR(iFish)* : Required line. For circular VFIFE rods (`iBodyType = 2`), `EmR` is $E/(\rho_f U_{\mathrm{ref}}^2)$ and `tcR` is $D/L_{\mathrm{ref}}$; these values overwrite the material properties read from `cilia.dat`.

  12. *Freq(iFish), St(iFish)* : The flapping frequency and Strouhal number for flexible/prescribed bodies

  13. *firstXYZ* : The initial position of the first point of the bodies

  14. *deltaXYZ* : If there are more than one bodies in a type, *deltaXYZ* determines the interval between front and rear solids

  15. *initXYZVel* : The given initial translatory velocity for the flexible body and the given translational velocity for the rigid body.

  16. *XYZAmpl, XYZPhi* : Parameters for body flapping

       - $\mathrm{XYZ} = \mathrm{XYZAmpl} \cdot \cos(2\pi \cdot \mathrm{Freq} \cdot t + \mathrm{XYZPhi})$

  17. *AoAo, AoAAmpl, AoAPhi* : Parameters for body rotation

       - $\Theta = \mathrm{AoAo} + \mathrm{AoAAmpl} \cdot \cos(2\pi \cdot \mathrm{Freq} \cdot t + \mathrm{AoAPhi})$

- **MagneticDipole** *(optional, for uniformly magnetized hard-magnetic VFIFE cilia)*

  Add this optional section anywhere in `inFlow.dat` to attach a body-fixed hard-magnetic dipole moment to every VFIFE node (using the same half-element volume allocation as lumped mass):

  $\displaystyle \mathbf{m_i} = M_r V_i \mathbf{R_i}\hat{\mathbf{m}}^{\mathrm{loc}}, \qquad V_i = \sum_{e \ni i} \frac{1}{2} A L_e$

  Magnetic torques $\boldsymbol{\tau_i}=\mathbf{m_i}\times\mathbf{B}(t)$ are evaluated inside every VFIFE structural substep and stored separately in `magful` without altering hydrodynamic `extful`.

  1. *magR* *[mx my mz]* : Dimensionless magnetic torque density ratio $\mathrm{magR} = M_r B_{\mathrm{ref}}/(\rho_f U_{\mathrm{ref}}^2)$ and optional magnetization unit direction in the local material frame (`e1` = root-to-tip axis, defaults to `1 0 0`). The magneto-elastic number is $\Lambda = 16(L/D)^2 \cdot \mathrm{magR}/\mathrm{EmR}$. Line 1 strictly accepts **1** value (`magR`) or **4** values (`magR mx my mz`).
  2. *b_const(1:3)* : Dimensionless constant field $\mathbf{B_0}/B_{\mathrm{ref}}$ (strictly **3** values).
  3. *b_cos(1:3)* : Dimensionless cosine component $\mathbf{B_c}/B_{\mathrm{ref}}$ (strictly **3** values).
  4. *b_sin(1:3)* : Dimensionless sine component $\mathbf{B_s}/B_{\mathrm{ref}}$ (strictly **3** values).
  5. *mag_freq, mag_phase_deg* *[phase_grad_deg(1:3)]* : Field frequency $f_B$ (in solver time units), initial phase in degrees, and optional spatial phase gradient (deg per unit length) for metachronal waves across cilia arrays. Line 5 strictly accepts **2** values (`mag_freq mag_phase_deg`) or **5** values (`mag_freq mag_phase_deg gx gy gz`).

  The applied field is:

  $\displaystyle \tilde{\mathbf{B}}(t) = \mathbf{b_0} + \mathbf{b_c}\cos(2\pi f_B t + \phi_B) + \mathbf{b_s}\sin(2\pi f_B t + \phi_B)$

  This covers static, oscillating, planar rotating, and 3D conical rotating fields. See [examples/magnetic_cilia/](examples/magnetic_cilia/) for a complete FSI and standalone example. When `UrefType=5` or `TrefType=1` and the root is stationary, `mag_freq` is used to define $U_{\mathrm{ref}}=L_{\mathrm{ref}}f_B$ and $T_{\mathrm{ref}}=1/f_B$. Because changing `mag_freq` under those modes also rescales $U_{\mathrm{ref}}$, $\nu = U_{\mathrm{ref}}L_{\mathrm{ref}}/\mathrm{Re}$, $E = \mathrm{EmR} \cdot \rho_f U_{\mathrm{ref}}^2$, and $M_r B_{\mathrm{ref}} = \mathrm{magR} \cdot \rho_f U_{\mathrm{ref}}^2$, use a prescribed `UrefType` (e.g., `8`) and `TrefType` (e.g., `2` or `0`) when performing a frequency sweep at fixed material properties and field strength. Note that clamped root node `1` is assigned half of the first element's magnetic moment volume (included in the `check.dat` `(all)` line), while dynamic torque and magnetic potential energy evaluations sum over free nodes `2..nND`.

- **MagneticSensor** *(optional, passive 3-axis dipole-field readout with zero feedback to fluid/structure)*

  Add this optional section anywhere in `inFlow.dat` to evaluate the magnetic field produced by uniformly magnetized circular VFIFE rods at one or more 3-axis sensors. It can be enabled with or without `MagneticDipole` (supporting both active magnetic actuation and passive flow-sensing runs).

  1. *mode* *[param1 [param2]]* : Dipole source discretization mode (strictly **1** to **3** integers):
     - `1` : **Point mode** — lump each node's magnetic moment $\mathbf{m_i}$ at its centerline VFIFE node (`1..nND`, including root node `1`).
     - `2` : **Cross-section ring mode** — distribute each node's $\mathbf{m_i}$ onto `n_rings` centerless concentric rings with `n_azimuth` points per ring (defaults to `8 256`) using area weights $w_1 = 9/(4q^2)$, $w_k = 2k/q^2$ ($2 \le k < q$), $w_q = (4q-1)/(4q^2)$. Rings are constructed directly from the current `xyzful` and orthogonal material frame `triad_nn(:,2:3,:)` so positions and orientations are always strictly synchronized without IBM lag.
     - `3` : **MagTense 3D finite-tile mode** — evaluate the sensor field using the vendored pure-Fortran MagTense analytical demagnetization-tensor engine (`src/magtense/`). Optional parameters are `n_tiles` (`0` = one tile per beam element, default `0`) and `tile_type` (`1` = solid cylinder, `2` = equivalent-area rectangular prism, default `1`). When a `MagTense` section is also active, Mode `3` reuses the live self-consistent magnetization tiles (capturing $\mu_r > 1$, soft-magnetic response, and inter-cilia induction).
  2. *b_scale* *[mx my mz]* : Field scale factor $\mu_0 M_r$ (strictly **1** or **4** reals; use `1.0` for dimensionless $\mathbf{B}/(\mu_0 M_r)$ or physical $B_r$ in tesla to output tesla directly; for soft magnets `magnet_type = 3`, `1.0` outputs $\mathbf{B}/B_{\mathrm{ref}}$), plus optional local magnetization direction (inherits `MagneticDipole`'s direction if present, otherwise `1 0 0`).
  3. *n_sensors* : Number of sensors (strictly **1** positive integer).
  4. *sensor entries* (`n_sensors` lines) : Strictly **3** values `x y z` (sensor axes aligned with global X, Y, Z) or **12** values `x y z s1x s1y s1z s2x s2y s2z s3x s3y s3z` (position plus three mutually orthogonal axis vectors).

  Initial baselines $\mathbf{B_s}(t_0)$ are recorded in `check.dat` at `t=0`, and time histories are written every `timeInfoDelta` to `./DatInfo/MagneticSensor_XXX.dat` with columns `t Bx By Bz dBx dBy dBz` ($\Delta\mathbf{B_s} = \mathbf{B_s}(t) - \mathbf{B_s}(t_0)$). The standalone `solid_driver` supports all three modes via `sensor_mode`, `sensor_rings`, `sensor_azimuth`, `sensor_Bscale`, `sensor_mag_dir`, `sensor_pos`, `sensor_axes`, `sensor_file`, and `magtense_*` in `solid.nml`.

- **MagTense** *(optional, finite-tile self-consistent magnetostatics & selectable inter-cilia magnetic interaction)*

  Add this optional section anywhere in `inFlow.dat` to enable the vendored pure-Fortran MagTense magnetostatics engine (`src/magtense/`), supporting both passive flow-sensing arrays and active externally driven cilia with optional mutual magnetic interaction:

  1. *interact_mode* *[enable_grad_force]* : `0` = independent cilia (no inter-cilia magnetic loads or mutual magnetization coupling), `1` = enable inter-cilia magnetic field torques and mutual magnetization coupling. `enable_grad_force` defaults to `1` (adds Kelvin gradient force $\mathbf{F} = (\nabla\mathbf{B})^{\mathsf{T}}\mathbf{m}$ via central differences).
  2. *n_tiles* *[tile_type [update_stride]]* : Number of MagTense tiles per circular rod (`0` = one tile per beam element), `tile_type` (`1` = solid cylinder, `2` = equivalent-area prism, default `1`), and fluid-step update stride (default `1`).
  3. *mag_self_R* *[mx my mz]* : Dimensionless self/mutual magnetic stress ratio — for hard magnets (`magnet_type = 1`), $\mathrm{mag\_self\_R} = \mu_0 M_r^2 / (\rho_f U_{\mathrm{ref}}^2)$; for soft magnets (`magnet_type = 3`), $\mathrm{mag\_self\_R} = B_{\mathrm{ref}}^2 / (\mu_0 \rho_f U_{\mathrm{ref}}^2)$. Optional local magnetization direction defaults to `MagneticSensor`/`MagneticDipole` or `1 0 0`.
  4. *magnet_type mu_r_ea* *[mu_r_oa [max_err max_it]]* *(optional before `ENDMagTense`)* : `1` = hard magnet (default, with optional recoil permeability $\mu_r \ge 1$), `3` = constant-$\mu_r$ soft magnet. `max_err` defaults to `1e-6`, `max_it` to `100`.

  See [examples/magnetic_flow_sensing/](examples/magnetic_flow_sensing/) for a two-cilia passive crossflow-sensing example with `MagneticSensor` Mode `3` and selectable `MagTense` inter-cilia interaction. All inter-cilia forces/torques are accumulated in `magful` inside `VFIFEBeam` without modifying hydrodynamic `extful`.

- **MagneticOutput** *(optional, compact per-section-ring magnetic dipole spatial snapshots in `./DatMag/`)*

  Add this optional section anywhere in `inFlow.dat` to export the instantaneous dipole discretization of every circular VFIFE rod at `t=0` and every `timeBodyDelta` (with optional `stride`). Mode 1 writes one row per centerline node (`1..nND`), and Mode 2 writes one compact row per `(node, ring)` instead of expanding all `q * P` azimuthal points:

  1. *mode* *[n_rings n_azimuth]* : Strictly **1** integer (`0` inherits `MagneticSensor`, `1` = point, `2` = compact section rings) or **3** integers (`1`/`2`, `n_rings >= 1`, `n_azimuth >= 3`).
  2. *m_scale* *[mx my mz]* : Strictly **1** finite real (`m_scale >= 0`; `0` inherits `MagneticSensor`'s `b_scale`, or `1.0` if inactive; negative and non-finite values are rejected) or **4** finite reals (scale plus local magnetization direction).
  3. *stride* *(optional)* : Strictly **1** positive integer; write when the global body-output slot `nint((t/Tref)/timeBodyDelta)` is divisible by `stride` (defaults to `1` if omitted before `ENDMagneticOutput`). Because `stride` is stateless, checkpoint restarts (`isConCmpt=1`) keep the exact same output phase as continuous runs.

  Files are written to `./DatMag/MagDipoles_<10-digit-step>.dat` (for example, `MagDipoles_0000000000.dat`) indexed by global step so high-frequency outputs never overwrite each other. On fresh runs (`isConCmpt=0`), the initial `t=0` snapshot is written; on restarts (`isConCmpt=1`), the checkpoint step is not force-written. Each file uses Tecplot ASCII `POINT` format (one `ZONE` per circular rod), records high-precision `step`, `t_star`, `Lref`, `m_scale`, and the `m_pt` formula in `TITLE`, and writes 17 columns:

  `node_id ring_id x y z mx_hat my_hat mz_hat r_ring n_pts m_pt e2x e2y e2z e3x e3y e3z`

  Here `(x, y, z) = X_i / Lref` is the section center, `(mx_hat, my_hat, mz_hat)` is the unit dipole direction, `r_ring` is the dimensionless ring radius (`0` for Mode 1, `(R/Lref) * k/q` for Mode 2), `n_pts` is the number of points on that ring (`1` for Mode 1, `P` for Mode 2), `m_pt` is the single-point scaled dipole strength (`(w_k / P) * m_scale * V_i / Lref^3` for Mode 2), and `(e2, e3)` are the orthonormal in-plane cross-section basis vectors allowing lossless 3D reconstruction of every sub-dipole position $\mathbf{x}^* + r_{\mathrm{ring}}(\cos\theta_j\mathbf{e_2} + \sin\theta_j\mathbf{e_3})$. Unit convention: `m_scale=1.0` yields dimensionless volume-weighted dipole strength $V_p/L_{\mathrm{ref}}^3$; setting `m_scale` to physical remanence $B_r$ in tesla yields field-scaled strength (`T`, directly matching `MagneticSensor` when evaluated with `x/Lref` coordinates — not physical dipole moment in $\mathrm{A\cdot m^2}$); setting `m_scale` to $M_r L_{\mathrm{ref}}^3$ yields physical SI dipole moment in $\mathrm{A\cdot m^2}$. The standalone `solid_driver` supports the same output via `dipole_mode`, `dipole_rings`, `dipole_azimuth`, `dipole_scale`, `dipole_mag_dir`, and `dipole_file` in `solid.nml`.

- **ProbingFluid**

  1. *fluidProbingNum*: The number of data detection points in flow field
  2. *inWhichBlock*:    The flow field where the data detection point is located.(must greater than 0)
  3. *fluidProbingCoords* : The coordinates of detection points

- **ProbingSolid**

  1. *solidProbingNum*:  The number of data detection points in bodies
  2. *solidProbingNode*: The serial number of each detection points in the specific body

## Output file description

- **Output files and directories**

1. *DatBody*      : Folder of body results
2. *DatBodySpan*  : Folder of spanwise-extension body results
3. *DatFlow*      : Floder of flow field results
4. *DatInfo*      : Floder of force and power *et. al.* results
5. *DatMag*       : Folder of optional compact magnetic dipole snapshots (`MagneticOutput`)
6. *Check.dat*    : Parameters record file for checking
7. *continue.dat* : Results record file for continue calculating

- **Files in DatInfo description**

1. *power.dat* : The power information of the bodies
   - $P_{\mathrm{tot}} = P_x + P_y + P_z$
   - $P_x, P_y, P_z$ : Output power calculated by ($\mathrm{force} \cdot \mathrm{velocity}$)
2. *energy.dat* : The energy of the bodies
   - $E_s$ : Stretching strain energy
   - $E_b$ : Bending strain energy
   - $E_p$ : Total strain energy calculated by ($E_s + E_b$)
   - $E_v$ : Kinetic energy
   - $E_{\mathrm{tot}}$ : Total energy calculated by ($E_p + E_v$)
3. *forces.dat* :The forces exerted on the bodies
4. *firstNode.dat* : The information of the first point of the bodies 
5. *centerNode.dat.dat* : The information of the center point of the bodies 
6. *lastNode.dat* : The information of the last point of the bodies 
7. *nodeAverage.dat* : The average information of the all points of the bodies 
8. *FluidFlux.dat* : the flux at inlet and outlet
