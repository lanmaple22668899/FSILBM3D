CMP ?= intel# intel,ifort,ifx,gcc,gfortran

BUILD ?=
MPI ?= 0
MPIFC ?= mpifort

SRCDIR = ./src
MAGTENSE_DIR = $(SRCDIR)/magtense

ifeq ($(MPI),1)
TARGET = FSILBM3D_mpi
else
TARGET = FSILBM3D
endif
OBJDIR = build-$(CMP)-mpi$(MPI)$(if $(BUILD),-$(BUILD))
MAGOBJDIR = $(OBJDIR)/magtense
ABS_OBJDIR = $(abspath $(OBJDIR))
ABS_MAGOBJDIR = $(abspath $(MAGOBJDIR))

#######CMP settings###########
ifeq ($(CMP),intel)
FC = ifort
FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays #-real-size 32 -double-size 64
MAGTENSE_FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays -real-size 64 -DUSE_MATLAB=0 -DUSE_CVODE=0 -DUSE_CUDA=0 -DUSE_MICROMAG=0 -DUSE_FMM3D=0 -module $(ABS_MAGOBJDIR) -I$(ABS_MAGOBJDIR)
else ifeq ($(CMP),ifort)
FC = ifort
FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays
MAGTENSE_FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays -real-size 64 -DUSE_MATLAB=0 -DUSE_CVODE=0 -DUSE_CUDA=0 -DUSE_MICROMAG=0 -DUSE_FMM3D=0 -module $(ABS_MAGOBJDIR) -I$(ABS_MAGOBJDIR)
else ifeq ($(CMP),ifx)
FC = ifx
FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays
MAGTENSE_FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays -real-size 64 -DUSE_MATLAB=0 -DUSE_CVODE=0 -DUSE_CUDA=0 -DUSE_MICROMAG=0 -DUSE_FMM3D=0 -module $(ABS_MAGOBJDIR) -I$(ABS_MAGOBJDIR)
else ifeq ($(filter $(CMP),gcc gfortran),$(CMP))
FC = gfortran
FFLAGS = -cpp -O3
MAGTENSE_FFLAGS = -O3
ifeq ($(BUILD),debug)
FFLAGS = -cpp -g -O0
FFLAGS += -ffpe-trap=invalid,zero -fbacktrace -Wall -Wextra -pedantic -Warray-bounds -fbounds-check
MAGTENSE_FFLAGS = -g -O0 -fbacktrace -ffpe-trap=invalid,zero
endif
FFLAGS += -Wconversion -Wconversion-extra -ffree-form -ffree-line-length-none -fopenmp -fimplicit-none -finit-real=zero -std=f2008 #-fdefault-real-4 -fdefault-double-8
MAGTENSE_FFLAGS += -cpp -fdefault-real-8 -ffree-form -ffree-line-length-512 -fopenmp -DUSE_MATLAB=0 -DUSE_CVODE=0 -DUSE_CUDA=0 -DUSE_MICROMAG=0 -DUSE_FMM3D=0 -J$(ABS_MAGOBJDIR) -I$(ABS_MAGOBJDIR)
endif
CC = cc
CPP = c++

ifeq ($(MPI),1)
FC = $(MPIFC)
FFLAGS += -DFSILBM3D_MPI
endif

MAGTENSE_SRC = \
	$(MAGTENSE_DIR)/omp_mod.f90 \
	$(MAGTENSE_DIR)/omp_lock_mod.f90 \
	$(MAGTENSE_DIR)/omp_timer_mod.f90 \
	$(MAGTENSE_DIR)/timer_mod.f90 \
	$(MAGTENSE_DIR)/trace_mod.f90 \
	$(MAGTENSE_DIR)/IntegrationDataTypes.f90 \
	$(MAGTENSE_DIR)/IOgeneral.f90 \
	$(MAGTENSE_DIR)/SpecialFunctions.f90 \
	$(MAGTENSE_DIR)/quadpack.f90 \
	$(MAGTENSE_DIR)/TileTensorHelperFunctions.f90 \
	$(MAGTENSE_DIR)/TileCylPieceTensor.f90 \
	$(MAGTENSE_DIR)/TileRectangularPrismTensor.f90 \
	$(MAGTENSE_DIR)/TileRectangularPrismAvgTensor.f90 \
	$(MAGTENSE_DIR)/TileCircPieceTensor.f90 \
	$(MAGTENSE_DIR)/TilePlanarCoilTensor.f90 \
	$(MAGTENSE_DIR)/TileTriangle.f90 \
	$(MAGTENSE_DIR)/TileNComponents.f90 \
	$(MAGTENSE_DIR)/MagParameters.f90 \
	$(MAGTENSE_DIR)/spline.f90 \
	$(MAGTENSE_DIR)/DemagFieldGetSolution.f90 \
	$(MAGTENSE_DIR)/IterateMagnetSolution.f90
MAGTENSE_OBJ = $(patsubst $(MAGTENSE_DIR)/%.f90,$(MAGOBJDIR)/%.o,$(MAGTENSE_SRC))

### List of files for the main code
OBJ = $(addprefix $(OBJDIR)/,ConstParams.o ParallelDomain.o FlowCondition.o VFIFEBeam.o MagTenseCoupler.o SolidSolver.o Solidbody.o FluidDomain.o LBMBlockComm.o Util.o main.o forkthread.o)
COREOBJ = $(filter-out $(OBJDIR)/main.o,$(OBJ))
SOLIDOBJ = $(addprefix $(OBJDIR)/,VFIFEBeam.o MagTenseCoupler.o SolidSolver.o solid_driver.o)

#######OPTIONS settings###########
OPT := -I$(ABS_OBJDIR) -I$(ABS_MAGOBJDIR) $(FFLAGS)
LINKOPT := $(FFLAGS)


#-----------------------------------------------------------------------
# Normally no need to change anything below

.PHONY: all solid test-vfife test-mpi clean FORCE
all: $(TARGET)

solid: solid_driver

solid_driver: $(MAGTENSE_OBJ) $(SOLIDOBJ)
	$(FC) -o $@ $(LINKOPT) $(SOLIDOBJ) $(MAGTENSE_OBJ)

test-vfife: $(MAGTENSE_OBJ) $(COREOBJ)
	mkdir -p build-tests
	$(FC) $(OPT) -o build-tests/test_vfife_beam tests/test_vfife_beam.f90 $(OBJDIR)/VFIFEBeam.o
	$(FC) $(OPT) -o build-tests/test_cylinder_ibm tests/test_cylinder_ibm.f90 $(COREOBJ) $(MAGTENSE_OBJ)
	$(FC) $(OPT) -o build-tests/test_magnetic_fixes tests/test_magnetic_fixes.f90 $(COREOBJ) $(MAGTENSE_OBJ)
	$(FC) $(OPT) -o build-tests/test_magnetic_sensor tests/test_magnetic_sensor.f90 $(COREOBJ) $(MAGTENSE_OBJ)
	$(FC) $(OPT) -o build-tests/test_magtense_coupler tests/test_magtense_coupler.f90 $(COREOBJ) $(MAGTENSE_OBJ)
	./build-tests/test_vfife_beam
	cd examples/circular_vfife && OMP_NUM_THREADS=2 ../../build-tests/test_cylinder_ibm
	./build-tests/test_magnetic_fixes array
	./build-tests/test_magnetic_fixes check
	./build-tests/test_magnetic_fixes shorthand
	./build-tests/test_magnetic_fixes blktime
	rm -rf build-tests/sensor_run && mkdir -p build-tests/sensor_run && cd build-tests/sensor_run && \
		../test_magnetic_sensor unit && \
		../test_magnetic_sensor fsi_off && \
		../test_magnetic_sensor fsi_m1 && \
		../test_magnetic_sensor fsi_m2 && \
		../test_magnetic_sensor compare && \
		../test_magnetic_sensor highfreq && \
		../test_magnetic_sensor restart_cont && \
		../test_magnetic_sensor restart_resume && \
		! ../test_magnetic_sensor bad_nan && \
		! ../test_magnetic_sensor bad_neg
	rm -rf build-tests/magtense_run && mkdir -p build-tests/magtense_run && cd build-tests/magtense_run && \
		../test_magtense_coupler unit && \
		../test_magtense_coupler fsi_none && \
		../test_magtense_coupler fsi_off && \
		../test_magtense_coupler fsi_on && \
		../test_magtense_coupler fsi_compare && \
		../test_magtense_coupler restart_cont && \
		../test_magtense_coupler restart_resume && \
		../test_magtense_coupler restart_compare && \
		! ../test_magtense_coupler bad_mode && \
		! ../test_magtense_coupler bad_mur

test-mpi:
	$(MAKE) CMP=gfortran MPI=0 all
	$(MAKE) CMP=gfortran MPI=1 all
	mkdir -p build-tests
	bash tests/test_mpi_cilia.sh

$(TARGET): $(MAGTENSE_OBJ) $(OBJ) FORCE
	$(FC) -o $@ $(LINKOPT) $(OBJ) $(MAGTENSE_OBJ)

$(OBJDIR):
	mkdir -p $@

$(MAGOBJDIR):
	mkdir -p $@

$(MAGOBJDIR)/omp_lock_mod.o: $(MAGOBJDIR)/omp_mod.o
$(MAGOBJDIR)/omp_timer_mod.o: $(MAGOBJDIR)/omp_mod.o
$(MAGOBJDIR)/timer_mod.o: $(MAGOBJDIR)/omp_mod.o $(MAGOBJDIR)/omp_lock_mod.o $(MAGOBJDIR)/omp_timer_mod.o
$(MAGOBJDIR)/trace_mod.o: $(MAGOBJDIR)/omp_mod.o $(MAGOBJDIR)/omp_lock_mod.o $(MAGOBJDIR)/omp_timer_mod.o $(MAGOBJDIR)/timer_mod.o
$(MAGOBJDIR)/quadpack.o: $(MAGOBJDIR)/IntegrationDataTypes.o
$(MAGOBJDIR)/TileCylPieceTensor.o: $(MAGOBJDIR)/quadpack.o $(MAGOBJDIR)/TileTensorHelperFunctions.o $(MAGOBJDIR)/SpecialFunctions.o
$(MAGOBJDIR)/TileTensorHelperFunctions.o: $(MAGOBJDIR)/quadpack.o
$(MAGOBJDIR)/TilePlanarCoilTensor.o: $(MAGOBJDIR)/quadpack.o $(MAGOBJDIR)/SpecialFunctions.o $(MAGOBJDIR)/TileTensorHelperFunctions.o
$(MAGOBJDIR)/TileTriangle.o: $(MAGOBJDIR)/SpecialFunctions.o
$(MAGOBJDIR)/TileNComponents.o: $(MAGOBJDIR)/TileTensorHelperFunctions.o $(MAGOBJDIR)/TileCylPieceTensor.o $(MAGOBJDIR)/TileRectangularPrismTensor.o $(MAGOBJDIR)/TileRectangularPrismAvgTensor.o $(MAGOBJDIR)/TileCircPieceTensor.o $(MAGOBJDIR)/TilePlanarCoilTensor.o $(MAGOBJDIR)/TileTriangle.o
$(MAGOBJDIR)/DemagFieldGetSolution.o: $(MAGOBJDIR)/TileNComponents.o $(MAGOBJDIR)/trace_mod.o
$(MAGOBJDIR)/IterateMagnetSolution.o: $(MAGOBJDIR)/DemagFieldGetSolution.o $(MAGOBJDIR)/MagParameters.o $(MAGOBJDIR)/spline.o $(MAGOBJDIR)/IOgeneral.o
$(MAGOBJDIR)/TileCircPieceTensor.o: $(MAGOBJDIR)/quadpack.o $(MAGOBJDIR)/TileTensorHelperFunctions.o $(MAGOBJDIR)/SpecialFunctions.o

$(MAGTENSE_OBJ): $(MAGOBJDIR)/%.o : $(MAGTENSE_DIR)/%.f90 | $(MAGOBJDIR)
	$(FC) $(MAGTENSE_FFLAGS) -c $< -o $@

$(OBJDIR)/FlowCondition.o: $(OBJDIR)/ConstParams.o
$(OBJDIR)/MagTenseCoupler.o: $(OBJDIR)/VFIFEBeam.o $(MAGTENSE_OBJ)
$(OBJDIR)/SolidSolver.o: $(OBJDIR)/ConstParams.o $(OBJDIR)/VFIFEBeam.o
$(OBJDIR)/Solidbody.o: $(OBJDIR)/ConstParams.o $(OBJDIR)/SolidSolver.o $(OBJDIR)/FlowCondition.o $(OBJDIR)/ParallelDomain.o $(OBJDIR)/VFIFEBeam.o $(OBJDIR)/MagTenseCoupler.o
$(OBJDIR)/FluidDomain.o: $(OBJDIR)/ConstParams.o $(OBJDIR)/Solidbody.o $(OBJDIR)/FlowCondition.o $(OBJDIR)/ParallelDomain.o
$(OBJDIR)/LBMBlockComm.o: $(OBJDIR)/ConstParams.o $(OBJDIR)/FluidDomain.o $(OBJDIR)/ParallelDomain.o
$(OBJDIR)/Util.o: $(OBJDIR)/LBMBlockComm.o
$(OBJDIR)/main.o: $(OBJDIR)/Util.o $(OBJDIR)/LBMBlockComm.o $(OBJDIR)/ParallelDomain.o
$(OBJDIR)/solid_driver.o: $(SRCDIR)/solid_driver.f90 $(OBJDIR)/VFIFEBeam.o $(OBJDIR)/MagTenseCoupler.o $(OBJDIR)/SolidSolver.o | $(OBJDIR)
	cd $(OBJDIR) && $(FC) $(FFLAGS) -I$(ABS_MAGOBJDIR) $(INC) -c ../$< -o $(notdir $@)

$(OBJDIR)/%.o: $(SRCDIR)/%.f90 | $(OBJDIR)
	cd $(OBJDIR) && $(FC) $(FFLAGS) -I$(ABS_MAGOBJDIR) $(INC) -c ../$< -o $(notdir $@)

$(OBJDIR)/%.o: $(SRCDIR)/%.c | $(OBJDIR)
	$(CC) -c -O3 $< -o $@

clean:
	rm -rf $(OBJDIR) build-tests
	rm -f $(SRCDIR)/*.o $(SRCDIR)/*.mod $(SRCDIR)/*.smod
	rm -f $(MAGTENSE_DIR)/*.o $(MAGTENSE_DIR)/*.mod $(MAGTENSE_DIR)/*.smod
	rm -f *.o *.mod *.smod FSILBM3D FSILBM3D_mpi solid_driver solid_driver.exe
