CMP = intel# intel,gcc

BUILD ?=

#######CMP settings###########
ifeq ($(CMP),intel)
FC = ifort
FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays #-real-size 32 -double-size 64
MAGTENSE_FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays -real-size 64 -DUSE_MATLAB=0 -DUSE_CVODE=0 -DUSE_CUDA=0 -DUSE_MICROMAG=0 -DUSE_FMM3D=0 -module $(MAGTENSE_DIR) -I$(MAGTENSE_DIR)
else ifeq ($(CMP),gcc)
FC = gfortran
FFLAGS = -O3
MAGTENSE_FFLAGS = -O3
ifeq ($(BUILD),debug)
FFLAGS = -cpp -g -O0
FFLAGS += -ffpe-trap=invalid,zero -fbacktrace -Wall -Wextra -pedantic -Warray-bounds -fbacktrace  -fbounds-check
MAGTENSE_FFLAGS = -g -O0 -fbacktrace -ffpe-trap=invalid,zero
endif
FFLAGS += -Wconversion -Wconversion-extra -ffree-form -ffree-line-length-none -fopenmp -fimplicit-none -finit-real=zero -std=f2008 #-fdefault-real-4 -fdefault-double-8
MAGTENSE_FFLAGS += -cpp -fdefault-real-8 -ffree-form -ffree-line-length-512 -fopenmp -DUSE_MATLAB=0 -DUSE_CVODE=0 -DUSE_CUDA=0 -DUSE_MICROMAG=0 -DUSE_FMM3D=0 -J$(MAGTENSE_DIR) -I$(MAGTENSE_DIR)
endif
CC = cc
CPP = c++

SRCDIR = ./src
MAGTENSE_DIR = $(SRCDIR)/magtense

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
MAGTENSE_OBJ = $(MAGTENSE_SRC:%.f90=%.o)

### List of files for the main code
OBJDECOMP = $(SRCDECOMP:%.f90=%.o)
SRC = $(SRCDIR)/ConstParams.f90 $(SRCDIR)/FlowCondition.f90 $(SRCDIR)/VFIFEBeam.f90 $(SRCDIR)/MagTenseCoupler.f90 $(SRCDIR)/SolidSolver.f90 $(SRCDIR)/Solidbody.f90 $(SRCDIR)/FluidDomain.f90 $(SRCDIR)/LBMBlockComm.f90 $(SRCDIR)/Util.f90 $(SRCDIR)/main.f90
CSRC = $(SRCDIR)/forkthread.c
CPPSRC = $(SRCDIR)/velocitymap.cpp
OBJ = $(SRC:%.f90=%.o)
COREOBJ = $(filter-out $(SRCDIR)/main.o,$(OBJ))
SOLIDOBJ = $(SRCDIR)/VFIFEBeam.o $(SRCDIR)/MagTenseCoupler.o $(SRCDIR)/SolidSolver.o $(SRCDIR)/solid_driver.o
COBJ = $(CSRC:%.c=%.o)
CPPOBJ = $(CPPSRC:%.cpp=%.o)

#######OPTIONS settings###########
OPT := -I$(SRCDIR) -I$(MAGTENSE_DIR) $(FFLAGS)
LINKOPT := $(FFLAGS)


#-----------------------------------------------------------------------
# Normally no need to change anything below

all: FSILBM3D

.PHONY: solid test-vfife
solid: solid_driver

solid_driver: $(MAGTENSE_OBJ) $(SOLIDOBJ)
	$(FC) -o $@ $(LINKOPT) $(SOLIDOBJ) $(MAGTENSE_OBJ)

test-vfife: $(MAGTENSE_OBJ) $(COREOBJ) $(COBJ)
	mkdir -p build-tests
	$(FC) $(FFLAGS) -o build-tests/test_vfife_beam tests/test_vfife_beam.f90 $(SRCDIR)/VFIFEBeam.o
	$(FC) $(FFLAGS) $(OPT) -o build-tests/test_cylinder_ibm tests/test_cylinder_ibm.f90 $(COREOBJ) $(MAGTENSE_OBJ) $(COBJ)
	$(FC) $(FFLAGS) $(OPT) -o build-tests/test_magnetic_fixes tests/test_magnetic_fixes.f90 $(COREOBJ) $(MAGTENSE_OBJ) $(COBJ)
	$(FC) $(FFLAGS) $(OPT) -o build-tests/test_magnetic_sensor tests/test_magnetic_sensor.f90 $(COREOBJ) $(MAGTENSE_OBJ) $(COBJ)
	$(FC) $(FFLAGS) $(OPT) -o build-tests/test_magtense_coupler tests/test_magtense_coupler.f90 $(COREOBJ) $(MAGTENSE_OBJ) $(COBJ)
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

FSILBM3D : $(MAGTENSE_OBJ) $(OBJ) $(COBJ) #$(CPPOBJ)
	$(FC) -o $@ $(LINKOPT) $(OBJDECOMP) $(OBJ) $(MAGTENSE_OBJ) $(COBJ)
#$(CPPOBJ)  -lstdc++

$(MAGTENSE_DIR)/omp_lock_mod.o: $(MAGTENSE_DIR)/omp_mod.o
$(MAGTENSE_DIR)/omp_timer_mod.o: $(MAGTENSE_DIR)/omp_mod.o
$(MAGTENSE_DIR)/timer_mod.o: $(MAGTENSE_DIR)/omp_mod.o $(MAGTENSE_DIR)/omp_lock_mod.o $(MAGTENSE_DIR)/omp_timer_mod.o
$(MAGTENSE_DIR)/trace_mod.o: $(MAGTENSE_DIR)/omp_mod.o $(MAGTENSE_DIR)/omp_lock_mod.o $(MAGTENSE_DIR)/omp_timer_mod.o $(MAGTENSE_DIR)/timer_mod.o
$(MAGTENSE_DIR)/quadpack.o: $(MAGTENSE_DIR)/IntegrationDataTypes.o
$(MAGTENSE_DIR)/TileCylPieceTensor.o: $(MAGTENSE_DIR)/quadpack.o $(MAGTENSE_DIR)/TileTensorHelperFunctions.o $(MAGTENSE_DIR)/SpecialFunctions.o
$(MAGTENSE_DIR)/TileTensorHelperFunctions.o: $(MAGTENSE_DIR)/quadpack.o
$(MAGTENSE_DIR)/TilePlanarCoilTensor.o: $(MAGTENSE_DIR)/quadpack.o $(MAGTENSE_DIR)/SpecialFunctions.o $(MAGTENSE_DIR)/TileTensorHelperFunctions.o
$(MAGTENSE_DIR)/TileTriangle.o: $(MAGTENSE_DIR)/SpecialFunctions.o
$(MAGTENSE_DIR)/TileNComponents.o: $(MAGTENSE_DIR)/TileTensorHelperFunctions.o $(MAGTENSE_DIR)/TileCylPieceTensor.o $(MAGTENSE_DIR)/TileRectangularPrismTensor.o $(MAGTENSE_DIR)/TileRectangularPrismAvgTensor.o $(MAGTENSE_DIR)/TileCircPieceTensor.o $(MAGTENSE_DIR)/TilePlanarCoilTensor.o $(MAGTENSE_DIR)/TileTriangle.o
$(MAGTENSE_DIR)/DemagFieldGetSolution.o: $(MAGTENSE_DIR)/TileNComponents.o $(MAGTENSE_DIR)/trace_mod.o
$(MAGTENSE_DIR)/IterateMagnetSolution.o: $(MAGTENSE_DIR)/DemagFieldGetSolution.o $(MAGTENSE_DIR)/MagParameters.o $(MAGTENSE_DIR)/spline.o $(MAGTENSE_DIR)/IOgeneral.o
$(MAGTENSE_DIR)/TileCircPieceTensor.o: $(MAGTENSE_DIR)/quadpack.o $(MAGTENSE_DIR)/TileTensorHelperFunctions.o $(MAGTENSE_DIR)/SpecialFunctions.o

$(MAGTENSE_OBJ): $(MAGTENSE_DIR)/%.o : $(MAGTENSE_DIR)/%.f90
	$(FC) $(MAGTENSE_FFLAGS) -c $< -o $@

$(SRCDIR)/FlowCondition.o: $(SRCDIR)/ConstParams.o
$(SRCDIR)/MagTenseCoupler.o: $(SRCDIR)/VFIFEBeam.o $(MAGTENSE_OBJ)
$(SRCDIR)/SolidSolver.o: $(SRCDIR)/VFIFEBeam.o
$(SRCDIR)/Solidbody.o: $(SRCDIR)/ConstParams.o $(SRCDIR)/SolidSolver.o $(SRCDIR)/FlowCondition.o $(SRCDIR)/MagTenseCoupler.o
$(SRCDIR)/FluidDomain.o: $(SRCDIR)/Solidbody.o
$(SRCDIR)/LBMBlockComm.o: $(SRCDIR)/FluidDomain.o
$(SRCDIR)/Util.o: $(SRCDIR)/LBMBlockComm.o
$(SRCDIR)/main.o: $(SRCDIR)/Util.o
$(SRCDIR)/solid_driver.o: $(SRCDIR)/solid_driver.f90 $(SRCDIR)/VFIFEBeam.o $(SRCDIR)/MagTenseCoupler.o $(SRCDIR)/SolidSolver.o
	$(FC) $(FFLAGS) $(OPT) $(INC) -c $<
	mv $(@F) ${SRCDIR}

$(OBJ):$(SRCDIR)%.o : $(SRCDIR)%.f90
	$(FC) $(FFLAGS) $(OPT) $(INC) -c $<
	mv $(@F) ${SRCDIR}

$(COBJ):$(SRCDIR)%.o : $(SRCDIR)%.c
	$(CC)  -c -O3 $<
	mv $(@F) ${SRCDIR}

$(CPPOBJ):$(SRCDIR)%.o : $(SRCDIR)%.cpp
	$(CPP)  -c -O3 $<
	mv $(@F) ${SRCDIR}

clean:
	rm -f $(SRCDIR)/*.o $(SRCDIR)/*.mod $(SRCDIR)/*.smod
	rm -f $(MAGTENSE_DIR)/*.o $(MAGTENSE_DIR)/*.mod $(MAGTENSE_DIR)/*.smod
	rm -f *.o *.mod *.smod FSILBM3D solid_driver solid_driver.exe
