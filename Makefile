CMP ?= intel# intel,ifort,ifx,gcc,gfortran

BUILD ?=
MPI ?= 0
MPIFC ?= mpifort

#######CMP settings###########
ifeq ($(CMP),intel)
FC = ifort
FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays #-real-size 32 -double-size 64
else ifeq ($(CMP),ifort)
FC = ifort
FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays
else ifeq ($(CMP),ifx)
FC = ifx
FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays
else ifeq ($(filter $(CMP),gcc gfortran),$(CMP))
FC = gfortran
FFLAGS = -cpp -O3
ifeq ($(BUILD),debug)
FFLAGS = -cpp -g -O0
FFLAGS += -ffpe-trap=invalid,zero -fbacktrace -Wall -Wextra -pedantic -Warray-bounds -fbounds-check
endif
FFLAGS += -Wconversion -Wconversion-extra -ffree-form -ffree-line-length-none -fopenmp -fimplicit-none -finit-real=zero -std=f2008 #-fdefault-real-4 -fdefault-double-8
endif
CC = cc
CPP = c++

SRCDIR = ./src
ifeq ($(MPI),1)
FC = $(MPIFC)
FFLAGS += -DFSILBM3D_MPI
TARGET = FSILBM3D_mpi
else
TARGET = FSILBM3D
endif
OBJDIR = build-$(CMP)-mpi$(MPI)$(if $(BUILD),-$(BUILD))

### List of files for the main code
OBJ = $(addprefix $(OBJDIR)/,ConstParams.o ParallelDomain.o FlowCondition.o VFIFEBeam.o SolidSolver.o Solidbody.o FluidDomain.o LBMBlockComm.o Util.o main.o forkthread.o)
COREOBJ = $(filter-out $(OBJDIR)/main.o,$(OBJ))
SOLIDOBJ = $(addprefix $(OBJDIR)/,VFIFEBeam.o SolidSolver.o solid_driver.o)

#######OPTIONS settings###########
OPT := -I$(OBJDIR) $(FFLAGS)
LINKOPT := $(FFLAGS)


#-----------------------------------------------------------------------
# Normally no need to change anything below

.PHONY: all solid test-vfife test-mpi clean FORCE
all: $(TARGET)

solid: solid_driver

solid_driver: $(SOLIDOBJ)
	$(FC) -o $@ $(LINKOPT) $(SOLIDOBJ)

test-vfife: $(COREOBJ)
	mkdir -p build-tests
	$(FC) $(OPT) -o build-tests/test_vfife_beam tests/test_vfife_beam.f90 $(OBJDIR)/VFIFEBeam.o
	$(FC) $(OPT) -o build-tests/test_cylinder_ibm tests/test_cylinder_ibm.f90 $(COREOBJ)
	$(FC) $(OPT) -o build-tests/test_magnetic_fixes tests/test_magnetic_fixes.f90 $(COREOBJ)
	$(FC) $(OPT) -o build-tests/test_magnetic_sensor tests/test_magnetic_sensor.f90 $(COREOBJ)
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

test-mpi:
	$(MAKE) CMP=gfortran MPI=0 all
	$(MAKE) CMP=gfortran MPI=1 all
	mkdir -p build-tests
	bash tests/test_mpi_cilia.sh

$(TARGET): $(OBJ) FORCE
	$(FC) -o $@ $(LINKOPT) $(OBJ)

$(OBJDIR):
	mkdir -p $@

$(OBJDIR)/FlowCondition.o: $(OBJDIR)/ConstParams.o
$(OBJDIR)/SolidSolver.o: $(OBJDIR)/ConstParams.o $(OBJDIR)/VFIFEBeam.o
$(OBJDIR)/Solidbody.o: $(OBJDIR)/ConstParams.o $(OBJDIR)/SolidSolver.o $(OBJDIR)/FlowCondition.o $(OBJDIR)/ParallelDomain.o $(OBJDIR)/VFIFEBeam.o
$(OBJDIR)/FluidDomain.o: $(OBJDIR)/ConstParams.o $(OBJDIR)/Solidbody.o $(OBJDIR)/FlowCondition.o $(OBJDIR)/ParallelDomain.o
$(OBJDIR)/LBMBlockComm.o: $(OBJDIR)/ConstParams.o $(OBJDIR)/FluidDomain.o $(OBJDIR)/ParallelDomain.o
$(OBJDIR)/Util.o: $(OBJDIR)/LBMBlockComm.o
$(OBJDIR)/main.o: $(OBJDIR)/Util.o $(OBJDIR)/LBMBlockComm.o $(OBJDIR)/ParallelDomain.o
$(OBJDIR)/solid_driver.o: $(SRCDIR)/solid_driver.f90 $(OBJDIR)/VFIFEBeam.o $(OBJDIR)/SolidSolver.o | $(OBJDIR)
	cd $(OBJDIR) && $(FC) $(FFLAGS) $(INC) -c ../$< -o $(notdir $@)

$(OBJDIR)/%.o: $(SRCDIR)/%.f90 | $(OBJDIR)
	cd $(OBJDIR) && $(FC) $(FFLAGS) $(INC) -c ../$< -o $(notdir $@)

$(OBJDIR)/%.o: $(SRCDIR)/%.c | $(OBJDIR)
	$(CC) -c -O3 $< -o $@

clean:
	rm -rf $(OBJDIR) build-tests
	rm -f $(SRCDIR)/*.o $(SRCDIR)/*.mod $(SRCDIR)/*.smod
	rm -f *.o *.mod *.smod FSILBM3D FSILBM3D_mpi solid_driver solid_driver.exe
