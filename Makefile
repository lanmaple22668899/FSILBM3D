CMP = intel# intel,gcc

BUILD ?=

#######CMP settings###########
ifeq ($(CMP),intel)
FC = ifort
FFLAGS = -diag-disable=10448 -fpp -O3 -free -qopenmp -heap-arrays #-real-size 32 -double-size 64
else ifeq ($(CMP),gcc)
FC = gfortran
FFLAGS = -O3
ifeq ($(BUILD),debug)
FFLAGS = -cpp -g -O0
FFLAGS += -ffpe-trap=invalid,zero -fbacktrace -Wall -Wextra -pedantic -Warray-bounds -fbacktrace  -fbounds-check
endif
FFLAGS += -Wconversion -Wconversion-extra -ffree-form -ffree-line-length-none -fopenmp -fimplicit-none -finit-real=zero -std=f2008 #-fdefault-real-4 -fdefault-double-8
endif
CC = cc
CPP = c++

SRCDIR = ./src

### List of files for the main code
OBJDECOMP = $(SRCDECOMP:%.f90=%.o)
SRC = $(SRCDIR)/ConstParams.f90 $(SRCDIR)/FlowCondition.f90 $(SRCDIR)/VFIFEBeam.f90 $(SRCDIR)/SolidSolver.f90 $(SRCDIR)/Solidbody.f90 $(SRCDIR)/FluidDomain.f90 $(SRCDIR)/LBMBlockComm.f90 $(SRCDIR)/Util.f90 $(SRCDIR)/main.f90
CSRC = $(SRCDIR)/forkthread.c
CPPSRC = $(SRCDIR)/velocitymap.cpp
OBJ = $(SRC:%.f90=%.o)
COREOBJ = $(filter-out $(SRCDIR)/main.o,$(OBJ))
SOLIDOBJ = $(SRCDIR)/VFIFEBeam.o $(SRCDIR)/SolidSolver.o $(SRCDIR)/solid_driver.o
COBJ = $(CSRC:%.c=%.o)
CPPOBJ = $(CPPSRC:%.cpp=%.o)

#######OPTIONS settings###########
OPT := -I$(SRCDIR) $(FFLAGS)
LINKOPT := $(FFLAGS)


#-----------------------------------------------------------------------
# Normally no need to change anything below

all: FSILBM3D

.PHONY: solid test-vfife
solid: solid_driver

solid_driver: $(SOLIDOBJ)
	$(FC) -o $@ $(LINKOPT) $(SOLIDOBJ)

test-vfife: $(COREOBJ) $(COBJ)
	mkdir -p build-tests
	$(FC) $(FFLAGS) -o build-tests/test_vfife_beam tests/test_vfife_beam.f90 $(SRCDIR)/VFIFEBeam.o
	$(FC) $(FFLAGS) -o build-tests/test_cylinder_ibm tests/test_cylinder_ibm.f90 $(COREOBJ) $(COBJ)
	$(FC) $(FFLAGS) -o build-tests/test_magnetic_fixes tests/test_magnetic_fixes.f90 $(COREOBJ) $(COBJ)
	$(FC) $(FFLAGS) -o build-tests/test_magnetic_sensor tests/test_magnetic_sensor.f90 $(COREOBJ) $(COBJ)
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

FSILBM3D : $(OBJ) $(COBJ) #$(CPPOBJ)
	$(FC) -o $@ $(LINKOPT) $(OBJDECOMP) $(OBJ) $(COBJ)
#$(CPPOBJ)  -lstdc++

$(SRCDIR)/FlowCondition.o: $(SRCDIR)/ConstParams.o
$(SRCDIR)/SolidSolver.o: $(SRCDIR)/VFIFEBeam.o
$(SRCDIR)/Solidbody.o: $(SRCDIR)/ConstParams.o $(SRCDIR)/SolidSolver.o $(SRCDIR)/FlowCondition.o
$(SRCDIR)/FluidDomain.o: $(SRCDIR)/Solidbody.o
$(SRCDIR)/LBMBlockComm.o: $(SRCDIR)/FluidDomain.o
$(SRCDIR)/Util.o: $(SRCDIR)/LBMBlockComm.o
$(SRCDIR)/main.o: $(SRCDIR)/Util.o
$(SRCDIR)/solid_driver.o: $(SRCDIR)/solid_driver.f90 $(SRCDIR)/VFIFEBeam.o $(SRCDIR)/SolidSolver.o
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
	rm -f *.o *.mod *.smod FSILBM3D solid_driver solid_driver.exe
