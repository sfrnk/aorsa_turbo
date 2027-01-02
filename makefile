EXEC = xaorsa2d

# Commit of this build, for src/git_version.F90
GIT_VERSION := $(strip $(shell git describe --dirty --always --tags 2>/dev/null))
ifeq ($(GIT_VERSION),)
  GIT_VERSION := unknown
endif

# Machine files (makeopts.<system>) and the compiler options they include
# (compileropts.<compiler>). make runs in this directory, so they also include
# each other with $(MACHINE_DIR)/.
MACHINE_DIR = machines

SRC_DIR = src
OBJ_DIR = obj

CQL3D_SETUP_DIR = $(SRC_DIR)/CQL3D_SETUP

MOD_DIR = mod
OBJ_DIR = obj

INCLUDE_DIRS = 
LIBS = 
F90FLAGS = 
WARNING_FLAGS += 

# per file build warning flags
ORBIT_F_WARNING_FLAGS =

OBJ_FILES = \
 $(OBJ_DIR)/size_mod.o \
 $(OBJ_DIR)/git_version.o \
 $(OBJ_DIR)/prof_mod.o \
 $(OBJ_DIR)/dump_mod.o \
 $(OBJ_DIR)/text_io.o \
$(OBJ_DIR)/plot_lib.o \
 $(OBJ_DIR)/aorsa2din_mod.o \
 $(OBJ_DIR)/swim_global_data_mod.o \
 $(OBJ_DIR)/profile_mod.o \
 $(OBJ_DIR)/zfun_mod.o \
 $(OBJ_DIR)/zfun_vec.o \
 $(OBJ_DIR)/ql_kernel.o \
 $(OBJ_DIR)/ql_gradient.o \
 $(OBJ_DIR)/level_b.o \
 $(OBJ_DIR)/ql_operator.o \
 $(OBJ_DIR)/fft_mod.o \
 $(OBJ_DIR)/gradient_z.o \
 $(OBJ_DIR)/sigma_kernel.o \
 $(OBJ_DIR)/dist_kernel.o \
 $(OBJ_DIR)/lu_mod.o \
 $(OBJ_DIR)/wave_solver.o \
 $(OBJ_DIR)/electron_ztable.o \
 $(OBJ_DIR)/ql_myra.o \
 $(OBJ_DIR)/mets2aorsa.o \
 $(OBJ_DIR)/cauchy_ppart.o \
 $(OBJ_DIR)/vlog.o \
 $(OBJ_DIR)/aorsaSubs.o \
 $(OBJ_DIR)/rotation_mod.o \
 $(OBJ_DIR)/species_io.o \
 $(OBJ_DIR)/sigma.o \
 $(OBJ_DIR)/zfunction.o \
 $(OBJ_DIR)/ztable.o \
 $(OBJ_DIR)/mets2aorsa_myra.o \
 $(OBJ_DIR)/slowDown.o \
 $(OBJ_DIR)/fourier.o \
 $(OBJ_DIR)/bessel.o \
 $(OBJ_DIR)/check.o \
 $(OBJ_DIR)/rf2x_setup2.o \
 $(OBJ_DIR)/profile_setup.o \
 $(OBJ_DIR)/eqdsk_setup.o \
 $(OBJ_DIR)/orbit.o \
 $(OBJ_DIR)/eqdsk_plot.o \
 $(OBJ_DIR)/fieldws.o \
 $(OBJ_DIR)/scale.o \
 $(OBJ_DIR)/dql_write.o \
 $(OBJ_DIR)/aorsa2dMain.o \
 $(OBJ_DIR)/plot.o \
 $(OBJ_DIR)/aorsa2dSum.o 

OBJ_CQL3D_SETUP = \
 $(OBJ_DIR)/CQL_kinds_m.o \
 $(OBJ_DIR)/read_cql3d.o \
 $(OBJ_DIR)/ceez.o \
 $(OBJ_DIR)/cql3d_setup.o


# Determine machine
# -----------------

UNAME_S := $(shell uname -s)
UNAME_R := $(shell uname -r)
LSB_IS := $(shell lsb_release -is)
LSB_RS := $(shell lsb_release -rs)
HOSTNAME := $(shell hostname)

SYSTEM_IDENTIFIED = 0
ifeq ($(LMOD_SYSHOST),perlmutter)
  ifeq ($(PE_ENV),GNU)
    include $(MACHINE_DIR)/makeopts.perlmutter.gnu
    $(info System identified as Perlmutter GNU)
    SYSTEM_IDENTIFIED = 1
  endif
  ifeq ($(PE_ENV),AOCC)
    include $(MACHINE_DIR)/makeopts.perlmutter.aocc
    $(info System identified as Perlmutter AOCC)
    SYSTEM_IDENTIFIED = 1
  endif
endif

ifeq ($(UNAME_S),Darwin) # OSX
  #ifeq ($(UNAME_R),18.7.0)
    include $(MACHINE_DIR)/makeopts.osx-mojave
    $(info System identified as osx-mojave)
    SYSTEM_IDENTIFIED = 1
  #endif
endif

ifeq ($(LSB_IS),Ubuntu)
  ifeq ($(LSB_RS),20.04)
    include $(MACHINE_DIR)/makeopts.ubuntu20.04
    $(info System identified as Ubuntu20.04)
    SYSTEM_IDENTIFIED = 1
  endif
endif
ifeq ($(LSB_IS),Ubuntu)
  ifeq ($(LSB_RS),22.04)
    include $(MACHINE_DIR)/makeopts.ubuntu20.04
    $(info System identified as Ubuntu20.04)
    SYSTEM_IDENTIFIED = 1
  endif
endif
ifeq ($(LSB_IS),Ubuntu)
  ifeq ($(LSB_RS),24.04)
    include $(MACHINE_DIR)/makeopts.ubuntu20.04
    $(info System identified as Ubuntu20.04)
    SYSTEM_IDENTIFIED = 1
  endif
endif

ifeq ($(SLURM_CLUSTER_NAME),eofe7) #building on node
ifneq ($(LSB_IS),Rocky) # these files are for CentOS 7
  ifdef MKLROOT
  include $(MACHINE_DIR)/makeopts.eofe7.intel
  $(info "Intel found" )
  else
  include $(MACHINE_DIR)/makeopts.eofe7
  $(info "gcc assumed" )
  endif
  SYSTEM_IDENTIFIED = 1
endif
endif
ifeq ($(HOSTNAME),eofe7.mit.edu)  #building on host
  include $(MACHINE_DIR)/makeopts.eofe7
  SYSTEM_IDENTIFIED = 1
endif
 
ifeq ($(SYSTEM_IDENTIFIED),0)
  $(info $(HOSTNAME))
  $(error No build configuration for this system)
endif


F90          = $(FC) -c $(COMMON_OPTION) #$(INCLUDE_DIRS)
F90_NOSAVE   = $(FC) -c $(COMMON_OPTION2) # $(INCLUDE_DIRS)
F90_r4       = $(FC) -c $(COMMON_OPTION3) #$(INCLUDE_DIRS)
F90_4        = $(FC) -c $(COMMON_OPTION4) #$(INCLUDE_DIRS)
F90_LOAD     = $(FC)    $(COMMON_OPTION) #$(INCLUDE_DIRS)

# OPTIMIZATION can be set in the machine file
INLINE=
F90FLAGS += $(INLINE) $(OPTIMIZATION) $(MOD_DIR_FLAG)

COMPILE90          = $(F90)          $(F90FLAGS) $(DEFS)
COMPILE90_NOSAVE   = $(F90_NOSAVE)   $(F90FLAGS) $(DEFS)
# for code called by several threads: locals must not be SAVEd
COMPILE_OMP        = $(F90_NOSAVE)   $(F90FLAGS) $(OPENMP_FLAG) $(DEFS)
# the same for the vectorized kernels
COMPILE_FAST       = $(COMPILE_OMP) $(FAST_MATH_FLAG)
COMPILE_r4         = $(F90_r4)       $(F90FLAGS) $(DEFS)
COMPILE90_4        = $(F90_4)        $(F90FLAGS) $(DEFS)

LOAD = $(F90_LOAD) $(OPTIMIZATION) $(OPENMP_FLAG)

# remove the "SECONDARY" line and life will be very weird
.SECONDARY:

$(EXEC):  make_directories $(OBJ_FILES) $(OBJ_CQL3D_SETUP)
	$(info LIBS are $(LIBS))
	$(LOAD) -o $(EXEC) $(OBJ_FILES) $(OBJ_CQL3D_SETUP) $(LIBS) -ldl

# Dependencies
#
# Fortran module (.mod) files are produced as a side effect of compiling the
# file that defines the module, and the pattern rules below do not know which
# files `use` which modules.  The lines here make each object wait for the
# objects that define the modules it uses, so `make -j` compiles in a valid
# order.  Only direct dependencies are listed; make follows the chain.
# Keep in sync with the `use` statements (a module's file is the one with
# `module <name>`; netcdf and mpi come from the compiler/wrapper).

# obj/ and mod/ must exist before anything compiles (order-only: their
# timestamps never trigger a rebuild)
$(OBJ_FILES) $(OBJ_CQL3D_SETUP): | $(OBJ_DIR)/ $(MOD_DIR)/

# module-defining files that use other modules
$(OBJ_DIR)/profile_mod.o:      $(OBJ_DIR)/swim_global_data_mod.o
$(OBJ_DIR)/zfun_vec.o:         $(OBJ_DIR)/zfun_mod.o
$(OBJ_DIR)/ql_kernel.o:        $(OBJ_DIR)/zfun_vec.o $(OBJ_DIR)/gradient_z.o
$(OBJ_DIR)/ql_gradient.o:      $(OBJ_DIR)/ql_kernel.o $(OBJ_DIR)/gradient_z.o $(OBJ_DIR)/fft_mod.o
$(OBJ_DIR)/level_b.o:          $(OBJ_DIR)/sigma_kernel.o $(OBJ_DIR)/ql_kernel.o
$(OBJ_DIR)/ql_operator.o:      $(OBJ_DIR)/ql_kernel.o $(OBJ_DIR)/ql_gradient.o $(OBJ_DIR)/zfun_vec.o $(OBJ_DIR)/prof_mod.o
$(OBJ_DIR)/sigma_kernel.o:     $(OBJ_DIR)/zfun_vec.o $(OBJ_DIR)/gradient_z.o
$(OBJ_DIR)/dist_kernel.o:      $(OBJ_DIR)/sigma_kernel.o
$(OBJ_DIR)/wave_solver.o:      $(OBJ_DIR)/sigma_kernel.o $(OBJ_DIR)/level_b.o $(OBJ_DIR)/gradient_z.o $(OBJ_DIR)/dist_kernel.o $(OBJ_DIR)/fft_mod.o $(OBJ_DIR)/lu_mod.o $(OBJ_DIR)/prof_mod.o

# users of aorsa2din_mod and size_mod
$(OBJ_DIR)/aorsa2dSum.o \
$(OBJ_DIR)/eqdsk_plot.o \
$(OBJ_DIR)/eqdsk_setup.o \
$(OBJ_DIR)/fieldws.o \
$(OBJ_DIR)/scale.o:            $(OBJ_DIR)/aorsa2din_mod.o $(OBJ_DIR)/size_mod.o
$(OBJ_DIR)/orbit.o \
$(OBJ_DIR)/rf2x_setup2.o:      $(OBJ_DIR)/size_mod.o

# conductivity / Z-function routines
$(OBJ_DIR)/aorsa2dMain.o:      $(OBJ_DIR)/sigma.o $(OBJ_DIR)/rotation_mod.o $(OBJ_DIR)/species_io.o \
                               $(OBJ_DIR)/fieldws.o $(OBJ_DIR)/aorsa2dSum.o
$(OBJ_DIR)/aorsa2dSum.o:       $(OBJ_DIR)/text_io.o $(OBJ_DIR)/species_io.o
$(OBJ_DIR)/species_io.o:       $(OBJ_DIR)/text_io.o
$(OBJ_DIR)/sigma.o:            $(OBJ_DIR)/aorsa2din_mod.o $(OBJ_DIR)/sigma_kernel.o \
                               $(OBJ_DIR)/zfun_mod.o
$(OBJ_DIR)/zfunction.o:        $(OBJ_DIR)/zfun_mod.o
$(OBJ_DIR)/fourier.o:          $(OBJ_DIR)/zfun_mod.o

$(OBJ_DIR)/eqdsk_setup.o:      $(OBJ_DIR)/prof_mod.o

# fast text files
$(OBJ_DIR)/aorsa2dMain.o \
$(OBJ_DIR)/eqdsk_setup.o \
$(OBJ_DIR)/eqdsk_plot.o \
$(OBJ_DIR)/rf2x_setup2.o \
$(OBJ_DIR)/dql_write.o \
$(OBJ_DIR)/scale.o \
$(OBJ_DIR)/fieldws.o:          $(OBJ_DIR)/text_io.o $(OBJ_DIR)/prof_mod.o

# plots
$(OBJ_DIR)/eqdsk_plot.o \
$(OBJ_DIR)/scale.o \
$(OBJ_DIR)/plot.o \
$(OBJ_DIR)/fieldws.o:          $(OBJ_DIR)/plot_lib.o $(OBJ_DIR)/text_io.o

# main program
$(OBJ_DIR)/aorsa2dMain.o:      $(OBJ_DIR)/aorsa2din_mod.o $(OBJ_DIR)/profile_mod.o \
                               $(OBJ_DIR)/prof_mod.o $(OBJ_DIR)/dump_mod.o \
                               $(SRC_DIR)/dump_results.inc $(SRC_DIR)/dump_ql.inc \
                               $(OBJ_DIR)/ql_myra.o $(OBJ_DIR)/size_mod.o \
                               $(OBJ_DIR)/ql_operator.o $(OBJ_DIR)/wave_solver.o $(OBJ_DIR)/dist_kernel.o $(OBJ_DIR)/electron_ztable.o

# CQL3D setup
$(OBJ_DIR)/read_cql3d.o:       $(OBJ_DIR)/CQL_kinds_m.o
$(OBJ_DIR)/cql3d_setup.o:      $(OBJ_DIR)/read_cql3d.o $(OBJ_DIR)/size_mod.o $(OBJ_DIR)/text_io.o


${OBJ_DIR}/%.o: ${SRC_DIR}/%.f90
	${COMPILE90} -c $< -o $@ ${INCLUDE_DIRS} ${WARNING_FLAGS}

${OBJ_DIR}/%.o: ${SRC_DIR}/%.f
	${COMPILE90} -c $< -o $@ ${INCLUDE_DIRS} ${WARNING_FLAGS}

${OBJ_DIR}/%.o: ${SRC_DIR}/%.F90
	${COMPILE90} -c $< -o $@ ${INCLUDE_DIRS} ${WARNING_FLAGS}

${OBJ_DIR}/%.o: ${SRC_DIR}/%.F
	${COMPILE90} -c $< -o $@ ${INCLUDE_DIRS} ${WARNING_FLAGS}

# obj/githash holds the hash of the last build. It is only rewritten when the hash
# changes: then git_version.F90 is compiled again and the executable is linked again.
.PHONY: FORCE
$(OBJ_DIR)/githash: FORCE | $(OBJ_DIR)/
	@echo '$(GIT_VERSION)' | cmp -s - $@ || echo '$(GIT_VERSION)' > $@

$(OBJ_DIR)/git_version.o: DEFS += -DGITHASH=\"$(GIT_VERSION)\"
$(OBJ_DIR)/git_version.o: $(OBJ_DIR)/githash

#${OBJ_DIR}/orbit.o: ${SRC_DIR}/orbit.f
#	${COMPILE90} -c $< -o $@ ${INCLUDE_DIRS} ${ORBIT_F_WARNING_FLAGS}


# threaded code and vectorized kernels
$(OBJ_DIR)/zfun_vec.o $(OBJ_DIR)/gradient_z.o $(OBJ_DIR)/ql_kernel.o $(OBJ_DIR)/ql_gradient.o $(OBJ_DIR)/level_b.o $(OBJ_DIR)/sigma_kernel.o $(OBJ_DIR)/dist_kernel.o $(OBJ_DIR)/fft_mod.o $(OBJ_DIR)/electron_ztable.o: $(OBJ_DIR)/%.o: $(SRC_DIR)/%.f90
	$(COMPILE_FAST) -o $@ $< $(INCLUDE_DIRS) $(WARNING_FLAGS)

$(OBJ_DIR)/ql_operator.o $(OBJ_DIR)/lu_mod.o $(OBJ_DIR)/wave_solver.o $(OBJ_DIR)/text_io.o: $(OBJ_DIR)/%.o: $(SRC_DIR)/%.f90
	$(COMPILE_OMP) -o $@ $< $(INCLUDE_DIRS) $(WARNING_FLAGS)

$(OBJ_DIR)/rf2x_setup2.o:    $(SRC_DIR)/rf2x_setup2.f 
	                     $(COMPILE90_NOSAVE) ${WARNING_FLAGS} -o $(OBJ_DIR)/rf2x_setup2.o \
                             $(SRC_DIR)/rf2x_setup2.f $(INCLUDE_DIRS)

$(OBJ_DIR)/profile_setup.o:  $(SRC_DIR)/profile_setup.f
	                     $(COMPILE90_NOSAVE) -o $(OBJ_DIR)/profile_setup.o \
                             $(SRC_DIR)/profile_setup.f $(INCLUDE_DIRS)

$(OBJ_DIR)/eqdsk_setup.o:    $(SRC_DIR)/eqdsk_setup.f
	                     $(COMPILE90) -o $(OBJ_DIR)/eqdsk_setup.o \
                             $(SRC_DIR)/eqdsk_setup.f $(INCLUDE_DIRS)

$(OBJ_DIR)/orbit.o:          $(SRC_DIR)/orbit.f
	                     $(COMPILE90_NOSAVE) -o $(OBJ_DIR)/orbit.o \
                             $(SRC_DIR)/orbit.f  ${ORBIT_F_WARNING_FLAGS}$(INCLUDE_DIRS)

$(OBJ_DIR)/plot_lib.o:       $(SRC_DIR)/plot_lib.f90
	                     $(COMPILE_r4) -o $(OBJ_DIR)/plot_lib.o \
                             $(SRC_DIR)/plot_lib.f90 $(INCLUDE_DIRS)

$(OBJ_DIR)/eqdsk_plot.o:     $(SRC_DIR)/eqdsk_plot.f90
	                     $(COMPILE_r4) -o $(OBJ_DIR)/eqdsk_plot.o \
                             $(SRC_DIR)/eqdsk_plot.f90 $(INCLUDE_DIRS) $(WARNING_FLAGS)				     

$(OBJ_DIR)/fieldws.o:        $(SRC_DIR)/fieldws.f90
	                     $(COMPILE_r4) -o $(OBJ_DIR)/fieldws.o \
                             $(SRC_DIR)/fieldws.f90 $(INCLUDE_DIRS)

$(OBJ_DIR)/scale.o:          $(SRC_DIR)/scale.f
	                     $(COMPILE_r4) -o $(OBJ_DIR)/scale.o \
                             $(SRC_DIR)/scale.f $(INCLUDE_DIRS)			     

$(OBJ_DIR)/dql_write.o:      $(SRC_DIR)/dql_write.f 
	                     $(COMPILE_r4) -o $(OBJ_DIR)/dql_write.o \
                             $(SRC_DIR)/dql_write.f $(INCLUDE_DIRS) ${WARNING_FLAGS}

$(OBJ_DIR)/plot.o:           $(SRC_DIR)/plot.f
	                     $(COMPILE_r4) -o $(OBJ_DIR)/plot.o \
                             $(SRC_DIR)/plot.f $(INCLUDE_DIRS)				     


### CQL3D_SETUP files:

$(OBJ_DIR)/CQL_kinds_m.o:       $(CQL3D_SETUP_DIR)/CQL_kinds_m.f90
	                        $(COMPILE90_NOSAVE) -o $(OBJ_DIR)/CQL_kinds_m.o \
                                $(CQL3D_SETUP_DIR)/CQL_kinds_m.f90 $(INCLUDE_DIRS)

$(OBJ_DIR)/read_cql3d.o:        $(CQL3D_SETUP_DIR)/read_cql3d.f90
	                        $(COMPILE90_4) -o $(OBJ_DIR)/read_cql3d.o \
                                $(CQL3D_SETUP_DIR)/read_cql3d.f90 $(INCLUDE_DIRS) ${WARNING_FLAGS}

$(OBJ_DIR)/ceez.o:              $(CQL3D_SETUP_DIR)/ceez.f
	                        $(COMPILE90_NOSAVE) -o $(OBJ_DIR)/ceez.o \
                                $(CQL3D_SETUP_DIR)/ceez.f $(INCLUDE_DIRS)

$(OBJ_DIR)/cql3d_setup.o:       $(CQL3D_SETUP_DIR)/cql3d_setup.f90
	                        $(COMPILE90_4) -o $(OBJ_DIR)/cql3d_setup.o \
                                $(CQL3D_SETUP_DIR)/cql3d_setup.f90 $(INCLUDE_DIRS)

.phony: make_directories
make_directories: $(OBJ_DIR)/ $(MOD_DIR)/

$(MOD_DIR)/:
	mkdir -p $@

$(OBJ_DIR)/:
	mkdir -p $@

.phony: clean
clean:
	rm -r $(MOD_DIR)/*.mod $(OBJ_DIR)/*.o $(EXEC)

.phony: cleanrepo
cleanrepo:
	cd test/DIIID-helicon
	./cleanrun.sh
	cd ../DIIID-whistler
	./cleanrun.sh
	cd ../../
	cd examples/DIIID-helicon
	./cleanrun.sh
	cd ../DIIID-whister
	./cleanrun.sh
	cd ../../
