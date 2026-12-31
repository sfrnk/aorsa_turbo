# gfortran options


GF_VER := $(shell gfortran -dumpversion)
GF_MAJOR := $(firstword $(subst ., ,$(GF_VER)))
$(info gfortran $(GF_VER))

# gfortran 10 made argument type mismatches an error; older versions do not know
# the flag that turns this off. gfortran 11 builds the code without it.
ifeq ($(shell test "$(GF_MAJOR)" -ge 10 && echo yes),yes)
C13_ARGS = -fallow-argument-mismatch
else
C13_ARGS =
endif

COMMON_OPTION  = -cpp -fno-automatic -fdefault-real-8 -fdefault-double-8 --param=max-vartrack-size=1600000
COMMON_OPTION2 = -fdefault-real-8 -fdefault-double-8 
COMMON_OPTION3 = 
COMMON_OPTION4 = -fdefault-real-8 -fdefault-double-8  
#WARNING_FLAGS = -Wall -Wuninitialized -Wline-truncation  -Wcharacter-truncation  -Wsurprising  -Waliasing  -Wimplicit-interface  -Wno-unused-parameter  -fwhole-file -finit-real=snan -fcheck=all -ffpe-trap=invalid,zero  -fbacktrace -Wno-implicit-interface -Wno-conversion -fno-align-commons -fno-automatic -Wno-unused -Wno-unused-dummy-argument $(C13_ARGS) -Wno-compare-reals

#-fno-align-commons -Wno-unused -Wno-unused-dummy-argument
# -std=legacy -fdefault-real-8 -fdefault-double-8 
MOD_DIR_FLAG = -J $(MOD_DIR)
F90FLAGS += $(C13_ARGS)

# With optimization, gfortran 11 leaves out values of input/output lists like
#   (((f(i,j,k), i = 1, n(k)), j = 1, m), k = 1, l)
# (first bound depends on the last index; cql3d_setup.f90 has such lists)
F90FLAGS += -fno-frontend-optimize

# threads, and vector math in the kernels (needs -ffast-math in gfortran)
OPENMP_FLAG = -fopenmp
FAST_MATH_FLAG = -ffast-math

ORBIT_F_WARNING_FLAGS += -ffpe-trap=invalid 

