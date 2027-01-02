include $(MACHINE_DIR)/compileropts.gnu
# module load  cray-hdf5
# module load cray-netcdf
FC = ftn

NETCDF_INCLUDE_DIR = ${NETCDF_DIR}/include


LIBS += -L$(NETCDF_DIR)/lib -lnetcdff -lnetcdf
INCLUDE_DIRS +=  -I ${NETCDF_INCLUDE_DIR}

F90FLAGS += -cpp -O2 -fno-align-commons
