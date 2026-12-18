# -----------------------------------------------------------------------------
# Setup...
# -----------------------------------------------------------------------------

# List of executables...
EXC = atm2grid atm_conv atm_dist atm_init atm_select atm_split atm_stat cape day2doy doy2day jsec2time met_check_dt met_conv met_lapse met_map met_prof met_sample met_spec met_subgrid met_zm time2jsec sedi tnat trac tropo tropo_clim tropo_sample tropo_zm wind

# List of tests...
TESTS = atm_test cli_test compress_test coord_test depo_test dt_test interoper_test met_test tools_test trac_test tropo_test

# Installation directory...
DESTDIR ?= ../bin

# Include directories...
INCDIR += -I ../libs/build/include

# Library directories...
LIBDIR += -L ../libs/build/lib -L ../libs/build/lib64

# Compiler (gcc, icx, nvc, or clang)...
COMPILER ?= gcc

# User-defined preprocessor macros...
DEFINES ?=

# Compile for MPI...
MPI ?= 0

# MPI C compiler wrapper...
MPICC ?= mpicc

# MPI Fortran compiler wrapper...
MPIFC ?= mpifort

# Compile for domain decomposition (experimental)...
DD ?= 0

# Compile for GPUs...
GPU ?= 0

# GPU memory pinning (for GH200)...
GPU_PIN ?= 0

# Static linking...
STATIC ?= 0

# Optimization flags...
OPT ?= -O3

# Optimization information...
INFO ?= 0

# Compile for profiling...
PROF ?= 0

# Compile for coverage testing...
COV ?= 0

# Enable cuRAND random number generators...
CURAND ?= 0

# Enable Thrust sorting code...
THRUST ?= 0

# Enable netCDF-4 compression filters...
NC4_FILTERS ?= 1

# Enable zfp compression...
ZFP ?= 0

# Enable zstd compression...
ZSTD ?= 0

# Enable LZ4 compression...
LZ4 ?= 0

# Enable SZ3 compression...
SZ3 ?= 0

# Enable ecCodes for reading GRIB data...
ECCODES ?= 0

# Enable KPP chemistry module (experimental)...
KPP ?= 0

# Enable cmultiscale compression (experimental)...
CMS ?= 0

# Path to cmultiscale library (experimental)...
CMSDIR ?= ../../cmultiscale/cmultiscale

# -----------------------------------------------------------------------------
# Set compiler flags...
# -----------------------------------------------------------------------------

# Get git version...
VERSION ?= $(shell git describe --abbrev=6 --dirty --always --tags 2>/dev/null || echo unknown)

# Set CC and CFLAGS...
CFLAGS += $(INCDIR) $(DEFINES) -DVERSION=\"$(VERSION)\" $(OPT) -g
ifeq ($(COMPILER),gcc)
  CC=gcc
  CFLAGS += -DHAVE_INLINE -pedantic -Werror -Wall -W -Wmissing-prototypes -Wconversion -Wshadow -Wpointer-arith -Wcast-qual -Wcast-align -Wnested-externs -Wno-long-long -Wmissing-declarations -Wredundant-decls -Winline -fno-common -fshort-enums -fopenmp
else ifeq ($(COMPILER),icx)
  CC=icx
  CFLAGS += -DHAVE_INLINE -pedantic -Wall -W -Wmissing-prototypes -Wconversion -Wshadow -Wpointer-arith -Wcast-qual -Wcast-align -Wnested-externs -Wno-long-long -Wmissing-declarations -Wredundant-decls -Winline -fno-common -fshort-enums -fopenmp
else ifeq ($(COMPILER),nvc)
  CC=nvc
  CFLAGS += -mp
else ifeq ($(COMPILER),clang)
  CC=clang
  CFLAGS += -DHAVE_INLINE -pedantic -Werror -Wall -W -Wmissing-prototypes -Wconversion -Wshadow -Wpointer-arith -Wcast-qual -Wcast-align -Wnested-externs -Wno-long-long -Wmissing-declarations -Wredundant-decls -Winline -fno-common -fshort-enums -fopenmp
else
  $(error Compiler $(COMPILER) not supported)
endif

# Set FC and FCFLAGS...
ifeq ($(COMPILER),gcc)
  FC=gfortran
  FCFLAGS=-Wall -fopenmp -g -fcheck=all -fbacktrace -mcmodel=medium -Wcharacter-truncation -cpp $(DEFINES) $(OPT)
  FPPFLAGS=-cpp -E -P $(DEFINES)
else ifeq ($(COMPILER),icx)
  FC=ifort
  FCFLAGS=-warn -qopenmp -g -check=all -traceback -mcmodel=medium -fpp $(DEFINES) $(OPT)
  FPPFLAGS=-fpp -E -P $(DEFINES)
else ifeq ($(COMPILER),nvc)
  FC=nvfortran
  FCFLAGS=-Wall -fopenmp -g -traceback -mcmodel=medium -Mlarge_arrays -Mpreprocess $(DEFINES) $(OPT) -Mdclchk -Mstandard -Mbounds -Mchkptr  -Mchkstk -Minfo
  FPPFLAGS=-Mpreprocess -E $(DEFINES)
else ifeq ($(COMPILER),clang)
  $(warning Compiler $(COMPILER) does not support Fortran wrapper)
endif

export CC FC DEFINES FPPFLAGS

# Compile for GPUs...
ifeq ($(GPU),1)
  ifeq ($(COMPILER),gcc)
    CFLAGS += -fopenacc -foffload=-lm
  else ifeq ($(COMPILER),nvc)
    CFLAGS += -acc -gpu=cc80,cc90
    ifeq ($(GPU_PIN),1)
      CFLAGS += -gpu=mem:separate:pinnedalloc
    endif
  else ifeq ($(COMPILER),clang)
    $(error OpenACC is not supported by the clang compiler)
  endif
endif

# Set LDFLAGS...
LDFLAGS += $(LIBDIR) -lgsl -lgslcblas -lnetcdf -lm
ifeq ($(STATIC),1)
  LDFLAGS += -lhdf5_hl -lhdf5 -lm -lz -lsz -lzstd
endif
ifeq ($(GPU),1)
  LDFLAGS += -L $(CUDA_PATH)/lib64 -lcudart
endif

# Compile with MPI...
MPICC ?= mpicc
ifeq ($(MPI),1)
  CC = $(MPICC)
  FC = $(MPIFC)
  CFLAGS += -DMPI
  FCFLAGS += -DMPI
  FPPFLAGS += -DMPI
endif

# Compile for domain decomposition...
ifeq ($(DD),1)
  CFLAGS += -DDD
  FCFLAGS += -DDD
  FPPFLAGS += -DDD
endif

# Optimization information...
ifeq ($(INFO),1)
  ifeq ($(COMPILER),gcc)
    CFLAGS += -fopt-info
  else ifeq ($(COMPILER),icx)
    CFLAGS += -fopt-info
  else ifeq ($(COMPILER),nvc)
    CFLAGS += -Minfo=all
  else ifeq ($(COMPILER),clang)
    $(error INFO flag not supported by clang compiler)
  endif
endif

# Compile for profiling...
ifeq ($(PROF),1)
  CFLAGS += -pg
endif

# Compile for coverage testing...
ifeq ($(COV),1)
  CFLAGS += --coverage
  FCFLAGS += --coverage
endif

# Compile with cuRAND...
ifeq ($(CURAND),1)
  ifeq ($(GPU),1)
    CFLAGS += -DCURAND
    LDFLAGS += -lcurand
  else
    $(error cuRAND requires compilation for GPUs)
  endif
endif

# KPP chemistry...
ifeq ($(KPP),1)
  CFLAGS += -DKPP
  LDFLAGS += -lkpp
endif

# Thrust sorting...
ifeq ($(THRUST),1)
  ifeq ($(GPU),1)
    ifneq ($(COMPILER),nvc)
      $(error GPU Thrust sorting requires COMPILER=nvc)
    endif
    CFLAGS += -DTHRUST -c++libs -fast
    LDFLAGS += -lthrustsort_gpu
  else
    CFLAGS += -DTHRUST 
    LDFLAGS += -lthrustsort_cpu -lstdc++ -lgomp 
  endif
endif

# zfp compression...
ifeq ($(ZFP),1)
  LDFLAGS += -lzfp
  CFLAGS += -DZFP
endif

# zstd compression...
ifeq ($(ZSTD),1)
  LDFLAGS += -lzstd
  CFLAGS += -DZSTD
endif

# netCDF-4 quantization and Zstandard filters...
ifeq ($(NC4_FILTERS),1)
  CFLAGS += -DNC4_FILTERS
endif

# LZ4 compression...
ifeq ($(LZ4),1)
  LDFLAGS += -llz4
  CFLAGS += -DLZ4
endif

# SZ3 compression...
ifeq ($(SZ3),1)
  LDFLAGS += -lSZ3c
  ifeq ($(STATIC),1)
    LDFLAGS += -lstdc++ -lm -lzstd
  endif
  CFLAGS += -DSZ3
endif

# cmultiscale compression...
ifeq ($(CMS),1)
  LIBDIR += -L $(CMSDIR)/builddir/
  LDFLAGS += -lcmultiscale
  ifeq ($(STATIC),1)
    LDFLAGS += -lstdc++
  endif
  INCDIR += -I $(CMSDIR)/src/cms_module/
  CFLAGS += -DCMS
endif

# ecCodes library...
ifeq ($(ECCODES),1)
  LDFLAGS += -leccodes
  ifeq ($(STATIC),1)
    LDFLAGS += -lstdc++ -lm
  endif
  CFLAGS += -DECCODES
endif

# Static compilation...
ifeq ($(STATIC),1)
  ifeq ($(NC4_FILTERS),1)
    $(error Static linking cannot be combined with NC4_FILTERS=1 because netCDF/HDF5 filter plugins load shared HDF5; use NC4_FILTERS=0)
  endif
  ifeq ($(CMS),1)
    $(error Static compilation does not work for CMS)
  endif
  ifeq ($(GPU),1)
    $(error Static compilation does not work for GPU)
  endif
  ifeq ($(MPI),1)
    $(error Static compilation does not work for MPI)
  endif
  ifeq ($(COMPILER),clang)
    $(error Static compilation does not work for clang compiler)
  endif
  CFLAGS += -static
endif

# Domain decomposition...
ifeq ($(DD),1)
  ifeq ($(MPI),0)
    $(error The domain decomposition does not work without MPI)
  endif
endif

# Pass the effective build configuration to test-local helper programs.
# VERSION is passed separately to avoid reparsing its quoted C string in Bash.
MPTRAC_TEST_CFLAGS = $(filter-out -DVERSION=%,$(CFLAGS))
MPTRAC_TEST_LDFLAGS = $(LDFLAGS)
MPTRAC_TEST_VERSION = $(VERSION)
export MPTRAC_TEST_CFLAGS MPTRAC_TEST_LDFLAGS MPTRAC_TEST_VERSION

# -----------------------------------------------------------------------------
# Targets...
# -----------------------------------------------------------------------------

.PHONY: all check clean coverage coverage_report cppcheck dist doxygen indent install lib lizard mkdocs print-exc strip uninstall wrapper

all: $(EXC)
	rm -f *~

$(EXC): %: %.c mptrac.o
	$(CC) $(CFLAGS) -o $@ $< mptrac.o $(LDFLAGS)

mptrac.o: mptrac.c mptrac.h Makefile
	$(CC) $(CFLAGS) -c -o mptrac.o mptrac.c

mptrac_fortran.o: mptrac_fortran.f90 mptrac.h Makefile
	$(FC) $(FCFLAGS) -o mptrac_fortran.o -c mptrac_fortran.f90 $(LDFLAGS)

trac_fortran: trac_fortran.f90 mptrac_fortran.o mptrac.o
	$(FC) $(FCFLAGS) $(filter -acc,$(CFLAGS)) -o trac_fortran trac_fortran.f90 mptrac_fortran.o mptrac.o $(LDFLAGS)

wrapper: trac_fortran

wrapper_test: wrapper

print-exc:
	@printf '%s\n' $(EXC)

$(TESTS) cms_test dd_test gpu_test grib_test kpp_test wrapper_test: all
	@(echo "\n===== Running \"$@\" ... =====") ; \
	  cd ../tests/$@ ; ./run.sh \
	  && (echo "\n===== Test \"$@\" passed! =====") \
	  || (echo "\n===== Test \"$@\" failed! =====" ; exit 1)

check: $(TESTS)

clean:
	rm -rf $(EXC) met_test_probe trac_fortran lib* *.o *.mod *.gcda *.gcno *.gcov coverage* *~

coverage:
	$(MAKE) clean
	$(MAKE) COV=1 ZSTD=$(ZSTD) NC4_FILTERS=$(NC4_FILTERS) LZ4=$(LZ4) ZFP=$(ZFP) SZ3=$(SZ3) ECCODES=$(ECCODES) all
	$(MAKE) COV=1 ZSTD=$(ZSTD) NC4_FILTERS=$(NC4_FILTERS) LZ4=$(LZ4) ZFP=$(ZFP) SZ3=$(SZ3) ECCODES=$(ECCODES) check
	$(MAKE) coverage_report
	genhtml coverage.info --branch-coverage --legend --frames --output-directory=coverage

coverage_report:
	lcov --capture --branch-coverage --no-external --directory . --output-file=coverage.info

cppcheck:
	cppcheck --enable=all ./

dist:
	cd .. && git ls-files -z | tar --null --files-from=- \
          --transform 's|^|mptrac_$(VERSION)/|' \
          -czvf mptrac_$(VERSION).tgz

doxygen:
	cd ../docs && rm -rf docs/html && doxygen --version && doxygen

indent:
	indent -br -brf -brs -bfda -ce -cdw -lp -npcs -npsl *.c *.h

install: all
	mkdir -p $(DESTDIR) && cp $(EXC) $(DESTDIR)

lib: mptrac.c mptrac.h Makefile
ifeq ($(STATIC),1)
	$(CC) $(CFLAGS) -c -o mptrac.o mptrac.c
	ar rcs libmptrac.a mptrac.o
else
	$(CC) $(CFLAGS) -shared -fPIC -o libmptrac.so mptrac.c
endif

lizard:
	lizard -s cyclomatic_complexity

mkdocs:
	cd ../docs && mkdocs build

strip:
	strip $(EXC)

uninstall:
	cd $(DESTDIR) && rm $(EXC)
