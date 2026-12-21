binPath=${rootPath}
libPath=${rootPath}

sonLibRootPath=deps/sonLib
sonLibPath=${sonLibRootPath}/lib

halRootPath=deps/hal
halPath=${halRootPath}/lib
halIncPath=${halRootPath}/api/inc

# HAL format 3 (hal's format3/), which hal2vg reads beside HDF5 and mmap: its library and the
# two it is built on, liftmap and twobit64 (hal's submodules).  hal builds liftmap with its
# HTTP backend when libcurl links (not in a -static build without a static libcurl), so
# libcurl is linked when the library calls it, as hal's own format3/Makefile does
hal3IncPath=${halRootPath}/format3/inc
hal3Libs = ${halPath}/libHal3.a ${halRootPath}/submodules/twobit64/libtwobit64.a ${halRootPath}/submodules/liftmap/libliftmap.a
hal3LDLIBS = $(shell nm ${halRootPath}/submodules/liftmap/libliftmap.a 2>/dev/null | grep -q ' U curl_easy_init' && echo -lcurl)

libbdsgPath=${rootPath}/deps/libbdsg-easy

jemallocPath=${rootPath}/deps/jemalloc

include  ${sonLibRootPath}/include.mk

# The pinch graph is millions of small, same-sized allocations.  glibc malloc puts an
# 8 byte header on each and rounds up to 16, so a 48 byte pinch segment really costs 64;
# jemalloc keeps its metadata out of band and has a 48 byte size class.  That is worth
# well over 15% of peak memory on a large conversion.
# Disabled on Mac (as in cactus) and under the address sanitizer, which brings its own
# allocator.  Set DISABLE_JEMALLOC=1 to link the system allocator instead.
# note: sonLib's include.mk sets SYS from uname
jemalloc = on
ifeq (${SYS},Darwin)
	jemalloc = off
endif
ifeq (${CGL_DEBUG},ultra)
	jemalloc = off
endif
ifdef DISABLE_JEMALLOC
	jemalloc = off
endif

# OpenMP.  The binaries here only call the omp_ API (the parallel loops are in libbdsg), so they
# need its header and library but no -fopenmp to compile.  Apple clang has no -fopenmp, and
# Homebrew's libomp is keg-only, so on Mac they are found through brew.
ifeq (${SYS},Darwin)
	libompPrefix := $(shell brew --prefix libomp 2>/dev/null)
	ifneq (${libompPrefix},)
		CXXFLAGS += -I${libompPrefix}/include
		ompLibs = -L${libompPrefix}/lib
	endif
	ompLibs += -lomp
else
	ompLibs = -fopenmp
endif

CFLAGS += -I ${sonLibPath}  -I ${halPath} -I ${halIncPath}
CXXFLAGS += -std=c++20 -I ${sonLibPath}  -I ${halPath} -I ${halIncPath} -I ${hal3IncPath} -I ${libbdsgPath}/include -UNDEBUG
basicLibs = ${halPath}/libHal.a ${sonLibPath}/stPinchesAndCacti.a ${sonLibPath}/sonLib.a ${sonLibPath}/cuTest.a ${libbdsgPath}/lib/libbdsg.a ${libbdsgPath}/lib/libhandlegraph.a ${libbdsgPath}/lib/libsdsl.a ${libbdsgPath}/lib/libdivsufsort.a ${libbdsgPath}/lib/libdivsufsort64.a
ifeq (${jemalloc},on)
	basicLibs += ${jemallocPath}/lib/libjemalloc.a
	CXXFLAGS += -DHAVE_JEMALLOC
endif
# note the := : basicLibsDependencies is used as make prerequisites, so it must
# capture only the archives, before the -l flags below are appended
basicLibsDependencies := ${basicLibs}

# hal's hdf5Filters.cpp implements custom HDF5 lz4/zstd codecs, so libHal.a now
# carries LZ4_/ZSTD_ references.  h5c++'s wrapper config doesn't pull these in,
# so every binary linking libHal.a needs them spelled out.  halMergeChroms also
# calls zlib itself, to deflate chunks as HDF5 does.  Ubuntu's h5c++ adds -lz for
# its static hdf5, but Homebrew's links the shared hdf5 alone, so it's named too.
basicLibs += -llz4 -lzstd -ljansson -lz

# hdf5 compilation is done through its wrappers.
# we can speficy our own (sonlib) compilers with these variables:
HDF5_CXX = ${cpp}
HDF5_CXXLINKER = ${cpp}
HDF5_CC = ${cxx}
HDF5_CCLINKER = ${cxx} 
cpp = h5c++ ${h5prefix}
cxx = h5cc ${h5prefix}

# add compiler flag and kent paths if udc is enabled
# relies on KENTSRC containing path to top level kent/ dir
# and MACHTYPE being specified
ifdef ENABLE_UDC
#  Find samtabix as in kent/src/inc/common.mk:
	ifeq (${SAMTABIXDIR},)
		SAMTABIXDIR = /hive/data/outside/samtabix/${MACHTYPE}
	endif

	basicLibs += ${KENTSRC}/src/lib/${MACHTYPE}/jkweb.a  ${SAMTABIXDIR}/libsamtabix.a -lssl -lcrypto
endif

