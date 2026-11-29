ROOT_DIR := $(shell dirname $(realpath $(lastword $(MAKEFILE_LIST))))
THREADS ?= 4
UNAME_M := $(shell uname -m)
UNAME_S := $(shell uname -s)

export LIBCUCKOO = -I${ROOT_DIR}/lib/libcuckoo
export INTERVAL_TREE = -I${ROOT_DIR}/lib/interval_tree
export LEMON = -I${ROOT_DIR}/lib/lemon
export BIN_DIR = ${ROOT_DIR}/bin
export MINIMAP2_DIR = ${ROOT_DIR}/lib/minimap2
export SAMTOOLS_DIR = ${ROOT_DIR}/lib/samtools-1.9

# Enable ARM64 NEON on both macOS (arm64) and Linux (aarch64)
ifneq (,$(filter arm64 aarch64,$(UNAME_M)))
	export arm_neon=1
	export aarch64=1
endif

# Optional libdeflate auto-detection (set USE_LIBDEFLATE=0 to disable)
USE_LIBDEFLATE ?= 1
LIBDEFLATE_INC :=
LIBDEFLATE_LIB :=
SAMTOOLS_LIBDEFLATE_OPT :=
HAVE_LIBDEFLATE := 0

ifeq ($(USE_LIBDEFLATE),1)
  ifneq ($(LIBDEFLATE_PREFIX),)
    ifneq ($(wildcard $(LIBDEFLATE_PREFIX)/include/libdeflate.h),)
      LIBDEFLATE_INC := -I$(LIBDEFLATE_PREFIX)/include
      LIBDEFLATE_LIB := -L$(LIBDEFLATE_PREFIX)/lib
      HAVE_LIBDEFLATE := 1
    endif
  else ifneq ($(wildcard /opt/homebrew/include/libdeflate.h),)
    LIBDEFLATE_INC := -I/opt/homebrew/include
    LIBDEFLATE_LIB := -L/opt/homebrew/lib
    HAVE_LIBDEFLATE := 1
  else ifneq ($(wildcard /usr/local/include/libdeflate.h),)
    LIBDEFLATE_INC := -I/usr/local/include
    LIBDEFLATE_LIB := -L/usr/local/lib
    HAVE_LIBDEFLATE := 1
  else ifneq ($(wildcard /usr/include/libdeflate.h),)
    LIBDEFLATE_INC :=
    LIBDEFLATE_LIB :=
    HAVE_LIBDEFLATE := 1
  endif
endif

ifeq ($(HAVE_LIBDEFLATE),1)
	export CXXFLAGS += -DHAVE_LIBDEFLATE ${LIBDEFLATE_INC}
	export LDFLAGS += ${LIBDEFLATE_LIB} -ldeflate
	SAMTOOLS_LIBDEFLATE_OPT := --with-libdeflate
endif

export CXXFLAGS += ${LIBCUCKOO} ${INTERVAL_TREE} ${LEMON} -I${MINIMAP2_DIR}
export LDFLAGS += -lz -L${MINIMAP2_DIR} -lminimap2

SAMTOOLS_CFLAGS := -g -Wall -O3 -fcommon
SAMTOOLS_CPPFLAGS := ${LIBDEFLATE_INC}
SAMTOOLS_LDFLAGS := ${LIBDEFLATE_LIB}

.PHONY: clean all profile debug minimap2 samtools

.DEFAULT_GOAL := all

${BIN_DIR}/huskyasm-minimap2:
	$(MAKE) -C ${MINIMAP2_DIR} -j ${THREADS}
	cp ${MINIMAP2_DIR}/minimap2 ${BIN_DIR}/huskyasm-minimap2

minimap2: ${BIN_DIR}/huskyasm-minimap2

samtools: ${BIN_DIR}/huskyasm-samtools

${BIN_DIR}/huskyasm-samtools:
	cd ${SAMTOOLS_DIR} && CFLAGS="${SAMTOOLS_CFLAGS}" CPPFLAGS="${SAMTOOLS_CPPFLAGS}" LDFLAGS="${SAMTOOLS_LDFLAGS}" ./configure --without-curses --disable-bz2 --disable-lzma --enable-plugins ${SAMTOOLS_LIBDEFLATE_OPT}
	$(MAKE) samtools -C ${SAMTOOLS_DIR} -j ${THREADS}
	cp ${SAMTOOLS_DIR}/samtools ${BIN_DIR}/huskyasm-samtools

all: minimap2 samtools
	$(MAKE) release -C src -j ${THREADS}

profile: minimap2 samtools
	$(MAKE) profile -C src -j ${THREADS}

debug: minimap2 samtools
	$(MAKE) debug -C src -j ${THREADS}

clean:
	$(MAKE) clean -C src
	$(MAKE) clean -C ${MINIMAP2_DIR}
	$(MAKE) clean-all -C ${SAMTOOLS_DIR}
	rm -f ${BIN_DIR}/huskyasm-minimap2 ${BIN_DIR}/huskyasm-samtools ${BIN_DIR}/huskyasm-modules
	rm -f ${BIN_DIR}/flye-minimap2 ${BIN_DIR}/flye-samtools ${BIN_DIR}/flye-modules
	rm -rf ${ROOT_DIR}/huskyasm/_bin ${ROOT_DIR}/build ${ROOT_DIR}/dist
