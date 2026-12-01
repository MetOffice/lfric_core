##############################################################################
# (C) Crown copyright 2025 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
# Some content in this file was generated or refactored with assistance from
# - Met Office GitHub Copilot Enterprise (Claude Opus 5.5); PR #514.
#
# Various things specific to the Nvidia Fortran compiler.
##############################################################################
#
# This macro is evaluated now (:= syntax) so it may be used as many times as
# desired without wasting time rerunning it.
#
NVFORT_VERSION := $(shell nvfortran -V | awk '/^nvfortran +[0-9]+\.[0-9]+/ { split($$2, a, "[.-]"); printf "%03i%02i%02i\n", a[1],a[2],a[3] }')
$(info ** Chosen Nvidia Fortran compiler version $(NVFORT_VERSION))

# Compiler version encoded as major*1000000 + minor*1000 + patch, as used by
# UM-derived source. These macros are always defined, whichever preprocessor
# is used, since no compiler defines them itself.
#
FORTRAN_VERSION_CODE := $(shell echo $(NVFORT_VERSION) \
     | awk '{ printf "%d", int($$1/10000)*1000000 + int($$1/100)%100*1000 + $$1%100 }')
FPP_VERSION_MACROS = -DNVIDIA_FORTRAN=$(FORTRAN_VERSION_CODE)
ifeq ($(shell test $(NVFORT_VERSION) -lt 0241100; echo $$?), 0)
  $(error nvFort is too old to build LFRic. Must be at least 24.11)
endif

F_MOD_DESTINATION_ARG = -module$(SPACE)
F_MOD_SOURCE_ARG      = -I

FFLAGS_COMPILER           =
FFLAGS_COMPILER          += -Mfree -Mpreprocess
FFLAGS_NO_OPTIMISATION    = -O0
FFLAGS_SAFE_OPTIMISATION  = -O2 -Mnofma -Mnovect
FFLAGS_RISKY_OPTIMISATION = -Ofast
FFLAGS_DEBUG              = -g -traceback
FFLAGS_RUNTIME            =
# Option for checking code meets Fortran standard (not available for PGI)
FFLAGS_FORTRAN_STANDARD   =

LDFLAGS_COMPILER = -g

# Flags for OpenMP threading / OpenMP offloading / OpenACC Offloading
# The LFRIC_OFFLOAD_DIRECTIVES env_variable is also queried in the PSyclone
# script to generate matching directives
ifeq ("$(LFRIC_OFFLOAD_DIRECTIVES)", "omp")
    FFLAGS_OPENMP  = -mp=gpu -gpu=mem:managed
    LDFLAGS_OPENMP = -mp=gpu -gpu=mem:managed -cuda
else ifeq ("$(LFRIC_OFFLOAD_DIRECTIVES)", "acc")
    FFLAGS_OPENMP  = -acc=gpu -gpu=mem:managed -mp=multicore
    LDFLAGS_OPENMP = -acc=gpu -gpu=mem:managed -mp=multicore -cuda
else ifeq ("$(LFRIC_OFFLOAD_DIRECTIVES)", "omp_uniform")
    FFLAGS_OPENMP  = -mp=gpu -gpu=mem:unified,math_uniform
    LDFLAGS_OPENMP = -mp=gpu -gpu=mem:unified,math_uniform -cuda
else ifeq ("$(LFRIC_OFFLOAD_DIRECTIVES)", "acc_uniform")
    FFLAGS_OPENMP  = -acc=gpu -gpu=mem:unified,math_uniform -mp=multicore
    LDFLAGS_OPENMP = -acc=gpu -gpu=mem:unified,math_uniform -mp=multicore -cuda
else
    FFLAGS_OPENMP  = -mp
    LDFLAGS_OPENMP = -mp
endif

# Because Fortran source is preprocessed on import, it may be done by a
# generic preprocessor such as cpp rather than the compiler. In that case the
# compiler identification macros in FPP_COMPILER_MACROS are added to FPPFLAGS
# as though the compiler had done so (see fortran.mk).
#
FPP_COMPILER_MACROS = -D__NVCOMPILER
