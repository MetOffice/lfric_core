##############################################################################
# Copyright (c) 2017,  Met Office, on behalf of HMSO and Queen's Printer
# For further details please refer to the file LICENCE which you
# should have received as part of this distribution.
##############################################################################
# Some content in this file was generated or refactored with assistance from
# - Met Office GitHub Copilot Enterprise (Claude Opus 5.5); PR #514.
#
# Various things specific to the GNU Fortran compiler.
##############################################################################
#
# This macro is evaluated now (:= syntax) so it may be used as many times as
# desired without wasting time rerunning it.
#
GFORTRAN_VERSION := $(shell $(FC) -dumpversion 2>&1 \
                    | awk -F . '{ printf "%02i%02i%02i", $$1, $$2, $$3 }')
$(info ** Chosen GNU Fortran compiler version $(GFORTRAN_VERSION))

# Compiler version encoded as major*1000000 + minor*1000 + patch, as used by
# UM-derived source. These macros are always defined, whichever preprocessor
# is used, since no compiler defines them itself.
#
FORTRAN_VERSION_CODE := $(shell $(FC) -dumpfullversion -dumpversion 2>&1 \
     | awk -F . '{ printf "%d", $$1*1000000 + $$2*1000 + $$3 }')
FPP_VERSION_MACROS = -DGNU_FORTRAN=$(FORTRAN_VERSION_CODE)

ifeq ($(shell test $(GFORTRAN_VERSION) -lt 040900; echo $$?), 0)
  $(error GFortran is too old to build dynamo. Must be at least 4.9.0)
endif

F_MOD_DESTINATION_ARG     = -J
F_MOD_SOURCE_ARG          = -I

FFLAGS_OPENMP  = -fopenmp
LDFLAGS_OPENMP = -fopenmp

FFLAGS_COMPILER           = -ffree-line-length-none
FFLAGS_NO_OPTIMISATION    = -O0
FFLAGS_SAFE_OPTIMISATION  = -Og
FFLAGS_RISKY_OPTIMISATION = -Ofast
FFLAGS_DEBUG              = -g
FFLAGS_WARNINGS           = -Wall -Werror=conversion -Werror=unused-variable \
                            -Werror=character-truncation -Werror=unused-value \
                            -Werror=tabs
FFLAGS_UNIT_WARNINGS      = -Wall -Wconversion -Wunused-variable \
                            -Wcharacter-truncation -Werror=unused-value \
                            -Werror=tabs
FFLAGS_INIT               = -finit-integer=31173 -finit-real=snan \
                            -finit-logical=true -finit-character=85
FFLAGS_RUNTIME            = -fcheck=all -ffpe-trap=invalid,zero,overflow
# fast-debug flags set separately as Intel compiler needs platform-specific control on them
FFLAGS_FASTD_INIT         = $(FFLAGS_INIT)
FFLAGS_FASTD_RUNTIME      = $(FFLAGS_RUNTIME)

# Option for checking code meets Fortran standard - currently 2008
FFLAGS_FORTRAN_STANDARD   = -std=f2008

LDFLAGS_COMPILER =

utilities/traceback_mod.o utilities/traceback_mod.mod: private FFLAGS_EXTRA = -fall-intrinsics

# TODO - Remove the -fallow-arguments-mismatch flag when MPICH no longer fails
#        to build as a result of its mismatched arguments (see ticket summary
#        for #2549 for reasoning).
ifeq ($(shell test $(GFORTRAN_VERSION) -ge 100000; echo $$?), 0)
	FFLAGS_COMPILER += -fallow-argument-mismatch
endif

# Because Fortran source is preprocessed on import, it may be done by a
# generic preprocessor such as cpp rather than the compiler. In that case the
# compiler identification macros in FPP_COMPILER_MACROS are added to FPPFLAGS
# as though the compiler had done so (see fortran.mk).
#
FPP_COMPILER_MACROS = -D__GFORTRAN__
