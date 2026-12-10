##############################################################################
# (c) Crown copyright Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
# Some content in this file was generated or refactored with assistance from
# - Met Office GitHub Copilot Enterprise (Claude Opus 5.5); PR #514.
#
# Various things specific to the amdflang compiler.
##############################################################################

$(info ** Chosen AMD Flang)

F_MOD_DESTINATION_ARG     = -J
F_MOD_SOURCE_ARG          = -I

FFLAGS_OPENMP  = -fopenmp
LDFLAGS_OPENMP = -fopenmp

FFLAGS_COMPILER           =
FFLAGS_NO_OPTIMISATION    = -O0
FFLAGS_SAFE_OPTIMISATION  = -O2
FFLAGS_RISKY_OPTIMISATION = -Ofast
FFLAGS_DEBUG              = -g
FFLAGS_WARNINGS           =
FFLAGS_UNIT_WARNINGS      =
FFLAGS_INIT               =
FFLAGS_RUNTIME            =
# fast-debug flags set separately as Intel compiler needs platform-specific control on them
FFLAGS_FASTD_INIT         = $(FFLAGS_INIT)
FFLAGS_FASTD_RUNTIME      = $(FFLAGS_RUNTIME)

# Option for checking code meets Fortran standard (flang only supports 2018)
FFLAGS_FORTRAN_STANDARD   = -std=f2018

LDFLAGS_COMPILER =

# Because Fortran source is preprocessed on import, it may be done by a
# generic preprocessor such as cpp rather than the compiler. In that case the
# compiler identification macros in FPP_COMPILER_MACROS are added to FPPFLAGS
# as though the compiler had done so (see fortran.mk).
#
# As of 17/11/2026, AOCC Flang does not set any macros so it is impossible to
# identify.
#
FPP_COMPILER_MACROS =
