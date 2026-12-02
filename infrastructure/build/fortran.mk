##############################################################################
# (c) Crown copyright 2020 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
# Some content in this file was generated or refactored with assistance from
# - Met Office GitHub Copilot Enterprise (Claude Opus 5.5); PR #514.
#
# These environment variables are set up:
#
# FC: Fortran compiler command
# FORTRAN_COMPILER: The compiler determined to be in use
# FFLAGS: Fortran compiler flags including "-I" module file locations
# LD: Linker command, probably the same as FC
# MPILD: MPI linker command
# LDFLAGS: Linker flags including "-L" library locations
#
###############################################################################

# The default value of FC is almost always "f77" which is of no use to us.
# An empty FC is also of no use.
ifneq "$(or $(filter default, $(origin FC)), $(filter x, x$(FC)))" ""
  $(error The FC environment variable must be set to a Fortran compiler command)
endif

# Make compiler macros available...
#
# Sometimes FC holds a full path which needs to be stripped off. It may also
# include a version number which also needs to go.
#
FORTRAN_COMPILER := $(firstword $(subst -, ,$(notdir $(FC))))

ifdef CRAY_ENVIRONMENT
  ifeq '$(PE_ENV)' 'CRAY'
    FORTRAN_COMPILER = crayftn
  else ifeq '$(PE_ENV)' 'INTEL'
    FORTRAN_COMPILER = ifort
  else ifeq '$(PE_ENV)' 'GNU'
    FORTRAN_COMPILER = gfortran
  else ifeq '$(PE_ENV)' 'PGI'
    FORTRAN_COMPILER = pgfortran
  else
    $(error Unrecognised Cray programming environment)
  endif
endif

include $(LFRIC_BUILD)/fortran/$(FORTRAN_COMPILER).mk

# Preprocessor-specific settings are picked up from fpp/<name>.mk, where
# <name> is the preprocessor command stripped of any path. FPP should name
# only the program; its options belong in that file, which must exist. Such a
# file may set:
#
# FPPFLAGS: append (+=) any options the preprocessor always needs, including
#           the one which suppresses line markers.
# FPP_INPUT_FLAGS: options placed immediately before the input filename.
# FPP_OPENMP_FLAGS: options which enable OpenMP, defining _OPENMP. These are
#                   used when OPENMP is one of the FFLAG_GROUPS.
# FPP_DEFINES_COMPILER_MACROS: non-empty if the preprocessor defines the
#                              compiler identification macros itself. This
#                              defaults to true when the preprocessor is the
#                              compiler in use.
#
FPPFLAGS =
FPP_NAME := $(notdir $(firstword $(FPP)))
FPP_SETTINGS := $(LFRIC_BUILD)/fpp/$(FPP_NAME).mk
ifeq ($(FPP_NAME),)
  $(error The FPP environment variable must be set to a preprocessor command)
endif
ifeq ($(wildcard $(FPP_SETTINGS)),)
  $(error Unsupported preprocessor "$(FPP_NAME)": no settings file $(FPP_SETTINGS))
endif
include $(FPP_SETTINGS)

FPP_DEFINES_COMPILER_MACROS ?= $(filter $(FORTRAN_COMPILER),$(FPP_NAME))

ifeq ($(FPP_DEFINES_COMPILER_MACROS),)
  FPPFLAGS += $(FPP_COMPILER_MACROS)
endif
FPPFLAGS += $(FPP_VERSION_MACROS)

# Preprocess with OpenMP to match compilation, so that _OPENMP is defined.
#
ifneq ($(filter OPENMP,$(FFLAG_GROUPS)),)
  FPPFLAGS += $(FPP_OPENMP_FLAGS)
endif

export FORTRAN_COMPILER F_MOD_DESTINATION_ARG F_MOD_SOURCE_ARG FPP FPPFLAGS FPP_INPUT_FLAGS

FFLAGS += $(FFLAGS_COMPILER)

export FFLAGS LDFLAGS_COMPILER
