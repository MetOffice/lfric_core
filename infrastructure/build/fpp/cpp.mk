##############################################################################
# (c) Crown copyright 2026 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
# Settings for using cpp as preprocessor.
#
# Traditional mode avoids mangling Fortran, e.g. "//" concatenation and
# apostrophes.
#
FPPFLAGS += -traditional-cpp

# Suppress line markers.
#
FPPFLAGS += -P

# cpp needs no additional options before the input filename.
#
FPP_INPUT_FLAGS ?=

# cpp does not define Fortran compiler identification macros, so they are
# added from FPP_COMPILER_MACROS.
#
FPP_DEFINES_COMPILER_MACROS ?=

# Enables OpenMP, defining _OPENMP.
#
FPP_OPENMP_FLAGS = -fopenmp
