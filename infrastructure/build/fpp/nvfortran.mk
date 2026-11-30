##############################################################################
# (c) Crown copyright 2026 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
# Settings for using nvfortran as preprocessor.
#
# Preprocess only, do not compile.
#
FPPFLAGS += -E

# nvfortran needs no additional options before the input filename.
#
FPP_INPUT_FLAGS ?=

# Enables OpenMP, defining _OPENMP.
#
FPP_OPENMP_FLAGS = -mp
