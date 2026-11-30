##############################################################################
# (c) Crown copyright 2026 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
# Some content in this file was generated or refactored with assistance from
# - Met Office GitHub Copilot Enterprise (Claude Opus 5.5); PR #XXX.
#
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
