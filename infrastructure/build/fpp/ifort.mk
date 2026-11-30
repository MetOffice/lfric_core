##############################################################################
# (c) Crown copyright 2026 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
# Settings for using ifort as preprocessor.
#
# Preprocess only, writing to the file given by -o. Note that the driver's -P
# does not suppress line markers; -Wp,-P passes that option to fpp.
#
FPPFLAGS += -P -Wp,-P

# Force free-form Fortran preprocessing, even for the nonstandard .X90
# extension. -Tf must immediately precede the input filename.
#
FPP_INPUT_FLAGS ?= -free -fpp -Tf

# Enables OpenMP, defining _OPENMP.
#
FPP_OPENMP_FLAGS = -qopenmp
