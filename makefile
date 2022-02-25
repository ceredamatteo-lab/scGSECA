# ------------- #
# Configuration #
# --------------#
SHELL:=/bin/bash

.DELETE_ON_ERROR:

#include Rules/test.mk
include Rules/datasets.mk
include Rules/annotation.mk
include Rules/scgseca.mk
include Rules/results.mk
