# ------------- #
# Configuration #
# --------------#
SHELL:=/bin/bash

.DELETE_ON_ERROR:
.PHONY: help

help:
	@echo "This makefile executes the scGSECA pipeline."
	@echo ""
	@echo "It depends upon the makefiles in Rules folder:"
	@ls Rules
	@echo "Open them to look at the variuos analysis steps."
	@echo ""
	@echo "To execute pipeline, run:"
	@echo ""
	@echo "make all_scgseca"
	@echo ""

#include Rules/test.mk
-include Rules/datasets.mk
include Rules/annotation.mk
include Rules/scgseca.mk
include Rules/results.mk
