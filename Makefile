# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index models tutorial-focusing tutorial-flume tutorial-ocean tutorial-resonances tutorial-mmt-turbulence growth focus sea balance spectrum repeat water derivation bottom groups choice planar fetch ocean resonances problems reference
.NOTPARALLEL:
.PHONY: docs check tutorials figures measure modulation balances spectra methods depth surface bottom sidebands group choice encounter projection
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no --project=. docs/examples/tut_focusing.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_flume.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_ocean.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_resonances.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_mmt_turbulence.jl
measure: modulation balances spectra methods depth surface bottom sidebands group choice encounter projection figures
methods:
	$(JULIA) --startup-file=no --project=. docs/measure.jl
modulation docs/data/field.csv:
	$(JULIA) --startup-file=no --project=. docs/modulation.jl
surface:
	$(JULIA) --startup-file=no --project=. docs/surface.jl
bottom:
	$(JULIA) --startup-file=no --project=. docs/bottom.jl
sidebands:
	$(JULIA) --startup-file=no -t 6 --project=. docs/sidebands.jl
choice:
	$(JULIA) --startup-file=no -t 6 --project=. docs/choice.jl
encounter:
	$(JULIA) --startup-file=no -t 3 --project=. docs/encounter.jl
projection:
	$(JULIA) --startup-file=no --project=. docs/projection.jl
group:
	$(JULIA) --startup-file=no -t 6 --project=. docs/group.jl
depth:
	$(JULIA) --startup-file=no --project=. docs/depth.jl
balances:
	$(JULIA) --startup-file=no --project=. docs/balances.jl
spectra:
	for sign in -1 1; do for seed in 1 2; do \
		$(JULIA) --startup-file=no --project=. docs/spectrum.jl $$sign $$seed || exit 1; \
	done; done
figures: docs/data/field.csv
	$(PYTHON) -B docs/plots/draw.py
	$(JULIA) --startup-file=no --project=. docs/plots/tutorials.jl $(PYTHON)
