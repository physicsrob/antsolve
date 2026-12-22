# Run from the repository root. PY and SCI can refer to the same Python.
WORKSPACE := $(if $(filter .worktrees,$(notdir $(abspath ..))),../..,.)
PY ?= $(or $(wildcard .venv/bin/python),$(wildcard $(WORKSPACE)/.venv/bin/python),python3)
SCI ?= $(or $(wildcard .venv-scipy/bin/python),$(wildcard $(WORKSPACE)/.venv-scipy/bin/python),$(PY))
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export TORCHINDUCTOR_CACHE_DIR=$(CURDIR)/.build/inductor
export TORCHINDUCTOR_COMPILE_THREADS=2
export PYTHONHASHSEED=0
.NOTPARALLEL:
.DEFAULT_GOAL := test-backend
.PHONY: test-compat compat-replay
# Offline compatibility checks. Optional archives enable extra source checks.
NEC_MODEL_CACHE ?= $(if $(wildcard .build/model-sources),.build/model-sources,)
REPLAY_DIR ?= .build/compat-replay
test-compat: .build/fused.so
	NEC_MODEL_CACHE="$(NEC_MODEL_CACHE)" $(PY) -m unittest \
		tests.test_fortran_reference tests.test_public_models tests.test_lineage \
		tests.test_printed tests.test_historical tests.test_legacy_changes \
		tests.test_paper_tables tests.test_lifetimes tests.test_intermediates tests.test_trace_1981 \
		tests.test_ngf tests.test_frozen tests.test_limits tests.test_surfaces tests.test_coverage \
		tests.test_ground_reference tests.test_joins tests.test_patch_join \
		tests.test_impedance tests.test_printed_candidate tests.test_diagnostics \
		tests.test_grammar tests.test_grammar_printed tests.test_program \
		tests.test_compatibility tests.test_boundaries \
		tests.test_compatibility_evidence tests.test_sequences tests.test_contracts \
		tests.test_smoke tests.test_frequency tests.test_physics_validation
	$(SCI) -m unittest tests.test_physics_validation_science
	$(PY) -m compatibility.scorecard
	$(PY) -m compatibility.contracts.audit --live --paired compatibility/evidence
	$(PY) -m compatibility.contracts.audit --live --probes
	$(PY) -m compatibility.coverage
	$(PY) -m compatibility.diagnostics --check
compat-replay:
	$(PY) -m compatibility.replay --science-python "$(SCI)" --output "$(REPLAY_DIR)"
.PHONY: test test-core test-probe formats test-formats sweep torch-study test-torch text-io plain capture compare study physics reference reuse performance compile all report pack
test-core:
	$(PY) -m unittest tests.test_core tests.test_listing tests.test_screen tests.test_networks
test: test-backend test-core test-torch .build/fused.so
	$(PY) -m unittest tests.test_tensor tests.test_results
	$(SCI) -m unittest tests.test_updates tests.test_extensions
test-torch: .build/fused.so
	$(PY) -m unittest tests.test_torch_op
torch-study: .build/probe.so .build/fused.so
	$(PY) -m experiments.tensor.torch_study
	$(PY) -m experiments.incremental.torch_ports
test-probe: .build/probe.so .build/text_io.so
	$(SCI) -m unittest tests.test_probe
	$(PY) -m unittest tests.test_text_io
formats:
	$(PY) -m experiments.reference.fortran_records
test-formats:
	$(PY) -m unittest tests.test_fortran
text-io: .build/text_io.so
	$(PY) -m experiments.reference.text_io
.build:
	mkdir -p .build
.build/probe.so: experiments/reference/probe.cpp | .build
	$(CXX) -std=c++17 -Wall -O2 -fPIC -shared $< -o $@ -ldl
.build/text_io.so: experiments/reference/text_io.cpp | .build
	$(CXX) -std=c++17 -Wall -O2 -fPIC -shared $< -o $@ -ldl
.build/fused.so: experiments/tensor/fused.cpp | .build
	$(CXX) -std=c++17 -Wall -O3 -march=native -fno-math-errno -fopenmp -shared -fPIC $< -o $@
plain:
	$(PY) -m experiments.reference.run --plain
	$(PY) -m experiments.reference.manual
	$(PY) -m experiments.reference.cebik
	$(PY) -m experiments.reference.guide
	$(PY) -m experiments.reference.networks
capture: .build/probe.so
	$(PY) -m experiments.reference.run
	$(PY) -m experiments.reference.execution
	$(PY) -m experiments.reference.challenge
	$(PY) -m experiments.reference.junctions
reference: capture plain
	$(PY) -m experiments.reference.roundtrip
	$(PY) -m experiments.decks --generate
compare:
	$(PY) -m experiments.tensor.compare
	$(PY) -m experiments.tensor.compare --large
	$(SCI) -m experiments.tensor.integrals
study:
	$(PY) -m experiments.gradients.study
	$(PY) -m experiments.gradients.recheck
	$(PY) -m experiments.gradients.band
	$(PY) -m experiments.gradients.boundaries
	$(PY) -m experiments.gradients.memory
physics:
	$(PY) -m experiments.reference.physics
	$(PY) -m experiments.reference.nbs
	$(SCI) -m experiments.tensor.ground_study
	$(SCI) -m experiments.tensor.ground_array
	$(SCI) -m experiments.reference.height_sweep
	$(PY) -m experiments.reference.pipeline
reuse: .build/probe.so
	$(SCI) -m experiments.incremental.reflector
	$(SCI) -m experiments.incremental.updates
	$(PY) -m experiments.incremental.circuit
sweep: .build/probe.so
	$(SCI) -m experiments.incremental.whole_sweep
performance: .build/fused.so .build/probe.so
	$(PY) -m experiments.linear_algebra.scale
	$(PY) -m experiments.linear_algebra.backends
	$(PY) -m experiments.linear_algebra.native_legacy
	$(SCI) -m experiments.linear_algebra.precision
	$(SCI) -m experiments.linear_algebra.iterative
	$(SCI) -m experiments.linear_algebra.cutoff
	$(PY) -m experiments.tensor.batch
compile:
	$(PY) -m experiments.tensor.compile_fill
report:
	$(PY) -m experiments.report
	$(PY) -m experiments.figures
pack:
	$(PY) -m experiments.decks
all: reference compare study physics text-io formats reuse performance compile sweep torch-study report pack test test-probe test-formats

# The wire and deck paths need only PyTorch and NumPy. Explicit triangle
# solves also need a C++17 compiler on the host.
# Tests also read the checkout's public inputs and historical expectations.
.PHONY: check-compatibility
COMPAT_CACHE ?= $(WORKSPACE)/.build
COMPAT_JOBS ?= 4
check-compatibility:
	$(PY) -m compatibility.acceptance.check --cache "$(COMPAT_CACHE)" --jobs "$(COMPAT_JOBS)"

.PHONY: test-backend test-design test-meshing test-galerkin test-solvers test-solver-coverage measure-backend wheel
BACKEND_STUDY ?= .build/recovered-run
BACKEND_REPORTS ?= .build/backend-reports
BACKEND_VARIANTS ?= .build/variants
BACKEND_NATIVE ?= .build
test-backend:
	$(PY) -m unittest tests.test_backend tests.test_backend_sequences \
		tests.test_backend_gradients tests.test_kernels tests.test_network_adapter \
		tests.test_network_reports tests.test_acceptance tests.test_acceptance_scorecard \
		tests.test_somnec tests.test_ground_kernel tests.test_ground_batches tests.test_ground_lifetime \
		tests.test_surface_adapter tests.test_surface_adapter_reports tests.test_mixed \
		tests.test_mixed_combinations_reference tests.test_qualification tests.test_qualification_evidence \
		tests.test_surface_adapter_symmetry tests.test_incident_kernel tests.test_incident \
		tests.test_incident_reports tests.test_coupling tests.test_manual_surfaces \
		tests.test_ground_wave tests.test_ground_wave_kernel tests.test_ground_wave_reports \
		tests.test_discontinuity_kernel tests.test_asymmetry tests.test_normalized_reports \
		tests.test_impedance_reports tests.test_guide_controls tests.test_listing_controls \
		tests.test_frequency_cards tests.test_observation_order tests.test_wire_shapes_reference \
		tests.test_kernel_control tests.test_load_fields tests.test_coastal_reference \
		tests.test_excitation_fields tests.test_report_options tests.test_signed_power \
		tests.test_process_boundaries tests.test_near_axis tests.test_network_pivots \
		tests.test_compatibility_check tests.test_extension tests.test_ngf_codec tests.test_green_jobs tests.test_green_reports tests.test_file_outputs \
		tests.test_wire_geometry tests.test_wire_geometry_reference tests.test_wire_shapes tests.test_terrain \
		tests.test_architecture tests.test_review_numerics tests.test_plan_domain tests.test_capture tests.test_acceptance_coverage tests.test_card_scope \
		tests.test_reserve tests.test_reserve_cards tests.test_reserve_checks tests.test_catalog tests.test_fresh \
		tests.test_plots tests.test_plot_reports tests.test_plot_reference \
		tests.test_design_api tests.test_design_physical tests.test_design_mesh \
		tests.test_design_solver tests.test_design_diagnostics tests.test_design_transforms \
		tests.test_solver_architecture tests.test_design_selection tests.test_cli_solvers \
		tests.test_readme tests.test_release_examples tests.test_yagi_optimizer tests.test_yagi_rejection \
		tests.test_yagi_tolerances tests.test_yagi_builds
test-design:
	$(PY) -m unittest discover -s tests -t . -p 'test_design*.py'
test-meshing:
	$(PY) -m unittest discover -s tests -t . -p 'test_mesh*.py'
test-solvers:
	$(PY) -m unittest discover -s tests -t . -p 'test_solver_*.py'
	$(PY) -m experiments.solvers.replay --check
test-solver-coverage:
	$(PY) -m experiments.solvers.coverage --check
	$(PY) -m experiments.solvers.coverage --summary
.PHONY: test-measurements
test-measurements:
	$(PY) -m unittest tests.test_nbs_solvers
	$(PY) -m compatibility.validation.nbs --check
.PHONY: test-solver-refinement
test-solver-refinement:
	$(PY) -m experiments.solvers.coverage --refined --check
	$(PY) -m experiments.solvers.coverage --refined --summary
test-galerkin:
	$(SCI) -m tests.check_galerkin_references
	$(PY) -m unittest discover -s tests -t . -p 'test_galerkin*.py'
.PHONY: test-joint check-joint-evidence check-assembly-evidence check-joint-wheel
test-joint:
	$(PY) -m unittest discover -s tests/joint -t . -p 'test_*.py'
check-joint-evidence:
	$(PY) -S -m unittest experiments.joint.test_compare experiments.joint.reference.test_check
	$(PY) -S -m experiments.joint.check
check-assembly-evidence:
	$(PY) -S -m unittest experiments.assembly.test_evidence \
		experiments.assembly.volume.test_check experiments.assembly.wirecheck.test_records \
		experiments.assembly.wirecheck.test_narrow
	$(PY) -S -m experiments.assembly.check
check-joint-wheel:
	$(PY) -I tests/joint/check_installed.py "$(WHEEL)"
.PHONY: test-axial check-field-evidence
test-axial:
	$(PY) -m unittest discover -s tests/axial -t . -p 'test_*.py'
check-field-evidence:
	$(PY) -S -m unittest experiments.field.test_evidence \
		experiments.field.slab.test_check experiments.field.reference.test_check \
		experiments.field.reference.test_records
	$(PY) -S -m experiments.field.check
.PHONY: test-sleeve check-sleeve-evidence
test-sleeve:
	$(PY) -m unittest discover -s experiments/sleeve -t . -p 'test_*.py'
check-sleeve-evidence:
	$(PY) -S -m unittest experiments.sleeve.bench.test_reduce experiments.sleeve.site.test_check \
		experiments.sleeve.feed.test_check experiments.sleeve.volume.test_check \
		experiments.sleeve.coverage.test_check
	$(PY) -S -m experiments.sleeve.axial.compare
	$(PY) -S -m experiments.sleeve.dynamic.check
	$(PY) -S -m experiments.sleeve.reaction.check
	$(PY) -S -m experiments.sleeve.line.check
	$(PY) -S -m experiments.sleeve.feed.check
	$(PY) -S -m experiments.sleeve.born.check
	$(PY) -S -m experiments.sleeve.siteborn.check
	$(PY) -S -m experiments.sleeve.projection.check
	$(PY) -S -m experiments.sleeve.site.check
	$(PY) -S -m experiments.sleeve.volume.check_copper
	$(PY) -S -m experiments.sleeve.periodic.check
	$(PY) -S -m experiments.sleeve.periodic.check_loop
	$(PY) -S -m experiments.sleeve.periodic.check_turn
	$(PY) -S -m experiments.sleeve.coverage.check

# These replay recorded solves. They require no downloads or external NEC executables.
.PHONY: check-reconstruction-evidence
check-reconstruction-evidence:
	$(PY) -S -m unittest research.validation.reconstruction.test_compare \
		research.validation.patterns.test_yagi research.validation.patterns.test_sphere \
		research.validation.patterns.test_phase research.validation.patterns.test_cube \
		research.validation.square.test_check research.validation.square.test_wire \
		research.validation.coaxial.test_height research.validation.coaxial.test_peak \
		research.validation.monopole.test_score \
		research.validation.feedstudy.test_check \
		research.validation.resonance.test_search research.validation.resonance.test_check \
		research.validation.ladder.test_rods research.validation.ladder.test_pickup.RecordedProbe \
		research.validation.ladder.test_site \
		research.validation.split.test_check research.validation.split.test_scatter \
		research.validation.publication.test_layout \
		research.validation.reconstruction.test_feed_bounds
	$(PY) -S -m research.validation.roundloops.report
	$(PY) -S -m research.validation.split.check
	$(PY) -S -m research.validation.split.scatter_check
	$(PY) -S -m research.validation.square.check
	$(PY) -S -m research.validation.square.wire_check
	$(PY) -S -m research.validation.bond.check
	$(PY) -S -m research.validation.coaxial.compare
	$(PY) -S -m research.validation.coaxial.height
	$(PY) -S -m research.validation.coaxial.peak
	$(PY) -S -m research.validation.monopole.score
	$(PY) -S -m research.validation.feedstudy.check
	$(PY) -S -m research.validation.resonance.check
	$(PY) -m unittest research.validation.ladder.test_pickup.ParallelPair
	$(PY) -S -m research.validation.ladder.rod_check
	$(PY) -S -m research.validation.ladder.response
	$(PY) -S -m research.validation.ladder.site_check
	$(PY) -S -m research.validation.ladder.figure
	$(PY) -S -m research.validation.wall.check
	$(PY) -m unittest research.validation.reconstruction.test_launch
	$(PY) -m research.validation.reconstruction.launch
	$(PY) -S -m research.validation.reconstruction.feed_bounds
	$(PY) -m research.validation.transitions.compare
	$(PY) -m research.validation.transitions.board
	$(PY) -S -m research.validation.transitions.image_score
	$(PY) -S -m research.validation.reconstruction.check

.PHONY: test-measurement-models
test-measurement-models:
	$(PY) -m unittest research.validation.ladder.test_edge research.validation.feedstudy.test_launch \
		research.validation.resonance.test_cut
	$(SCI) -m unittest research.validation.ladder.test_line

.PHONY: test-lab check-lab-evidence
test-lab:
	$(PY) -m unittest discover -s tests/coated -t . -p 'test_*.py'
	$(PY) -m unittest tests.test_refinement experiments.lab.bench.test_model
	$(PY) -m experiments.lab.reliability.study
	$(SCI) -m unittest experiments.lab.causality.test_circuit experiments.lab.grid.test_grid \
		experiments.lab.resistance.test_resistance experiments.lab.sheet.test_sheet \
		experiments.lab.transition.test_transition
check-lab-evidence:
	$(PY) -S -m unittest experiments.lab.bench.test_trace experiments.lab.bench.test_records \
		experiments.lab.bench.test_passive experiments.lab.belgrade.test_compare \
		experiments.lab.cut.test_compare \
		experiments.lab.registration.test_study experiments.lab.terminal.test_bounds
	$(PY) -S -m experiments.lab.check
.PHONY: test-bends
test-bends:
	$(PY) -m unittest experiments.bends.test_wire experiments.bends.test_fan_wire
	$(SCI) -m unittest experiments.bends.test_loop experiments.bends.test_surface \
		experiments.bends.test_pairs experiments.bends.test_tem experiments.bends.test_local \
		experiments.bends.test_scan experiments.bends.test_transition experiments.bends.test_boundary \
		experiments.bends.test_facets experiments.bends.test_rwg experiments.bends.test_results
measure-backend:
	ANTSOLVE_STUDY="$(BACKEND_STUDY)" $(PY) -m compatibility.acceptance.mode
	ANTSOLVE_STUDY="$(BACKEND_STUDY)" $(PY) -m unittest \
		tests.test_somnec tests.test_ground_lifetime tests.test_mixed \
		tests.test_surface_adapter_symmetry tests.test_incident_reports tests.test_ground_wave_reports \
		tests.test_asymmetry tests.test_normalized_reports tests.test_impedance_reports tests.test_screen_ground \
		tests.test_green_reports tests.test_wire_geometry tests.test_wire_shapes tests.test_terrain tests.test_plot_reference \
		tests.test_listing_controls
	ANTSOLVE_TRACE_1981="$(BACKEND_STUDY)/trace-1981" $(PY) -m unittest tests.test_kernels_trace
	$(PY) -m compatibility.acceptance --study "$(BACKEND_STUDY)" \
		--suite smoke --require-all --check-baseline --output "$(BACKEND_REPORTS)/smoke"
	$(PY) -m compatibility.acceptance --study "$(BACKEND_STUDY)" \
		--suite inventory --check-baseline --output "$(BACKEND_REPORTS)/inventory"
.PHONY: measure-variants
measure-variants:
	$(PY) -m compatibility.acceptance --study "$(BACKEND_VARIANTS)" \
		--suite variants --require-all --check-baseline --output "$(BACKEND_REPORTS)/variants"
VERSION := $(shell sed -n 's/^__version__ = "\([^"]*\)"/\1/p' antsolve/_version.py)
WHEEL := dist/antsolve-$(VERSION)-py3-none-any.whl
wheel check-release: export SOURCE_DATE_EPOCH ?= 1797500769
wheel:
	$(PY) -m tests.build_wheel dist
	$(PY) -m tests.check_wheel "$(WHEEL)"

.PHONY: check-release test-release-packaging
test-release-packaging:
	$(PY) -S -m unittest tests.test_release_packaging

check-release: test-release-packaging wheel
	uv --cache-dir "$(CURDIR)/.build/uv-cache" build -p "$(PY)" --offline --no-build-isolation --sdist
	$(PY) -m tests.check_release "$(WHEEL)"


# Optional diagnostics use locally verified Fortran builds and trusted controls.
.PHONY: measure-native
measure-native:
	mkdir -p "$(BACKEND_REPORTS)/native"
	ANTSOLVE_NATIVE="$(BACKEND_NATIVE)" $(PY) -m unittest tests.test_frequency_cards \
		tests.test_near_axis tests.test_network_pivots tests.test_observation_order \
		tests.test_kernel_control tests.test_load_fields tests.test_impedance_reports \
		tests.test_excitation_fields tests.test_report_options tests.test_signed_power
	ANTSOLVE_NATIVE="$(BACKEND_NATIVE)" $(PY) -m unittest tests.test_mixed_trace tests.test_incident_kernel_trace \
		tests.test_ground_wave_kernel_trace tests.test_discontinuity_kernel_trace
	$(PY) -m tests.test_discontinuity_kernel_trace "$(BACKEND_NATIVE)" > "$(BACKEND_REPORTS)/native/discontinuity.tsv"
	$(PY) -m tests.test_ground_wave_kernel_trace "$(BACKEND_NATIVE)" > "$(BACKEND_REPORTS)/native/ground-wave.tsv"
	$(PY) -m tests.test_mixed_trace "$(BACKEND_NATIVE)" > "$(BACKEND_REPORTS)/native/mixed.tsv"
	$(PY) -m tests.test_incident_kernel_trace "$(BACKEND_NATIVE)" > "$(BACKEND_REPORTS)/native/incident.tsv"
	$(PY) -m tests.test_coupling_reference --build "$(BACKEND_NATIVE)" --runs "$(BACKEND_STUDY)" \
		> "$(BACKEND_REPORTS)/native/coupling.tsv"
	$(PY) -m tests.test_mixed_combinations_reference --candidate \
		--printed "$(BACKEND_NATIVE)/printed" --build "$(BACKEND_NATIVE)/reference"
	$(PY) -m tests.test_ground_lifetime_reference --build "$(BACKEND_NATIVE)" \
		> "$(BACKEND_REPORTS)/native/lifetime.tsv"
	$(PY) -m tests.test_somnec_reference --build "$(BACKEND_NATIVE)" --extra 36 \
		> "$(BACKEND_REPORTS)/native/grid-proof.tsv"
	$(PY) -m tests.test_ground_kernel_trace --build "$(BACKEND_NATIVE)" --runs "$(BACKEND_STUDY)" \
		> "$(BACKEND_REPORTS)/native/ground-kernel.tsv"
	$(PY) -m tests.test_plot_reference --build "$(BACKEND_NATIVE)/reference" --study "$(BACKEND_STUDY)" \
		> "$(BACKEND_REPORTS)/native/plots.tsv"
	ANTSOLVE_PLOT_BUILD="$(BACKEND_NATIVE)/reference" $(PY) -m unittest \
		tests.test_listing_controls.ListingControls.test_native_plot_controls
	$(PY) -m tests.test_wire_shapes_reference --printed "$(BACKEND_NATIVE)/printed" --build "$(BACKEND_NATIVE)/reference" \
		> "$(BACKEND_REPORTS)/native/wire-shapes.tsv"
	$(PY) -m tests.test_wire_geometry_reference --candidate --printed "$(BACKEND_NATIVE)/printed" --build "$(BACKEND_NATIVE)/reference" \
		> "$(BACKEND_REPORTS)/native/wire-controls.txt"
	@set -e; work=$$(mktemp -d "$(BACKEND_REPORTS)/interop-XXXXXXXX"); \
		$(PY) -m tests.test_ngf_interop --build "$(BACKEND_NATIVE)" --runs "$(BACKEND_STUDY)" --output "$$work/captures" \
		> "$(BACKEND_REPORTS)/native/interop.tsv"; \
		$(PY) -m tests.test_green_reference --study "$(BACKEND_STUDY)" --interop "$$work/captures" \
		> "$(BACKEND_REPORTS)/native/green.tsv"
	$(PY) -m tests.test_green_restart_reference --build "$(BACKEND_NATIVE)" --runs "$(BACKEND_STUDY)" \
		> "$(BACKEND_REPORTS)/native/green-restart.tsv"
