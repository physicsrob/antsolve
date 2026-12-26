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

# The default is a quick check of the two public interfaces. "make test"
# discovers the entire suite, including surface and scientific references.
.PHONY: test test-backend test-compat test-design test-meshing test-solvers
.PHONY: test-galerkin test-joint test-axial test-coated test-measurements
test-backend:
	$(PY) -m unittest tests.test_backend tests.test_backend_sequences tests.test_cli_solvers \
		tests.test_design_api tests.test_backend_gradients tests.test_architecture

test:
	$(PY) -m unittest discover -s tests -t .

test-compat:
	$(PY) -m unittest tests.test_backend tests.test_backend_sequences tests.test_card_scope \
		tests.test_listing_controls tests.test_guide_controls tests.test_frequency_cards \
		tests.test_network_reports tests.test_green_jobs tests.test_surface_adapter_symmetry

test-design:
	$(PY) -m unittest discover -s tests -t . -p 'test_design*.py'

test-meshing:
	$(PY) -m unittest discover -s tests -t . -p 'test_mesh*.py'

test-solvers:
	$(PY) -m unittest discover -s tests -t . -p 'test_solver_*.py'

test-galerkin:
	$(SCI) -m tests.check_galerkin_references
	$(PY) -m unittest $(filter-out %reference.py,$(wildcard tests/test_galerkin*.py))

test-joint test-axial test-coated:
	$(PY) -m unittest discover -s tests/$(patsubst test-%,%,$@) -t .

test-measurements:
	$(PY) -m unittest tests.test_nbs_solvers tests.test_solver_default

# Only this optional release check requires Git history and the Fortran cache.
.PHONY: check-compatibility
COMPAT_CACHE ?= $(WORKSPACE)/.build
COMPAT_JOBS ?= 4
check-compatibility:
	$(PY) -m tests.check_compatibility --cache "$(abspath $(COMPAT_CACHE))" --jobs "$(COMPAT_JOBS)"

.PHONY: wheel check-joint-wheel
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

check-joint-wheel:
	$(PY) -I tests/joint/check_installed.py "$(WHEEL)" $(JOINT_FLAGS)
