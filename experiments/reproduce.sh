#!/usr/bin/env bash
# Run from the workspace root. This cannot overwrite the archived results.
set -euo pipefail
mkdir -p .build
out=$(mktemp -d "$PWD/.build/reproduction-XXXXXX")
printf 'Using %s\n' "$out"
printf '%s\n' "$out" >.build/reprodir
mkdir -p "$out/benchmarks/"{results,models,nbs} "$out/research"
cp Makefile requirements.txt "$out/"
cp benchmarks/README.md "$out/benchmarks/"
cp benchmarks/nbs/README.md "$out/benchmarks/nbs/"
find experiments tests -type f \( -name '*.cpp' -o -name '*.py' \) -exec cp --parents {} "$out/" \;
py=${PY:-.venv/bin/python}
if ! command -v "$py" >/dev/null; then py=python3; fi
sci=${SCI:-.venv-scipy/bin/python}
if ! command -v "$sci" >/dev/null; then sci=$py; fi
# Preserve the venv's interpreter path, including its symlink.
py=$(realpath --no-symlinks "$(command -v "$py")")
sci=$(realpath --no-symlinks "$(command -v "$sci")")
if ! make -C "$out" PY="$py" SCI="$sci" all >"$out/run.log" 2>&1; then
    tail -n 60 "$out/run.log"
    exit 1
fi
tail -n 25 "$out/run.log"
"$py" -m experiments.replay "$out" "$@"
