#!/usr/bin/env bash
# Run from the checkout root. All generated files stay in the output directory.
set -euo pipefail
out=${1:?Supply an output directory}
group=${2:-all}
py=${PY:-.venv/bin/python}
sci=${SCI:-.venv-scipy/bin/python}
threads=${THREADS:-2}
jobs=${JOBS:-2}
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export OMP_THREAD_LIMIT="$threads"
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
mkdir -p "$out"

run_bend_group() {
    echo "Running bend study $1" >&2
    case "$1" in
        wires)
            "$py" -m experiments.bends.wire "$out"
            "$py" -m experiments.bends.fan_wire > "$out/fan_wire.csv"
            "$py" -m experiments.bends.compare_wire "$out" --only boxes --jobs "$jobs"
            ;;
        sheets)
            for task in primary reserved slopes
            do
                "$sci" -m experiments.bends.run "$task" "$out" --jobs "$jobs" --threads "$threads"
            done
            "$py" -m experiments.bends.compare_wire "$out" --only patterns
            ;;
        reference)
            "$sci" -m experiments.bends.loop > "$out/loop.csv"
            "$sci" -m experiments.bends.controls "$out" --threads "$threads"
            "$sci" -m experiments.bends.tem > "$out/tem.csv"
            "$sci" -m experiments.bends.common "$out" --threads "$threads"
            for task in regions derivatives
            do
                "$sci" -m experiments.bends.reaction "$task" "$out" --threads "$threads"
            done
            ;;
        power)
            "$sci" -m experiments.bends.scan > "$out/scan.csv"
            "$sci" -m experiments.bends.transition "$out"
            ;;
        boundary)
            "$sci" -m experiments.bends.boundary > "$out/boundary.csv"
            "$sci" -m experiments.bends.boundary --jumps > "$out/boundary_jumps.csv"
            ;;
        triangles)
            for shape in straight bend fan
            do
                "$sci" -m experiments.bends.triangles "$shape" --threads "$threads" > "$out/rwg_$shape.csv"
            done
            "$sci" -m experiments.bends.sectors "$out" --threads "$threads"
            ;;
        ladder)
            "$sci" -m experiments.bends.faceted_line "$out" --threads "$threads"
            ;;
        radius)
            "$sci" -m experiments.bends.radius "$out" --threads "$threads"
            ;;
        strips)
            "$sci" -m experiments.bends.strips "$out" --threads "$threads"
            "$sci" -m experiments.bends.strips "$out" --threads "$threads" --integration
            ;;
        *)
            echo "Unknown study $1" >&2
            return 2
            ;;
    esac
}

if [[ "$group" == all ]]
then
    for name in wires sheets reference power boundary triangles ladder radius strips
    do
        run_bend_group "$name"
    done
else
    run_bend_group "$group"
fi
