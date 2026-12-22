"""Build tagged PDFs with the browser's print engine, then audit the files."""

import argparse
import csv
from pathlib import Path
from shutil import copyfile
import subprocess

from .version import ROOT
from .bundle import package, write_overview


def generate(folder, names):
    from ..monopole.score import write_csv
    from ..reconstruction.check import audit
    from . import catalog as full
    from . import coupled, disks, feeds, tuning
    from .compact import brief
    from .data import allrows, cylinder_controls, disk_trials, metrics, screen_trials
    from .layout import export

    audit(allrows)
    write_overview(folder, metrics())
    expanded = Path(__file__).parents[1] / "expanded"
    copyfile(expanded / "sphere-map.csv", folder / "sphere-patterns.csv")
    copyfile(expanded / "cube.csv", folder / "cube-scattering.csv")
    ladder = Path(__file__).parents[1] / "ladder"
    copyfile(ladder / "comparison.csv", folder / "parallel-rods.csv")
    copyfile(ladder / "rods.csv", folder / "rod-phasors.csv")
    copyfile(ladder / "pickup.csv", folder / "pickup-signals.csv")
    resonance = Path(__file__).parents[1] / "resonance"
    copyfile(resonance / "comparison.csv", folder / "rod-resonances.csv")
    copyfile(resonance / "frequency.csv", folder / "frequency-search.csv")
    copyfile(resonance / "cuts.csv", folder / "rod-cuts.csv")
    copyfile(resonance / "length.csv", folder / "length-search.csv")
    with (folder / "rod-feeds.csv").open("w", newline="") as stream:
        fields = list(dict.fromkeys(k for r in tuning.feed_variants for k in r))
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(tuning.feed_variants)
    with (folder / "box-comparisons.csv").open("w", newline="") as stream:
        comparisons = list(feeds.comparison())
        writer = csv.DictWriter(stream, list(comparisons[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(comparisons)
    with (folder / "reconstructed.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(allrows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(allrows)
    with (folder / "cylinder-controls.csv").open("w", newline="") as stream:
        csv.writer(stream, lineterminator="\n").writerows(cylinder_controls())
    with (folder / "disk-comparisons.csv").open("w", newline="") as stream:
        write_csv(stream, disk_trials)
    with (folder / "square-comparisons.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(screen_trials[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(screen_trials)
    if "catalog" in names:
        pages = (
            full.overview,
            full.yagi,
            full.broadband,
            full.jacketed,
            full.sleeve,
            full.insulated_loop,
            full.diameter,
            full.wide,
            full.monopole,
            full.line,
            full.height,
            full.radials,
            full.screen,
            full.tank,
            full.sphere,
            full.loaded_loop,
            full.scattering,
            disks.impedance,
            disks.reflection,
            coupled.common,
            coupled.differential,
            full.range_data,
            full.metal_data,
            feeds.box_feed,
            tuning.frequencies,
            tuning.lengths,
            full.methods,
        )
        export(
            folder,
            [page() for page in pages],
            "Antenna validation against published measurements",
            "catalog",
        )
    if "brief" in names:
        export(folder, brief(), "Antenna validation summary", "brief")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / ".build" / "accuracy-report")
    parser.add_argument("--edition", choices=("catalog", "brief"), help="default is both")
    parser.add_argument("--html-only", action="store_true", help="omit Chromium and PDF checks")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run without -O to keep the checks active")
    folder = args.output.resolve()
    folder.mkdir(exist_ok=True, parents=True)
    names = [args.edition] if args.edition else ["catalog", "brief"]
    generate(folder, names)
    if args.html_only:
        return
    from .audit import verify
    from .finish import finish

    script = Path(__file__).with_name("render.js")
    for name in names:
        subprocess.run(["node", script, folder, name], cwd=ROOT, check=True)
        finish(folder, name)
        verify(folder, name)
    if args.edition is None:
        target = package(folder)
        print(target.name, target.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
