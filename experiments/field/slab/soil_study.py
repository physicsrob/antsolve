"""Add spatially interpolated ground reactions to the fixed free-space controls."""

import argparse
import csv
from dataclasses import dataclass, replace
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from time import process_time

from ..reference import dyad, projection, radiation
from . import study
from .grid import CENTER, EPS, SIZE
from .soil import GroundWire, ReflectedWall, Reflections, SoilSystem
from .soil_check import validate


@dataclass(frozen=True)
class GroundSettings:
    wall: tuple = (6, 3, 9)
    wire: projection.Rule = projection.Rule()
    medium: dyad.Rule = dyad.Rule()

    def row(self):
        x, y, z = self.wall
        return dict(
            wall_rx=x,
            wall_ry=y,
            wall_rz=z,
            wire_rx=self.wire.order,
            wire_around=self.wire.around,
            radial=self.medium.radial,
            tail=self.medium.tail,
            table_height=self.medium.height,
            table_ratio=self.medium.ratio,
        )


def variants():
    full = GroundSettings()
    return {
        "reflected_wall": replace(full, wall=(4, 2, 6)),
        "reflected_wire": replace(full, wire=projection.Rule(8, 6)),
        "reflected_table": replace(full, medium=dyad.Rule(12, 30, 64, 26)),
    }


def variant_system(config, base, rule, cache, ground, feed):
    if rule.wire != projection.Rule() or rule.medium != dyad.Rule():
        ground = GroundWire.assemble(config.wire, rule=rule.wire, medium=rule.medium)
        feed = ground.feed(config.wire, config.angular, cache)
    reflection = Reflections(ground, ReflectedWall(rule.wall))
    return SoilSystem(feed, base.coupling, base.grid, reflection)


def systems(settings, cache):
    key = feed_key = None
    ground = reflection = feed = None
    for tag, config, base in study.systems(settings, cache):
        geometry = (config.wire.level, config.wire.angular)
        if geometry != key:
            del ground, reflection
            ground = GroundWire.assemble(config.wire)
            reflection = Reflections(ground)
            key = geometry
        if feed_key != (config.wire, config.angular):
            del feed
            feed = ground.feed(config.wire, config.angular, cache)
            feed_key = (config.wire, config.angular)
        yield tag, config, GroundSettings(), SoilSystem(feed, base.coupling, base.grid, reflection)
        if tag == "fine":
            for extra, rule in variants().items():
                yield extra, config, rule, variant_system(config, base, rule, cache, ground, feed)
        del base


def write_controls(folder, system, state):
    def save(path, rows):
        records = list(rows)
        with path.open("x", newline="") as stream:
            writer = csv.DictWriter(stream, list(records[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)

    save(folder / "soil-controls.csv", study.controls(system, state, centered=False))
    rule = radiation.Rule(radial=10, around=24, tail=30)
    save(
        folder / "soil-power.csv",
        [dict(radial=10, around=24, tail=30, **system.powers(state, rule))],
    )


def run(folder, settings, cache):
    folder.mkdir(parents=True, exist_ok=True)
    begin = process_time()
    with (folder / "soil.csv").open("x", newline="") as stream:
        writer = None
        for tag, config, rule, system in systems(settings, cache):
            print(tag, "ready after", round(process_time() - begin, 2), "CPU seconds", flush=True)
            state = system.solve()
            row = dict(
                refinement=tag,
                **config.row(),
                **rule.row(),
                x_m=CENTER[0],
                y_m=CENTER[1],
                z_m=CENTER[2],
                width_m=SIZE[0],
                thickness_m=SIZE[1],
                height_m=SIZE[2],
                **study.columns(epsilon=EPS, soil=dyad.EPS),
                **study.evaluate(system, state),
            )
            if writer is None:
                writer = csv.DictWriter(stream, list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            validate(row)
            if tag == "fine":
                write_controls(folder, system, state)
            print(
                tag,
                "finished after",
                round(process_time() - begin, 2),
                "CPU seconds",
                "peak RSS",
                getrusage(RUSAGE_SELF).ru_maxrss,
                flush=True,
            )
            del system, state


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--cache", type=Path)
    cli.add_argument("--n", type=int, default=8)
    cli.add_argument("--coarse", type=int, default=6)
    cli.add_argument("--level", type=int, default=2)
    args = cli.parse_args()
    run(args.out, study.full(args.n, args.coarse, args.level), args.cache)
