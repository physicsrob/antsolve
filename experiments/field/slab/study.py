"""Generate the independent finite wall records, preserving each completed control."""

import argparse
import csv
from dataclasses import dataclass, replace
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from time import process_time


from ...assembly.wirecheck.system import Doublet, Feed
from .check import validate
from .coupling import Coupling, Rule, Sampler
from .grid import CENTER, EPS, SIZE, Grid
from .system import System


@dataclass(frozen=True)
class Setting:
    n: int
    wire: Doublet = Doublet()
    angular: int = 2
    sampler: Sampler = Sampler((12, 6, 10))
    rule: Rule = Rule()
    order: int = 8

    def row(self):
        a, b, c = self.sampler.orders
        return dict(
            n=self.n,
            wire_level=self.wire.level,
            wire_angular=self.angular,
            wire_order=self.wire.order,
            px=a,
            py=b,
            pz=c,
            mutual_axial=self.rule.axial,
            mutual_angular=self.rule.angular,
            mutual_ratio=self.rule.ratio,
            self_order=self.order,
        )


def pilot():
    base = Setting(4, Doublet(level=1, angular=1, order=8), 1, Sampler((7, 4, 5)))
    return {"fine": base, "voxel": replace(base, n=3), "coarse": replace(base, n=2)}


def full(n, coarse, level):
    if not 1 <= coarse < n <= 16 or level < 2:
        raise ValueError("check the wall counts and wire resolution")
    wire = Doublet(level=level)
    base = Setting(n, wire)
    # Reuse the same conductor matrix, sample operator or volume kernel when possible.
    return {
        "fine": base,
        "voxel": replace(base, n=coarse),
        "cell_quadrature": replace(base, order=7),
        "wire_angular": replace(base, angular=1),
        "wire_quadrature": replace(base, wire=replace(wire, order=8)),
        "sampling": replace(base, sampler=Sampler((10, 5, 8))),
        "mutual": replace(base, rule=Rule(7, 7, 1.8)),
        "wire_axial": replace(base, wire=replace(wire, level=level - 1)),
    }


def columns(**values):
    return {
        key + suffix: x
        for key, z in values.items()
        for suffix, x in (("_re", z.real), ("_im", z.imag))
    }


def evaluate(system, state):
    bare, delta = system.transmit(state)
    dz = system.impedance(state) - system.feed.z0
    born, cell = system.born()
    return dict(
        **columns(
            air_Z=system.feed.z0,
            air_P=bare[0],
            air_Q=bare[1],
            dZ=dz,
            dy_Z=system.slope(state),
            dP=delta[0],
            dQ=delta[1],
            born_Z=born,
            born_cell_Z=cell,
        ),
        **system.powers(state),
        iterations=state.iterations,
        residual=state.residual,
        reaction_error_ohm=abs(dz - system.reaction(state)),
    )


def controls(system, state, *, centered):
    bare, delta = system.transmit(state)
    for label, tx, (rx, residual) in zip(("P", "Q"), bare + delta, system.receive(), strict=True):
        yield dict(
            test="receive_" + label, step=0.0, residual=residual, **columns(value=rx, target=tx)
        )
    if centered:
        for key, step, target in (
            ("shift", 0.0001, system.slope(state)),
            ("epsilon", 0.001, system.born()[1]),
        ):
            for h in (step, step / 2):
                values = []
                residual = 0
                for d in (h, -h):
                    options = {"shift": d} if key == "shift" else {"epsilon": 1 + d}
                    test = System(system.feed, system.coupling, system.grid, **options)
                    solution = test.solve()
                    values.append(test.impedance(solution))
                    residual = max(residual, solution.residual)
                slope = (values[0] - values[1]) / (2 * h)
                yield dict(
                    test=key, step=h, residual=residual, **columns(value=slope, target=target)
                )


def systems(settings, cache):
    """Keep one expensive sample matrix and metal factorization active at a time."""
    feed_key = sample_key = None
    fine = settings["fine"]
    grid = Grid(fine.n, fine.order)
    feed = coupling = None
    for tag, config in settings.items():
        selection = (config.wire, config.angular)
        if selection != feed_key:
            del feed
            feed = Feed(config.wire, config.wire.matrix(cache), config.angular)
            feed_key = selection
        sampling = (config.wire.level, config.wire.angular, config.sampler, config.rule)
        if sampling != sample_key:
            del coupling
            coupling = Coupling.compute(config.wire, config.sampler, config.rule)
            sample_key = sampling
        volume = (
            grid
            if (config.n, config.order) == (fine.n, fine.order)
            else Grid(config.n, config.order)
        )
        cols = feed.cols if config.angular != config.wire.angular else None
        yield tag, config, System(feed, replace(coupling, cols=cols), volume)
        del volume


def run(folder, settings, *, small, cache):
    folder.mkdir(exist_ok=True, parents=True)
    stem = "pilot" if small else "wall"
    begin = process_time()
    with (folder / f"{stem}.csv").open("x", newline="") as stream:
        writer = None
        for tag, config, system in systems(settings, cache):
            start = process_time()
            print(tag, "ready after", round(start - begin, 2), "CPU seconds", flush=True)
            state = system.solve()
            row = dict(
                refinement=tag,
                **config.row(),
                x_m=CENTER[0],
                y_m=CENTER[1],
                z_m=CENTER[2],
                width_m=SIZE[0],
                thickness_m=SIZE[1],
                height_m=SIZE[2],
                **columns(epsilon=EPS),
                **evaluate(system, state),
            )
            if writer is None:
                writer = csv.DictWriter(stream, list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            validate(row)
            if tag == "fine":
                with (folder / f"{stem}-controls.csv").open("x", newline="") as extra:
                    checks = None
                    for record in controls(system, state, centered=small):
                        if checks is None:
                            checks = csv.DictWriter(extra, list(record), lineterminator="\n")
                            checks.writeheader()
                        checks.writerow(record)
                        extra.flush()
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
    cli.add_argument("--pilot", action="store_true")
    cli.add_argument(
        "--cache", type=Path, help="directory for wire matrices keyed by source and geometry"
    )
    cli.add_argument("--n", type=int, default=8)
    cli.add_argument("--coarse", type=int, default=6)
    cli.add_argument("--level", type=int, default=2)
    args = cli.parse_args()
    settings = pilot() if args.pilot else full(args.n, args.coarse, args.level)
    run(args.out, settings, small=args.pilot, cache=args.cache)
