"""Observe solved wires on complete physical spans with the public API."""

from argparse import ArgumentParser
from dataclasses import asdict
from pathlib import Path

import numpy as np

from experiments.assembly.records import save
from experiments.assembly.route.local.rule import SIDES, SPAN
from experiments.field.local.study import CASES, solve


def panels(tube, side, start):
    """Recover the same 1.26 m of straight wire in the path's own order."""
    mid = tube.origin + tube.tangent * (tube.length / 2)[:, None]
    ids = np.flatnonzero(
        np.isclose(mid[:, 1], SIDES[side], atol=1e-12, rtol=0)
        & (mid[:, 2] > start)
        & (mid[:, 2] < start + SPAN)
    )
    z = mid[ids, 2]
    half = tube.length[ids] / 2
    ends = (min(z - half), max(z + half))
    np.testing.assert_allclose(ends, (start, start + SPAN), atol=1e-12, rtol=0)
    return ids


def observe(state, label, side, start, *, rings=2):
    ids = panels(state.currents[0].surface, side, start)
    result = state.pec_residual(ids, rings=rings)
    return dict(
        case=label,
        leg=side,
        start_m=start,
        first=int(ids[0]),
        last=int(ids[-1]),
        rings=rings,
        Z_re=state.impedance.item().real,
        Z_im=state.impedance.item().imag,
        **asdict(result),
    )


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("case", choices=CASES)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    state = solve(args.case)
    save(args.output, list(measure(state, args.case)))


def measure(state, label):
    if label in ("mean", "wire_angular"):
        yield observe(state, label, "plus", 8.0)
    else:
        yield observe(state, label, "plus", 13.04)
        yield observe(state, label, "plus", 1.70)
        if label == "wire_finer":
            yield observe(state, label, "minus", 8.0)
        else:
            yield observe(state, label, "plus", 8.0)
        if label == "wire_axial":
            yield observe(state, label, "plus", 1.70, rings=4)


if __name__ == "__main__":
    main()
