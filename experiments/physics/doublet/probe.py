"""Passive ring tests for the doublet. See protocol.md for the fixed scoring rule."""

import argparse
from pathlib import Path

import numpy as np

from ...bends import fields, geometry, tables
from . import reduced, solve, study


def panel_mass(tube, order):
    """Test Gram matrix in metres on one side of a nodal current hat."""
    phi = np.arange(64) * (2 * np.pi / 64)
    f = fields.modes(phi, order)[:, 1:]
    g = f.reshape(len(phi), order, 2)[..., ::-1] * [-1, 1]
    g = (g / np.arange(1, order + 1)[None, :, None]).reshape(f.shape)
    h = 1 - tube.a * tube.curvature @ f[:, :2].T
    axial = f.T @ (f * h[..., None])
    hoop = g.T @ (g / h[..., None])
    length = tube.length[:, None, None]
    return (length * axial / 3 + (tube.a**2 / length) * hoop) / len(phi)


def rotation(tube, panel, side, order):
    """Map facing +z test coefficients into the oriented solver coordinates."""
    c, s = reduced.facing(tube, panel, side, order).T
    result = np.zeros((2 * order, 2 * order))
    result[0::2, 0::2] = np.diag(side * c)
    result[1::2, 0::2] = np.diag(side * s)
    # The sense of increasing angle also reverses on the descending side.
    result[0::2, 1::2] = np.diag(-s)
    result[1::2, 1::2] = np.diag(c)
    return result


class Probe:
    """All passive straight-line cuts, independent of any restriction mask."""

    def __init__(self, tube, order):
        up, down, self.z = reduced.line(tube)
        self.order = order
        self.nodes = (np.r_[up[0] - 1, up], np.r_[down[0], down - 1])
        self.frames = (rotation(tube, up[0], 1, order), rotation(tube, down[0], -1, order))
        mass = panel_mass(tube, order)
        self.gram, self.span = 0, 0
        for i, t in zip(self.nodes, self.frames, strict=True):
            if np.any(tube.drive[i]) or np.any(tube.drive[i + 1]):
                raise ValueError("source intersects the test support")
            self.gram += t.T @ (mass[i] + mass[i + 1]) @ t / 2
            self.span += (tube.length[i] + tube.length[i + 1]) / 2

    def scores(self, residual):
        """Return raw voltage norm (V) and field projection (V/m), C then D."""
        width = 2 * self.order + 1
        plus, minus = (
            residual[width * i[:, None] + np.arange(1, width)] @ frame
            for i, frame in zip(self.nodes, self.frames, strict=True)
        )
        r = np.stack((plus + minus, plus - minus), axis=-1) / 2
        dual = np.linalg.solve(self.gram, r)
        norm2 = np.sum((r.conj() * dual).real, axis=1)
        return np.linalg.norm(r, axis=1), np.sqrt(norm2 / self.span[:, None])


def restrictions():
    for bands in range(6):
        yield "CD", bands
    for bands in (0, 2, 3, 5):
        yield "local", bands


def evaluate(equation, solutions):
    """Cache all score arrays before looking at any current error."""
    test = Probe(equation.tube, equation.order)
    if equation.order == 4:
        embed = reduced.projection(equation.tube, "F3", order=4)
    scores = {}
    for key, sol in solutions.items():
        x = embed @ sol.coeff if equation.order == 4 else sol.coeff
        scores[key] = test.scores(equation.b - equation.a @ x)
    return test.z, scores


def reference(equation, solutions, z):
    """Peak current errors on a new case. Called only after ranking the rings."""

    def samples(sol):
        return np.array([solve.modes(sol, h) for h in z])

    full = samples(equation.solve("F3"))
    targets = {}
    for key, sol in solutions.items():
        errors = solve.rms(samples(sol) - full)
        for j, label in enumerate(("cm", "dm")):
            i = np.argmax(errors[:, j])
            targets[key, label] = errors[i, j], z[i]
    return targets


def archived(level):
    targets = {}
    for row in tables.read(study.EVIDENCE, f"solutions{level}"):
        key = row["space"], int(row["bands"])
        for label in ("cm", "dm"):
            targets[key, label] = (float(row[label + "_peak_a"]), float(row[label + "_peak_z_m"]))
    return targets


def rank(z, scores):
    records = []
    for (space, bands), (volts, field) in scores.items():
        for j, name in enumerate(("cm", "dm")):
            out = dict(space=space, bands=bands, mode=name)
            for prefix, values in (("voltage", volts[:, j]), ("field", field[:, j])):
                runner, winner = np.argsort(values)[-2:]
                out[prefix + "_max"] = values[winner]
                out[prefix + "_z_m"] = z[winner]
                out[prefix + "_second_rel"] = values[runner] / values[winner]
            records.append(out)
    return records


def cases(level, exchange):
    tube = geometry.doublet(level, exchange=exchange)
    equation = reduced.Equation(tube)
    solutions = {key: equation.solve(*key) for key in restrictions()}
    z, scores = evaluate(equation, solutions)
    predictions = {3: rank(z, scores)}
    if level == 1:
        # Same reduced current, higher angular test order only.
        finer = reduced.Equation(tube, order=4)
        predictions[4] = rank(*evaluate(finer, solutions))

    targets = archived(level) if exchange == 1 else reference(equation, solutions, z)
    for order, rows in predictions.items():
        for row in rows:
            key = row["space"], row["bands"]
            current, height = targets[key, row["mode"]]
            yield dict(
                level=level,
                exchange_m=exchange,
                test_order=order,
                **row,
                peak_a=current,
                peak_z_m=height,
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    if args.reserved:
        tables.save(args.output, "reserved_probe", list(cases(2, -2)))
    else:
        for level in (1, 2):
            tables.save(args.output, f"probe{level}", list(cases(level, 1)))


if __name__ == "__main__":
    main()
