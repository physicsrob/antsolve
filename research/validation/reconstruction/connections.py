"""Check whether repeated reflections agree as the other analyzer cable moves."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np

from ..modes.replay import load, originals
from ..transitions.compare import GRID


def reflections(folder, n, expected):
    """Return Γ[frequency, other cable, fixed port] for inputs then outputs."""
    prefix = {2: "Two", 3: "Three"}[n] + "_Wire_"
    g = np.empty((len(expected), n, 2 * n), dtype=complex)
    for output, source in product(range(n), repeat=2):
        path = folder / f"{prefix}S{n + 1 + output}{source + 1}.S2P"
        raw = np.loadtxt(path, skiprows=5)
        np.testing.assert_array_equal(raw[:, 0], expected)
        # HP 8722D export. Port 1 on the input end, port 2 on the output end.
        a, b = (10 ** (raw[:, (1, 7)] / 20) * np.exp(1j * np.deg2rad(raw[:, (2, 8)]))).T
        g[:, output, source] = a
        g[:, source, n + output] = b
    return g


def changes(g):
    """Largest separation of complex reflections at each fixed port."""
    return abs(g[:, :, None, :] - g[:, None, :, :]).max(axis=(1, 2))


def load_bound(g, t):
    """Minimum required reflection magnitude if only the swapped loads differ.

    Use one unit incident wave and the actually transmitted amplitude in each
    two-port connection. Allow arbitrary loss and leakage. See launch.md.
    """
    if g.shape != t.shape or g.ndim != 3:
        raise ValueError("expected matching (frequency, opposite port, fixed port) arrays")
    remaining = 1 - abs(g) ** 2 - abs(t) ** 2
    if not np.all(remaining >= 0):
        raise ValueError("one two-port record already exceeds unit power")
    energy = np.sqrt(remaining)
    delta = abs(g[:, :, None, :] - g[:, None, :, :])
    cross = abs(t[:, :, None, :]) * energy[:, None, :, :]
    denominator = np.hypot(delta, cross + cross.swapaxes(1, 2))
    # Identical readings do not impose a positive lower bound.
    bound = np.divide(delta, denominator, out=np.zeros_like(delta), where=delta > 0)
    return bound.max(axis=(1, 2))


def report(folder):
    originals(folder, False)
    for n in (2, 3):
        f, _, forward, reverse = load(folder, n)
        g = reflections(folder, n, f)
        delta = changes(g)
        transfer = np.concatenate([forward, reverse.transpose(0, 2, 1)], axis=2)
        bound = load_bound(g, transfer)
        print(n, "wires. Reflections at input 1, 50 MHz", g[0, :, 0], abs(g[0, :, 0]))
        for indices in (GRID, np.flatnonzero(f <= 1e9)):
            v = delta[indices]
            worst = v.max(axis=1)
            by_frequency = bound[indices].max(axis=1)
            print(
                len(indices),
                "frequencies, median, max at fixed port,",
                "mean per-frequency maximum excluding 50 MHz, counts above 0.05 and 0.1",
                f"{np.median(v):.6f} {v.max():.6f} {worst[1:].mean():.6f}",
                *(sum(worst > limit) for limit in (0.05, 0.1)),
            )
            print(
                "required load magnitude at input 1 (50 MHz), median and maximum across frequencies",
                f"{bound[0, 0]:.6f} {np.median(by_frequency):.6f} {by_frequency.max():.6f}",
                "count over 0.1",
                sum(by_frequency > 0.1),
            )
            singular = np.linalg.svd(forward[indices], compute_uv=False)
            print(
                "mean abs forward minus reverse, max transmission singular value",
                f"{abs((forward - reverse)[indices]).mean():.6f} {singular.max():.6f}",
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="CAM.65674 directory used by modes.replay")
    report(parser.parse_args().folder)
