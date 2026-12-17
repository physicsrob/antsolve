"""Map both traces onto the same segment, function, coordinate and unit conventions."""

from dataclasses import dataclass

import numpy as np

from compatibility.backend import execute
from experiments.tensor.wire import ETA, K, Geometry, Plan


def relative(delta, reference):
    """Relative 2-norm for vectors, Frobenius norm for stacked fields and matrices."""
    denom = np.linalg.norm(reference)
    result = np.linalg.norm(delta) / denom if denom else np.nan
    if not np.isfinite(result):
        raise ValueError("undefined reference norm or nonfinite error")
    return float(result)


def residual(matrix, rhs, x):
    """Normwise backward error with matrix spectral norm."""
    scale = np.linalg.norm(matrix, 2) * np.linalg.norm(x) + np.linalg.norm(rhs)
    return float(np.linalg.norm(matrix @ x - rhs) / scale)


def dense(n, rows):
    """Coefficients [function, physical segment, expansion column]. Accumulate repeats."""
    segment, column = rows[:, :2].T
    ids = rows[:, :2].astype(int)
    if not np.array_equal(ids, rows[:, :2]) or (ids < 1).any() or (ids > n).any():
        raise ValueError("basis index outside segment range")
    values = np.zeros((3, n, n))
    np.add.at(values, (slice(None), segment.astype(int) - 1, column.astype(int) - 1), rows[:, 2:].T)
    return values


def compose(kernel, basis, load):
    """Project bare fields into the matrix, applying the load to local A + C."""
    return (kernel @ basis).sum(0) - load[:, None] * (basis[0] + basis[2])


@dataclass(frozen=True)
class State:
    geometry: Geometry
    interactions: np.ndarray
    load: np.ndarray
    fill_basis: np.ndarray
    current_basis: np.ndarray
    matrix: np.ndarray
    rhs: np.ndarray
    x: np.ndarray
    abc: np.ndarray
    currents: np.ndarray
    z: complex
    radians: np.ndarray
    field: np.ndarray
    soil: complex | None

    def verify(self, feed, voltage):
        """Check array order, signs and normalization *within* each implementation."""
        g = self.geometry
        expected_rhs = np.zeros_like(self.rhs)
        expected_rhs[feed] = -voltage / (g.length[feed] * g.wavelength)
        matrix = compose(self.interactions, self.fill_basis, self.load)
        abc = (self.current_basis @ self.x) * g.wavelength
        checks = {
            "rhs": relative(self.rhs - expected_rhs, self.rhs),
            "assembly": relative(matrix - self.matrix, self.matrix),
            "solve": residual(self.matrix, self.rhs, self.x),
            "expansion": relative(abc - self.abc, self.abc),
            "current": relative(self.abc[0] + self.abc[2] - self.currents, self.currents),
            "port": abs(self.z * self.currents[feed] / voltage - 1),
        }
        for name, error in checks.items():
            if not np.isfinite(error) or error > 1e-10:
                raise ValueError(f"inconsistent {name}: {error}")
        return checks


def native(directory, event, mhz):
    """One in-core, nonsymmetric wire matrix, one gap source, one RP request."""
    n = event.model.n
    (port,) = event.feeds
    (request,) = event.requests
    points = np.asarray(list(request.samples()))

    def get(unit, count, width):
        rows = np.loadtxt(directory / f"fort.{unit}", ndmin=2)
        if (
            rows.shape[1] != width
            or (count is not None and len(rows) != count)
            or not np.isfinite(rows).all()
        ):
            raise ValueError(f"unexpected trace in unit {unit}")
        return rows

    def pairs(a):
        return a[..., ::2] + 1j * a[..., 1::2]

    header = get(88, 1, 6)[0]
    wave = header[4]
    if tuple(header) != (n, 0, n, mhz, 299.8 / mhz, event.kh):
        raise ValueError("unexpected frequency, matrix size or KH")
    fill_basis = dense(n, get(89, None, 5))
    current_basis = dense(n, get(94, None, 5))
    values = get(90, n * n, 8)
    if not np.array_equal(values[:, :2], np.indices((n, n))[::-1].reshape(2, -1).T + 1):
        raise ValueError("unknown interaction order")
    # CMWW iterates over sources, then observers. FACTR transposes CM later.
    interactions = pairs(values[:, 2:]).reshape(n, n, 3).transpose(2, 1, 0)
    matrix = pairs(get(91, n * n, 2)).reshape(n, n)
    rhs = pairs(get(92, n, 2)).ravel()
    x = pairs(get(93, n, 2)).ravel()
    values = get(95, n, 17)
    if not np.array_equal(values[:, 0], event.tags):
        raise ValueError("segment tags differ")
    geometry = Geometry(values[:, 1:4], values[:, 4:7], values[:, 7], values[:, 8], wave)
    a, b, c, i = pairs(values[:, 9:]).T
    source = get(96, 1, 8)[0]
    voltage, current, z = pairs(source[2:])
    if (
        tuple(source[:2]) != port
        or voltage != event.model.sources[0][2]
        or current != i[port[1] - 1] * wave
    ):
        raise ValueError("source identity, drive or current differ")
    angles = get(97, len(points), 8)
    if not np.array_equal(angles[:, :2], points):
        raise ValueError("unexpected grid order")
    load = np.zeros(n, complex)
    if event.model.loads:
        rows = get(98, n, 3)
        if not np.array_equal(rows[:, 0], np.arange(1, n + 1)):
            raise ValueError("unexpected load order")
        load = pairs(rows[:, 1:]).ravel()
    soil = pairs(get(99, 1, 2)).item() if event.model.ground == 0 else None
    return State(
        geometry,
        interactions,
        load,
        fill_basis,
        current_basis,
        matrix,
        rhs,
        x,
        np.stack([a, b, c]) * wave,
        i * wave,
        z,
        angles[:, 2:4],
        pairs(angles[:, 4:]) * wave,
        soil,
    )


def candidate(program):
    """Check every Plan.solve center current against the backend and take its raw RP array."""
    (event,) = program.executions
    p = Plan(event.model, "cpu", kh=event.kh)
    g = p.geometry()
    matrix, rhs, x, abc = p.solve(g, order="legacy", tile=64)
    rows = []
    for segment, *terms in p.basis(g):
        rows.append(
            np.column_stack(
                (segment.numpy() + 1, np.arange(1, p.n + 1), *(v.numpy() for v in terms))
            )
        )
    basis = dense(p.n, np.vstack(rows))
    interactions = np.stack([v.numpy() for v in p.interactions(g, slice(None), order="legacy")])
    if p.ground in (0, 1):
        interactions += np.stack(
            [v.numpy() for v in p.interactions(g, slice(None), order="legacy", image=True)]
        )
    load = (p.model_loads(g) / g.length).numpy()
    currents = (abc[0] + abc[2]).numpy()
    (feed,) = p.feeds
    z = p.voltage[feed].item() / currents[feed]
    (result,) = execute(program, "torch")
    (obs,) = result.observations
    if obs.grid.kind != "RP" or not np.array_equal(result.solution.currents, currents):
        raise ValueError("candidate solve differs from the study backend")
    soil = None
    if p.ground == 0:
        eps, sigma = p.soil
        soil = eps - 1j * (ETA / K) * sigma * g.wavelength.item()
    return p, State(
        result.solution.geometry,
        interactions,
        load,
        basis,
        basis,
        matrix.numpy(),
        rhs.numpy(),
        x.numpy(),
        np.stack([v.numpy() for v in abc]),
        currents,
        z,
        np.deg2rad(obs.points),
        obs.values,
        soil,
    )
