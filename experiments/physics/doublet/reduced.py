"""Pair the facing cosines at equal heights of the rounded doublet."""

from dataclasses import dataclass

import numpy as np
from scipy import linalg, sparse

from ...bends import geometry, surface
from ..coupled.pair import common_shape


def line(tube):
    """Return straight feeder panels in order of increasing height."""
    straight = ~tube.curvature.any(axis=1)
    up = np.flatnonzero(straight & (tube.tangent[:, 2] == 1))
    down = np.flatnonzero(straight & (tube.tangent[:, 2] == -1))[::-1]
    z = tube.origin[up, 2]
    if not (
        np.allclose(tube.length[up], tube.length[down], rtol=0, atol=1e-12)
        and np.allclose(z, tube.origin[down, 2] - tube.length[down], rtol=0, atol=1e-12)
    ):
        raise ValueError("nonmatching feeder cuts")
    return up, down, np.r_[z, z[-1] + tube.length[up[-1]]]


def facing(tube, panel, side, order):
    """Map D or C cosine coefficients into each path frame."""
    theta = np.arctan2(-side * tube.e2[panel, 1], -side * tube.e1[panel, 1])
    angles = theta * np.arange(1, order + 1)
    return np.stack((np.cos(angles), np.sin(angles)), axis=1)


def pair_columns(tube, up, down, *, order, axial, both):
    """Four columns on two rings. Retain both first sines independently."""
    x = (tube.origin[up, 1] - tube.origin[down, 1]) / (2 * tube.a)
    d = np.exp(-np.arccosh(x) * np.arange(order))
    c = common_shape(12, x)[0][:order] if both else d
    profiles = np.stack((c / np.linalg.norm(c), d / np.linalg.norm(d)), axis=1) / np.sqrt(2)
    block = np.zeros((2, order, 2, 4))
    for i, (panel, side) in enumerate(((up, 1), (down, -1))):
        rotation = facing(tube, panel, side, order)
        # The negative-y path runs downward. Its axial current changes
        # sign in +z, whereas the charge is a scalar.
        signs = (side, 1) if axial else (1, side)
        block[i, :, :, :2] = rotation[:, :, None] * (profiles * signs)[:, None, :]
        block[i, 0, :, 2 + i] = (-rotation[0, 1], rotation[0, 0])
    return block.reshape(4 * order, 4)


def projection(tube, space, bands=0, order=3):
    """Embed reduced coefficients in surface._maps order for this path."""
    n = tube.n
    width = 1 + 2 * order
    keep = np.ones(((2 * n - 1) * width + n,), bool)
    # Axial node groups are followed by panel groups (mean hoop and
    # nonconstant divergence). All mean bubbles are retained separately.
    groups = keep[:-n].reshape(-1, width)
    if space in {f"F{j}" for j in range(1, order + 1)}:
        groups[:, 1 + 2 * int(space[1]) :] = False
        return sparse.eye(len(keep), format="csr")[:, keep]

    if space not in ("local", "D", "CD") or not 0 <= bands <= 5:
        raise ValueError("unknown restriction")
    level = n // 98
    # Same physical margins at both levels. The first five bands per
    # level next to each arc have cuts at fractions (j/(5*level))**3.
    restricted = ~tube.curvature.any(axis=1) & (tube.drive == 0)
    for section, direction in ((3, -1), (5, 1), (11, -1), (15, 1), (21, -1), (23, 1)):
        ids = np.flatnonzero(tube.section == section)[::direction]
        if len(ids) != 5 * level:
            raise ValueError("wrong doublet mesh")
        restricted[ids[: bands * level]] = False
    joints = np.unique(tube.joint[restricted])
    # Any boundary axial node takes the restriction on the straight.
    groups[joints[joints > 0] - 1, 3:] = False
    groups[n - 1 + np.flatnonzero(restricted), 3:] = False
    if space == "local":
        return sparse.eye(len(keep), format="csr")[:, keep]

    up, down, _ = line(tube)
    up, down = up[restricted[up]], down[restricted[down]]
    axial = np.column_stack((np.r_[up[0] - 1, up], np.r_[down[0], down - 1]))
    charge = n - 1 + np.column_stack((up, down))
    pairs = np.vstack((axial, charge))
    groups[pairs, 1:] = False
    blocks = []
    for indices, is_axial in ((axial, True), (charge, False)):
        basis = pair_columns(tube, up[0], down[0], order=order, axial=is_axial, both=space == "CD")
        blocks.append(sparse.kron(sparse.eye(len(indices)), basis, format="coo"))
    values = sparse.block_diag(blocks, format="coo")
    rows = (width * pairs[:, :, None] + np.arange(1, width)).ravel()
    extra = sparse.csr_matrix(
        (values.data, (rows[values.row], values.col)), shape=(len(keep), values.shape[1])
    )
    return sparse.hstack((sparse.eye(len(keep), format="csr")[:, keep], extra), format="csr")


@dataclass
class Current:
    tube: geometry.Tube
    axial: np.ndarray
    hoop: np.ndarray
    bubble: np.ndarray
    z: complex
    unknowns: int
    residual: float
    coeff: np.ndarray


class Equation:
    """Assemble one full system and solve real Galerkin restrictions of it."""

    def __init__(self, tube, order=3, quadrature=8):
        self.order = order
        width = 1 + 2 * order
        self.tube = tube
        pairs = surface.integrate(tube, order, order=quadrature, threads=1)
        self.v, div = surface._maps(tube, order, True)
        stride = 3 * width + 1
        test = (self.v[::stride] + self.v[width::stride]) / 2
        test += (2 / 3) * self.v[3 * width :: stride]
        self.b = test.T @ (tube.drive * tube.length)
        a = surface._project(self.v, surface._gram(pairs, 3, width, True))
        a -= surface._project(div, surface._gram(pairs, 1, width, True))
        a *= 1j * surface.ETA * tube.k
        self.a = a

    def solve(self, space, bands=0):
        width = 1 + 2 * self.order
        lift = projection(self.tube, space, bands, self.order)
        a = surface._project(lift, self.a)
        rhs = lift.T @ self.b
        scale = 1 / np.sqrt(np.max(abs(a), axis=1))
        a *= scale[:, None]
        a *= scale[None, :]
        coeff = scale * linalg.solve(a, rhs * scale, assume_a="sym", overwrite_a=True)
        full = lift @ coeff
        residual = np.linalg.norm(lift.T @ (self.a @ full - self.b)) / np.linalg.norm(rhs)
        panel = (self.v @ full).reshape(self.tube.n, -1)
        axial = panel[:, : 2 * width].reshape(self.tube.n, 2, width)
        hoop = panel[:, 2 * width : 3 * width] / self.tube.a
        return Current(
            self.tube, axial, hoop, panel[:, -1], 1 / (self.b @ full), len(coeff), residual, full
        )
