"""Transverse Galerkin controls for infinite parallel round PEC conductors.

Each wire carries a prescribed total current. Angular harmonics of its axial
current are free, including those of wires with zero prescribed total. The
normalization is for TEM in vacuum, with a loss diagnostic in the small skin
depth limit. See README.md for formulas and restrictions.
"""

from dataclasses import dataclass
from math import pi

import torch

ETA = 376.730313668  # vacuum wave impedance, ohms
_REAL = torch.float64


@dataclass
class _Disk:
    z: torch.Tensor  # complex center
    a: torch.Tensor  # radius
    m: torch.Tensor  # degrees in the primitive basis
    beta: torch.Tensor  # unit moment of each primitive
    centers: torch.Tensor  # location of each primitive
    w: torch.Tensor  # complex Poisson parameters
    weights: torch.Tensor  # group Poisson profiles by independent amplitude
    project: torch.Tensor  # free modes to low harmonics + Poisson profiles
    low: int  # size of ordinary Fourier block, including mean


@dataclass
class Section:
    z: torch.Tensor  # normalized modal impedance (ohms)
    loss: torch.Tensor  # resistance divided by isolated resistance
    volts: torch.Tensor  # potential of each conductor, arbitrary common offset
    coefficients: tuple[torch.Tensor, ...]
    disks: tuple[_Disk, ...]
    free_matrix: torch.Tensor
    scaled: torch.Tensor  # normalized by the self energy on each wire

    def profile(self, i: int, phi: torch.Tensor) -> torch.Tensor:
        """Evaluate 2 pi a K_z on conductor i. Angles in radians from global +x."""
        phi = torch.as_tensor(phi, dtype=_REAL)
        disk = self.disks[i]
        c = disk.project @ self.coefficients[i]
        h = disk.low
        f = c[0]
        if h > 1:
            angles = phi[..., None] * disk.m[1:h:2]
            f = f + 2 * (torch.cos(angles) @ c[1:h:2] + torch.sin(angles) @ c[2:h:2])
        w = disk.w
        # Use angular differences to avoid cancellation around the facing point.
        q = w.abs()
        d2 = (1 - q).square() + 4 * q * torch.sin((phi[..., None] - w.angle()) / 2).square()
        return f + (((1 - q) * (1 + q) / d2) @ c[h:])

    def condition(self) -> tuple[float, float, float]:
        """Shape block 2-norm conditions, raw, Jacobi, and self energy scaled."""
        g = self.free_matrix.detach()
        if not g.numel():
            return 1.0, 1.0, 1.0
        d = g.diag().rsqrt()
        values = []
        for block in (g, d[:, None] * g * d, self.scaled.detach()):
            eig = torch.linalg.eigvalsh(block)
            if eig[0] <= 0:
                raise ArithmeticError("shape block must be positive definite")
            values.append(float(eig[-1] / eig[0]))
        return tuple(values)


def _disk(i, centers, radii, order, neighbors, frozen, common_images):
    z, a = centers[i], radii[i]
    w = centers[:0]
    weights = torch.empty((0, 0), dtype=_REAL)
    if neighbors:
        j = list(neighbors)
        delta = centers[j] - z
        distance = delta.abs()
        # acosh(1 + gap * (gap + 2 a_j) / (2 D a_i)), evaluated near contact.
        gap = distance - a - radii[j]
        xi = 2 * torch.asinh(torch.sqrt(gap * (gap + 2 * radii[j]) / (4 * distance * a)))
        w = torch.exp(-xi) * (delta / distance)
        scale = w.abs() ** (order + 1)
        if (scale < 1e-4).any():
            raise ValueError("tail too small for stable subtraction at this order")
        weights = torch.diag(1 / scale)
        if common_images:
            if (a != radii[j]).any():
                raise ValueError("Kelvin common mode requires equal radii")
            # r_k = sinh(k xi) / sinh((k+1) xi), written without overflow.
            k = torch.arange(1, common_images + 1, dtype=_REAL)
            t = -2 * xi[:, None]
            wk = w[:, None] * torch.expm1(k * t) / torch.expm1((k + 1) * t)
            w = torch.cat((w, wk.flatten()))
            # Sum alternating differences of image k and image k+1. The
            # center term vanishes after subtracting low harmonics.
            sign = 2 * (-1.0) ** k
            sign[-1] /= 2
            weights = torch.block_diag(weights, torch.kron(weights, sign[:, None]))
        if frozen:
            w, weights = w.detach(), weights.detach()
    low = 1 + 2 * order
    n = len(w)
    m = torch.tensor([0] + [k for k in range(1, order + 1) for _ in range(2)] + [0] * n)
    beta = torch.tensor([1] + [1, 1j] * order + [1] * n, dtype=torch.complex128)
    positions = torch.cat((z.expand(low), z + a * w))

    # Each added free column is a Poisson profile minus its low harmonics.
    project = torch.eye(low + n, dtype=_REAL)
    if n:
        moments = (beta[:low, None].conj() * w ** m[:low, None]).real
        high = torch.cat((-moments @ weights, weights))
        project = torch.cat((project[:, :low], high), dim=1)
    return _Disk(z, a, m, beta, positions, w, weights, project, low)


def _self(disk):
    """Self potential and squared-current integral. Tail intersections are exact."""
    p = disk.low
    m = disk.m[1:p]
    potential = torch.diag(torch.cat((-disk.a.log()[None], 1 / m.to(_REAL))))
    heat = torch.diag(torch.cat((torch.ones(1, dtype=_REAL), 2 * torch.ones_like(m, dtype=_REAL))))
    if len(disk.w):
        k = (p + 1) // 2
        t = disk.w[:, None] * disk.w.conj()
        weights = disk.weights
        high_g = -torch.log1p(-t).real
        for degree in range(1, k):
            high_g = high_g - (t**degree).real / degree
        high_h = 2 * (t**k / (1 - t)).real
        potential = torch.block_diag(potential, weights.T @ high_g @ weights)
        heat = torch.block_diag(heat, weights.T @ high_h @ weights)
    return potential, heat / disk.a


def _mutual(left, right):
    """Taylor moments of -log(distance) between two different circles."""
    d = right.centers - left.centers[:, None]
    m, n = left.m[:, None], right.m
    # exp(lgamma) gives (m + n - 1)!/(m! n!) without factorial overflow.
    total = m + n
    weight = torch.exp(
        total.clamp(min=1).to(_REAL).lgamma()
        - (m + 1).to(_REAL).lgamma()
        - (n + 1).to(_REAL).lgamma()
    )
    term = left.beta[:, None] * (left.a / d) ** m * right.beta * (-right.a / d) ** n
    raw = torch.where(total == 0, -d.abs().log(), weight * term.real)
    return left.project.T @ raw @ right.project


def solve(centers, radii, currents, order=1, edges=(), *, frozen=False, common_images=0):
    """Compute a real TEM mode for a neutral prescribed current vector.

    Centers are N complex positions. Radii use the same distance unit. Each
    undirected edge (i, j) adds one independent gap mode on *each* conductor.
    All ordinary sine and cosine harmonics 1..order remain free. Setting
    frozen is a deliberately incomplete gradient control. common_images
    adds a second independent mode from a fixed number of Kelvin images
    for each equal-radius pair. CPU float64 only.
    """
    centers = torch.as_tensor(centers, dtype=torch.complex128)
    radii = torch.as_tensor(radii, dtype=_REAL)
    currents = torch.as_tensor(currents, dtype=_REAL)
    size = len(centers)
    if size < 2 or centers.shape != (size,) or radii.shape != (size,) or currents.shape != (size,):
        raise ValueError("need equal-length vectors for at least two conductors")
    if order < 0 or order > 128:
        raise ValueError("order must be between 0 and 128")
    if common_images < 0:
        raise ValueError("need nonnegative image count")
    if (radii <= 0).any() or not (currents != 0).any() or currents.sum().abs() > 1e-12:
        raise ValueError("need positive radii and a nonzero neutral current mode")
    for i in range(size):
        if ((centers[i] - centers[:i]).abs() <= radii[i] + radii[:i]).any():
            raise ValueError("touching and overlapping cylinders are excluded")
    neighbors = [[] for _ in range(size)]
    for i, j in edges:
        if not (0 <= i < size and 0 <= j < size) or i == j or j in neighbors[i]:
            raise ValueError("invalid or repeated neighbor")
        neighbors[i].append(j)
        neighbors[j].append(i)
    disks = tuple(
        _disk(i, centers, radii, order, neighbors[i], frozen, common_images) for i in range(size)
    )
    blocks = {}
    heat = []
    means = []
    lengths = [d.project.shape[1] for d in disks]
    for i, disk in enumerate(disks):
        means.append(sum(lengths[:i]))
        blocks[i, i], r = _self(disk)
        heat.append(r)
        for j in range(i):
            blocks[j, i] = _mutual(disks[j], disk)
            blocks[i, j] = blocks[j, i].T
    g = torch.cat([torch.cat([blocks[i, j] for j in range(size)], dim=1) for i in range(size)])
    free = [k for k in range(len(g)) if k not in means]
    c = g.new_zeros(len(g))
    c[means] = currents
    shape = g[free][:, free]
    scaled = shape
    if free:
        # Orthonormalize the angular columns in their own disk energy.
        # Common and differential columns become nearly parallel at large D.
        own = torch.block_diag(*(blocks[i, i][1:, 1:] for i in range(size)))
        lower = torch.linalg.cholesky(own)
        left = torch.linalg.solve_triangular(lower, shape, upper=False)
        scaled = torch.linalg.solve_triangular(lower, left.T, upper=False).T
        b = -g[free][:, means] @ currents[:, None]
        rhs = torch.linalg.solve_triangular(lower, b, upper=False)
        sol = torch.linalg.solve(scaled, rhs)
        c[free] = torch.linalg.solve_triangular(lower.T, sol, upper=True).flatten()
    volts = (ETA / (2 * pi)) * (g[means] @ c)
    loss = c @ torch.block_diag(*heat) @ c / (currents.square() / radii).sum()
    return Section(currents @ volts, loss, volts, c.split(lengths), disks, shape, scaled)
