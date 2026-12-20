"""Scaled PEC sphere, e^(+j omega t), a=1 m and x=ka."""

from dataclasses import dataclass
from functools import cached_property
import numpy as np
from scipy import linalg, optimize, sparse, special

from ...bends import rwg
from ..boundary.body import sphere
from ..boundary.reference import plane, point_source

ETA = rwg.ETA


def cavity(polarization="E"):
    """First TM (electric center) or TE (magnetic center) root of the sphere."""
    if polarization == "H":
        return optimize.brentq(lambda x: special.spherical_jn(1, x), 4, 5)
    if polarization != "E":
        raise ValueError("use E or H")

    def slope(x):
        return special.spherical_jn(1, x) + x * special.spherical_jn(1, x, derivative=True)

    return optimize.brentq(slope, 2.4, 3)


def mie(x, nmax=18):
    """Exact scattering efficiency, forward and back x field times r exp(jkr)."""
    n = np.arange(1, nmax + 1)

    def riccati(f):
        y = f(n, x)
        return x * y, y + x * f(n, x, derivative=True)

    p, dp = riccati(special.spherical_jn)
    c, dc = riccati(special.spherical_yn)
    a = dp / (dp - 1j * dc)
    b = p / (p - 1j * c)
    w = 2 * n + 1
    efficiency = 2 / x**2 * (w @ (abs(a) ** 2 + abs(b) ** 2))
    f = -0.5j / x * (w @ (a + b))
    back = -0.5j / x * (w @ ((-1) ** (n + 1) * (a - b)))
    return efficiency, f, back


def matrix(body, order, degree, cutoff):
    """Same half-matrix assembly as the open-sheet experiment."""
    labels = body.mapping.ravel()
    incidence = sparse.csr_matrix(
        (np.sign(labels).astype(float), (np.arange(len(labels)), abs(labels) - 1)),
        shape=(len(labels), body.n),
    )
    upper = incidence.T @ rwg._assemble(
        body.xyz, body.mapping, body.n, body.k, order, degree, cutoff, 1
    )
    return upper + upper.T


@dataclass
class Problem:
    body: object
    a: np.ndarray
    rhs: np.ndarray
    center: np.ndarray

    @classmethod
    def build(cls, x, level=2, *, order=10, degree=6, cutoff=1.65, match=True):
        body = sphere(
            np.zeros(3), 1, level, x, match_volume=match, degree=degree, order=order, cutoff=cutoff
        )
        a = matrix(body, order, degree, cutoff)
        rhs = body.test(*plane(x, body.points))[: body.n]
        # By reciprocity a unit dipole at the center generates the transpose
        # of the center electric field map. Sign chosen for minus scattered E.
        center = np.array(
            [-body.test(*point_source(x, body.points, np.zeros(3), d))[: body.n] for d in np.eye(3)]
        )
        return cls(body, a, rhs, center)

    @cached_property
    def center_h(self):
        """Minus eta times the magnetic field of unit electric edge currents."""
        b = self.body
        return np.array(
            [-b.test(*point_source(b.k, b.points, np.zeros(3), d))[b.n :] for d in np.eye(3)]
        )

    def system(self, weight=0.0):
        if weight == "center_H":
            adjoint = self.center_h.conj().T / ETA
            return self.a + adjoint @ self.center_h, self.rhs + adjoint[:, 1]
        if weight in ("combined", "magnetic", "weak"):
            if not hasattr(self, "_m"):
                from .magnetic import magnetic

                self._m = magnetic(self.body)
            if weight == "magnetic":
                return self._m
            beta = 0.01 if weight == "weak" else 1.0
            return self.a + beta * self._m[0], self.rhs + beta * self._m[1]
        if not weight:
            return self.a, self.rhs
        adjoint = weight / ETA * self.center.conj().T
        return self.a + adjoint @ self.center, self.rhs + adjoint[:, 0]

    def modal(self, polarization="E"):
        # Inverse of a dipole response selects a scalar resonance indicator.
        c = self.center[0] if polarization == "E" else self.center_h[1]
        u = linalg.solve(self.a, c.conj())
        return ETA / (c @ u)


def locate(level, *, polarization="E", **options):
    """Secant continuation of Im(reciprocal dipole reaction) near a selected interior mode."""
    # A volume-equivalent radius gives the initial shift on inscribed meshes.
    nominal = cavity(polarization)
    if options.get("match", True):
        x = nominal
    else:
        b = sphere(np.zeros(3), 1, level, nominal)
        x = nominal * (4 * np.pi / (3 * b.volume)) ** (1 / 3)
    cache = []

    def indicator(t):
        p = Problem.build(t, level, **options)
        m = p.modal(polarization)
        cache.append((p, m))
        if len(cache) > 3:
            del cache[0]
        return m.imag

    root = optimize.newton(indicator, x, x1=x + 0.002, tol=5e-13, maxiter=9)
    p, m = cache[-1]
    if abs(p.body.k - root) > 1.0e-12:
        raise ValueError("resonance search stalled")
    # Linearized width using two distinct nearby samples. The final secant
    # can be too short for a reliable derivative.
    p0, m0 = cache[-3]
    derivative = (m.imag - m0.imag) / (p.body.k - p0.body.k)
    return p, m.real / derivative


def solution(problem, weight):
    a, rhs = problem.system(weight)
    lu, piv = linalg.lu_factor(a)
    u = linalg.lu_solve((lu, piv), rhs)
    rcond, info = linalg.lapack.zgecon(lu, np.linalg.norm(a, 1))
    if info:
        raise ArithmeticError("condition estimate failed")
    return u, 1 / rcond, np.linalg.norm(a @ u - rhs) / np.linalg.norm(rhs)


def observe(p, weight, *, order=10, check=False):
    from ..boundary.reference import sphere_rule

    u, cond, resid = solution(p, weight)
    b = p.body
    q = np.r_[u, np.zeros_like(u)]
    probes = 0.35 * np.vstack([np.eye(3), -np.eye(3)])
    positions = np.vstack((np.zeros(3), probes))
    electric, magnetic = b.fields(q, positions)
    if check:
        e, _ = b.potentials(q, positions, cutoff=6.0)
        independent = np.linalg.norm(e - electric) / max(1, np.linalg.norm(e))
    else:
        independent = ""
    ei, hi = plane(b.k, positions)
    interior = electric + ei
    inside = np.linalg.norm(interior[1:]) / np.sqrt(len(probes))
    magnetic_inside = ETA * np.linalg.norm((magnetic + hi)[1:]) / np.sqrt(len(probes))
    rays, weights = sphere_rule(order)
    far = b.far(q, np.vstack(([0, 0, 1], [0, 0, -1], rays)))
    f, g = far[:2, 0]
    qsca = weights @ np.sum(abs(far[2:]) ** 2, axis=1) / np.pi
    qext = ETA * np.vdot(u, p.rhs).real / np.pi
    exact, f0, g0 = mie(b.k)
    return dict(
        method={0: "electric", 1: "center", 0.1: "center0.1", 10: "center10"}.get(weight, weight),
        cond1_est=cond,
        solve_resid=resid,
        efie_resid=np.linalg.norm(p.a @ u - p.rhs) / np.linalg.norm(p.rhs),
        center=np.linalg.norm(interior[0]),
        probe_E=inside,
        probe_etaH=magnetic_inside,
        potential_check=independent,
        edge_norm_A=np.linalg.norm(u),
        qsca=qsca,
        qext=qext,
        optical_rel=abs(qext / qsca - 1),
        q_exact=exact,
        q_error=abs(qsca / exact - 1),
        forward_re=f.real,
        forward_im=f.imag,
        back_re=g.real,
        back_im=g.imag,
        forward_error=abs(f / f0 - 1),
        back_error=abs(g / g0 - 1),
    )
