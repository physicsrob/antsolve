"""One dimensionless ordered Galerkin block and its first geometry derivatives."""
from dataclasses import dataclass
from functools import lru_cache
from math import factorial, fsum

try:
    from math import fma
except ImportError:
    fma = None

import numpy as np
from scipy.special import roots_legendre, sici


@dataclass
class Pair:
    delta: np.ndarray
    u: np.ndarray
    v: np.ndarray
    S: float
    T: float
    a: float

    def __post_init__(self):
        self.delta, self.u, self.v = (np.asarray(x, dtype=float) for x in
                                      (self.delta, self.u, self.v))
        if min(self.a, self.S, self.T) <= 0 or any(
                x.shape != (3,) or not np.isfinite(x).all()
                for x in (self.delta, self.u, self.v)):
            raise ValueError("expected finite 3-vectors and positive lengths")
        if not np.all(np.isfinite([self.a, self.S, self.T])) or any(
                abs(np.linalg.norm(x)-1) > 8e-15 for x in (self.u, self.v)):
            raise ValueError("expected finite lengths and unit tangents")


PARAMETERS = ('dx', 'dy', 'dz', 'S', 'T', 'a', 'ux', 'uy', 'uz', 'vx', 'vy', 'vz')
gauss = lru_cache(None)(roots_legendre)


def basis(x):
    sine, cosine = np.sin(x), np.cos(x)
    return (np.stack((np.ones_like(x), sine, -2*np.sin(x/2)**2), axis=-1),
            np.stack((np.zeros_like(x), cosine, -sine), axis=-1),
            np.stack((np.zeros_like(x), -sine, -cosine), axis=-1))


def panels(length, features):
    """Bound phase variation and grade toward minima of softened distances."""
    bounds = []
    todo = [(-length, length)]
    while todo:
        left, right = todo.pop()
        width = right-left
        for offset, slope, radius in features:
            speed2 = slope @ slope
            if speed2 == 0:
                continue
            peak = np.clip(-(offset @ slope)/speed2, left, right)
            nearest = offset + peak*slope
            if width**2 * speed2 > 4*(nearest @ nearest + radius**2):
                break
        else:
            if width <= 2:
                bounds.append((left, right))
                continue
        mid = (left+right)/2
        if mid in (left, right):
            raise ArithmeticError("panel narrower than coordinate resolution")
        todo.extend(((mid, right), (left, mid)))
    return np.asarray(bounds)


def nodes(bounds, order):
    z, w = gauss(order)
    mid = bounds.mean(axis=1)[:, None]
    half = np.diff(bounds, axis=1)/2
    return (mid + half*z).ravel(), (half*w).ravel()


def line_rule(p, b, T, order):
    """Physical-coordinate quadrature fallback for short, remote or long lines."""
    J, Jp, Jl = (np.empty((len(p), 3), complex) for _ in range(3))
    smooth = (T <= 1) & (T <= np.hypot(np.maximum(np.abs(p)-T, 0.), b))
    if smooth.any():
        z, w = gauss(order)
        t = T*z
        x = t-p[smooth, None]
        height = b[smooth, None]
        r = np.hypot(x,height)
        g = np.exp(-1j*r)/r
        dg = -(1+1j*r)*g/r**2
        weighted = (T*w)[:,None]*basis(t)[0]
        J[smooth], Jp[smooth], Jl[smooth] = (g @ weighted, (-x*dg) @ weighted,
                                               (height**2*dg) @ weighted)
    for i in np.flatnonzero(~smooth):
        center, height = p[i], b[i]
        cuts = panels(T, [(np.array([-center]), np.ones(1), height)])
        t, w = nodes(cuts, order)
        x = t-center
        r = np.hypot(x, height)
        g = np.exp(-1j*r)/r
        dg = -(1+1j*r)*g/r**2
        f = basis(t)[0]
        J[i] = (w*g) @ f
        Jp[i] = (-w*x*dg) @ f
        Jl[i] = (w*height**2*dg) @ f
    return J, Jp, Jl


def lines(p, b, T, order):
    """J = integral G f(t), partials in p, log b and T."""
    t = T*np.array([-1., 1.])
    f, df, _ = basis(t)
    x = t - p[:, None]
    r = np.hypot(x, b[:, None])
    wave = np.exp(-1j*r)
    g = wave/r
    sign = np.array([-1., 1.])
    E = (g*sign) @ f
    JT = g @ f
    L = np.empty_like(E)
    Jp = np.empty_like(E)
    Jl = np.empty_like(E)
    # Keep endpoint special-function differences in a well-conditioned region.
    closed = (r.max(axis=1) <= 4) & (np.abs(p)+b <= 8*T) & (T >= 1e-4)
    if np.any(~closed):
        L[~closed], Jp[~closed], Jl[~closed] = line_rule(p[~closed], b[~closed], T, order)
    if closed.any():
        X, R, B, P = x[closed], r[closed], b[closed], p[closed]
        H = np.diff(np.arcsinh(X/B[:, None]), axis=1).ravel()
        # A_n = integral R^n dh. Both J0 and integral exp(-iR) dt.
        prev, curr = H, np.full_like(H, 2*T)
        constant = H.astype(complex)
        plain = curr.astype(complex)
        powers = np.ones_like(R)
        for n in range(1, 65):
            powers *= R
            nxt = ((X[:, 1]*powers[:, 1]-X[:, 0]*powers[:, 0])
                   + n*B**2*prev)/(n+1)
            coeff = (-1j)**n / float(factorial(n))
            constant += coeff*curr
            plain += coeff*nxt
            prev, curr = curr, nxt
            if float(R.max())**(n+1)/float(factorial(n+1)) < 2e-18:
                break

        def traveling(q):
            # (R-qX)(R+qX)=B^2. Always form the smaller root by division.
            large = R + np.abs(X)
            y = np.where(q*X > 0, B[:, None]**2/large, large)
            si, ci = sici(y)
            return -q*np.exp(1j*q*P)*np.diff(ci-1j*si, axis=1).ravel()

        plus, minus = traveling(1), traveling(-1)
        sine, cosine = (plus-minus)/(2j), (plus+minus)/2
        L[closed] = np.column_stack((constant, sine, cosine-constant))
        Jp[closed] = np.column_stack((0*P, cosine, -sine)) - E[closed]
        Jl[closed] = (-(sign*wave[closed]*X/R) @ f +
                      1j*(sign*wave[closed]) @ df)
        Jl[closed, 0] -= 1j*plain
        Jl[closed, 2] += 1j*plain
    return L, Jp, Jl, JT


def corner_difference(d, s, u, t, v):
    if fma is None:
        return float(np.longdouble(d)+np.longdouble(s)*u+np.longdouble(t)*v)
    su, tv = s*u, t*v
    return fsum((d, su, tv, fma(s,u,-su), fma(t,v,-tv)))


def prime(J):
    return np.stack((0*J[:, 0], J[:, 0]+J[:, 2], -J[:, 1]), axis=-1)


def evaluate(pair, order=16, jacobian=True):
    """Return M and a (12,3,3) Jacobian in PARAMETERS order, or M alone.

    Rotation columns are infinitesimal active rotations about fixed world axes,
    each through that segment's center. The radius is the receiver's.
    """
    d, u, v, S, T, a = pair.delta, pair.u, pair.v, pair.S, pair.T, pair.a
    cross = np.cross
    cuts = panels(S, [(d-T*v, u, a), (d+T*v, u, a), (cross(d,v), cross(u,v), a)])
    interior, w = nodes(cuts, order)
    s = np.r_[interior, -S, S]
    w = np.r_[w, 0., 0.]
    signs = np.zeros_like(w)
    signs[-2:] = [-1, 1]
    pos = d+s[:, None]*u
    perp = cross(pos, v)
    b = np.sqrt(a*a+np.sum(perp**2, axis=1))
    p = pos @ v
    J, Jp, Jl, JT = lines(p, b, T, order)
    side = np.array([-1., 1.])
    edge, dedge, _ = basis(T*side)
    sep = pos[:, None, :]-(T*side)[:, None]*v
    # Form the four small corner residuals with a compensated dot product.
    for k in (-2,-1):
        for h in range(2):
            sep[k,h] = [corner_difference(d[j],s[k],u[j],-T*side[h],v[j]) for j in range(3)]
    r = np.sqrt(np.sum(sep**2,axis=2)+a*a)
    g = np.exp(-1j*r)/r
    radial = -(1+1j*r)*g/r**2
    E = (g*side) @ edge
    Q = E-prime(J)
    f, df, ddf = basis(s)
    c = u @ v
    A = (w[:, None]*f).T
    B = (w[:, None]*df-signs[:, None]*f).T
    M = c*(A @ J) + B @ Q
    if not jacobian:
        return M
    result = []
    axes = np.eye(3)
    for i in range(12):
        dd = axes[i] if i < 3 else np.zeros(3)
        dS, dT, da = (int(i == j) for j in (3,4,5))
        du = cross(axes[i-6], u) if 6 <= i < 9 else np.zeros(3)
        dv = cross(axes[i-9], v) if i >= 9 else np.zeros(3)
        ds = dS*s/S
        dz = dd+ds[:, None]*u+s[:, None]*du
        dp = dz @ v + pos @ dv
        dl = (a*da+np.sum(perp*(cross(dz,v)+cross(pos,dv)), axis=1))/b**2
        dJ = Jp*dp[:, None]+Jl*dl[:, None]+JT*dT
        dsep = dz[:,None,:]-(T*side)[:,None]*dv-(dT*side)[:,None]*v
        dE = (radial*side*(np.sum(sep*dsep,axis=2)+a*da)) @ edge + dT*(g @ dedge)
        dm = ((du @ v + u @ dv)*(A @ J) + c*(A @ dJ) + B @ (dE-prime(dJ)))
        if dS:
            dA = (w[:, None]*(f/S+df*ds[:, None])).T
            dB = (w[:, None]*(df/S+ddf*ds[:, None])-signs[:, None]*df*ds[:, None]).T
            dm += c*(dA @ J) + dB @ Q
        result.append(dm)
    return M, np.array(result)


def converged(pair, atol=2e-12, rtol=2e-12, orders=(8, 12, 18, 26, 38, 56, 80)):
    """Refine values and Jacobian together. Return M, jac, last absolute changes, order."""
    previous = None
    small = False
    for order in orders:
        m, j = evaluate(pair, order)
        current = np.concatenate((m[None], j))
        if previous is not None:
            delta = np.abs(current-previous)
            passed = np.all(delta <= atol+rtol*np.abs(current))
            if passed and small:
                return m, j, delta, order
            small = passed
        previous = current
    raise ArithmeticError("values or derivatives failed the requested refinement test")
