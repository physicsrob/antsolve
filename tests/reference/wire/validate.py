"""Check the ordered interaction and first derivatives without solving an antenna."""

import numpy as np
import torch

from antsolve.kernels import Geometry
from antsolve.solvers import sinusoidal

from .derivatives import NAMES
from .quadrature import integrate


def _real(array):
    return torch.as_tensor(np.array(array), dtype=torch.float64)


def _batch(cases):
    return tuple(_real([p[k] for p in cases]) for k in ("delta", "u", "v", "S", "T", "a"))


def evaluate(delta, u, v, S, T, a, w, *, rule=integrate):
    """Return one matrix and its source tilt derivative."""
    args = _batch([dict(delta=delta, u=u, v=v, S=S, T=T, a=a)])
    d, receiver, source, s, t, radius = args

    def tilted(angle):
        direction = source * angle.cos() + _real(w) * angle.sin()
        return rule(d, receiver, direction, s, t, radius)[0]

    pair = torch.func.jvp(tilted, (_real(0.0),), (_real(1.0),))
    return tuple(q.numpy() for q in pair)


def _geometry(delta, u, v, S, T, radius):
    """Map one dimensionless ordered pair into the solver's wavelength units."""
    assert len(S) == 1
    k = sinusoidal.K
    return Geometry(
        torch.cat((delta, torch.zeros_like(delta))) / k,
        torch.cat((u, v)),
        torch.cat((S, T)) * (2 / k),
        radius.repeat(2) / k,
        delta.new_tensor(1.0),
    )


def moved(args, x):
    """Displace, rotate through the centers to first order, and resize each pair."""
    delta, u, v, S, T, a = args
    du = torch.linalg.cross(x[3:6].expand_as(u), u)
    dv = torch.linalg.cross(x[6:9].expand_as(v), v)
    return delta + x[:3], u + du, v + dv, S + x[9], T + x[10], a + x[11]


def jacobians(cases, rule=integrate):
    """All derivatives of a batch, in the same coordinates as the NumPy audit."""
    args = _batch(cases)

    def motion(x):
        m = rule(*moved(args, x))
        return torch.view_as_real(m), m

    jac, value = torch.func.jacfwd(motion, has_aux=True)(args[0].new_zeros(len(NAMES)))
    return value.numpy(), torch.view_as_complex(jac.movedim(-1, 1).contiguous()).numpy()
