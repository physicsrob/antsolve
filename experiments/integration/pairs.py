"""Original integration study, using the earlier weak rule on close pairs."""

from functools import partial

from antsolve.solvers.integrals import pairs

from .quadrature import weak

integrate = partial(pairs.integrate, near=weak)
_partitioned = partial(pairs._partitioned, near=weak)
