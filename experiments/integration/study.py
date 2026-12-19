"""Use candidate wire interactions in the existing Galerkin solve, opt-in only."""

from necneo import Galerkin
from necneo.solvers import kernels, sinusoidal
from necneo.solvers.integrals import pairs
from necneo.solvers.problem import Conditions

from .pairs import integrate


def reactions(g, rule=integrate, *, image=False):
    """Use the original weak study as the default for contact experiments."""
    return pairs.reactions(g, rule, image=image)


def hybrid(plan, g, trial, *, rule=integrate):
    """Change only the local reduced wire integral. Leave testing to the solver."""
    h = reactions(g, rule)
    if plan.ground == 1:
        h = h - reactions(g, rule, image=True)
    return sinusoidal._test_fields(plan, g, trial, h, None, 12)


class _System(kernels.Integrated):
    def __init__(self, *args, test, **kwargs):
        self.test = test
        super().__init__(*args, **kwargs)

    def _wire_map(self):
        plan = self.plan
        if plan.ek or plan.kh is not None or plan.ground not in (-1, 1):
            raise ValueError("study requires reduced wires in free space or over perfect ground")
        return self.test(plan, self.geometry, self.trial)

    def saved_operator(self, *, native):
        raise ValueError("integration study cannot export saved systems")


class Study(Galerkin):
    """Compare integration rules on the same geometry without global patches."""

    def __init__(self, test=hybrid):
        super().__init__()
        self.test = test

    def prepare(
        self, wires, sampling, frequency_hz, *, conditions=Conditions(), reuse=None, retain=False
    ):
        if reuse is not None:
            raise ValueError("integration study cannot reuse saved systems")
        return _System(
            wires, sampling, frequency_hz, conditions=conditions, retain=retain, test=self.test
        )
