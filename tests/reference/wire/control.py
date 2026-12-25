"""Run independent wire quadratures through the same basis and excitation."""

from antsolve import Galerkin
from antsolve.solvers import kernels, sinusoidal
from antsolve.solvers.integrals import assembly, pairs
from antsolve.solvers.problem import Conditions

from .quadrature import integrate


def reactions(g, rule=integrate, *, image=False):
    """Keep edge and corner charges in the weak form at contacts."""
    return pairs.reactions(g, rule, image=image)


def hybrid(plan, g, trial, *, rule=integrate):
    """Change only the local reduced wire integral. Leave testing to the solver."""
    h = reactions(g, rule)
    if plan.ground == 1:
        h = h - reactions(g, rule, image=True)
    return assembly.project(plan, g, trial, h, None, 12)


def line_map(plan, g, trial, order=12):
    """Control with the original reduced wire equation and analytical edges."""
    if plan.ek:
        raise ValueError("the reduced line control does not support EK")
    field, extra = assembly.fields(plan, g, order, spectral=False)
    return assembly.project(plan, g, trial, field, extra, order)


class _System(kernels.Integrated):
    def _layout(self, wires, sampling, conditions):
        return sampling

    def _basis(self):
        return sinusoidal._trial(self.plan, self.geometry)

    def __init__(self, *args, test, **kwargs):
        self.test = test
        super().__init__(*args, **kwargs)

    def _wire_map(self):
        plan = self.plan
        if self.test is line_map:
            return self.test(plan, self.geometry, self.trial)
        if plan.ek or plan.kh is not None or plan.ground not in (-1, 1):
            raise ValueError("study requires reduced wires in free space or over perfect ground")
        return self.test(plan, self.geometry, self.trial)

    def saved_operator(self):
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


class LineControl(Study):
    """Reproduce the pre-surface-correction evidence without shipping a third solver."""

    name = "galerkin"

    def __init__(self):
        super().__init__(line_map)
