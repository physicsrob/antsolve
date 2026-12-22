"""Offset the measured heights by one degree without repeating the central runs."""

from .peak import peaks
from .height import SCREENS
from ..expanded.pipes import DEGREE, WIRES, arguments, model, observations
from ..paired.native import emit


def generate(paths):
    from antsolve import DefaultSolver

    from .predict import brown

    if not paths:
        raise ValueError("supply --native BUILD ONEC for the paired wire controls")
    solver = DefaultSolver()
    lab = peaks()
    heights = {d: a for d, a, z in observations() if z is None and d in lab}
    for case, d, level, params in brown():
        if case != "figure_5" or level != 1 or d not in lab:
            continue
        ground = "plane" if params["screen_radius"] is None else "disk"
        if params["screen_radius"] != SCREENS[ground] or params["height"] != heights[d] * DEGREE:
            raise ValueError("coaxial fixture differs from the central trial")
        for dh in (-1, 1):
            h = heights[d] + dh
            if ground == "plane":
                for name in (*WIRES, "default"):
                    z, _, residual = model(paths, name, d, h, 1)
                    yield dict(
                        model="gap" if name == "default" else name,
                        diameter=d,
                        height=h,
                        R=z.real,
                        X=z.imag,
                        residual=residual,
                        power_defect="",
                    )
            state = solver.solve_monopole(**dict(params, height=h * DEGREE), level=1)
            z = state.impedance.item()
            power = (state.radiated_power(order=48) + state.absorbed_power()) / state.accepted_power
            yield dict(
                model=ground,
                diameter=d,
                height=h,
                R=z.real,
                X=z.imag,
                residual=state.relative_residual,
                power_defect=power.item() - 1,
            )


if __name__ == "__main__":
    emit(generate(arguments()))
