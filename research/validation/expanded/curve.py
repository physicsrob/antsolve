"""Common frequency grid for the illustration. Scoring uses the actual dot frequencies."""

from ..paired.native import emit
from .engines import check_build, impedance
from .rods import OSU, SLEEVE, WIRE, arguments, axial, ohio


def samples(paths):
    import torch
    from antsolve.solvers.axial import Jacket

    torch.set_num_threads(1)
    check_build(*paths)
    deck = ohio(50)
    empty = ohio(50, 1.0)
    for f in range(480, 811, 5):
        raw = 1000 / impedance(paths, deck, "nec2", f)
        onec = 1000 / impedance(paths, deck, "opennec", f)
        if f == 630:
            # Air must be indistinguishable from leaving LD 7 out entirely.
            from dataclasses import replace

            no_jacket = impedance(paths, replace(deck, covers=()), "opennec", f)
            if no_jacket != impedance(paths, empty, "opennec", f):
                raise ValueError("LD 7 changed the air control")
        z, _ = axial(f, OSU, WIRE, 0.002, 1, jacket=Jacket(SLEEVE, 2.3))
        y = 1000 / z
        yield dict(
            MHz=f,
            bare_G=raw.real,
            bare_B=raw.imag,
            opennec_G=onec.real,
            opennec_B=onec.imag,
            default_G=y.real,
            default_B=y.imag,
        )


if __name__ == "__main__":
    emit(samples(arguments()))
