"""Generate small checked tables or run only the fast, independent checks."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy import optimize

from . import annulus as ring
from .annulus import EPS, RATIO
from .maxwell import Axisymmetric, step_poisson
from .pair import potential, quasitem
from .spectral import Spectrum, radiation, response

GAP = 0.002
PROBE = 0.435
LOSSY = EPS - 0.1j
HERE = Path(__file__).resolve().parent


def require(ok, name):
    if not ok:
        raise AssertionError(name)


def difference(fn, x, step=1e-4):
    return (fn(x + step) - fn(x - step)) / (2 * step)


def kernel_checks():
    x = np.logspace(-9, 7, 65)
    for d, eps in ((2, 4), (RATIO, LOSSY)):
        free = ring.bare(x)
        coated = ring.sheet(x, d, eps)
        np.testing.assert_allclose(ring.sheet(x, d, 1), free, rtol=2e-14)
        np.testing.assert_allclose(ring.sheet(x, 1, eps), free, rtol=2e-14)
        np.testing.assert_allclose(coated[0] - free[0], ring.local(d, eps), atol=1e-12)
        np.testing.assert_allclose(coated[-1] / free[-1], 2 / (1 + eps), rtol=1e-7)
        require(np.all((coated.real > 0) & (coated.real <= free)), "electrostatic energy")
        de, dd, heat = ring.sensitivities(x, d, eps)
        check_e = difference(lambda e: ring.sheet(x, d, e), eps, 1e-5)
        check_d = difference(lambda r: ring.sheet(x, r, eps), d, 1e-5)
        np.testing.assert_allclose(coated.imag, heat, atol=1e-13)
        np.testing.assert_allclose(de, check_e, atol=1e-9)
        np.testing.assert_allclose(dd, check_d, atol=1e-9)
        yield dict(
            b_over_a=d,
            eps_real=eps.real,
            eps_loss=-eps.imag,
            local_limit_error=abs(coated[0] - free[0] - ring.local(d, eps)),
            planar_limit_error=abs(coated[-1] / free[-1] - 2 / (1 + eps)),
            heat_error=max(abs(coated.imag - heat)),
            deps_error=max(abs(de - check_e)),
            dd_error=max(abs(dd - check_d)),
        )


def energy_checks():
    for n in (11, 21, 41, 81):
        for rim in (True, False):
            row = ring.charge_energy(n, rim)
            refined = ring.charge_energy(n, rim, cutoff=4096)
            for key in ("bare", "nonlocal_sheet"):
                require(row[key] > 0, "negative charge energy")
                require(abs(row[key] - refined[key]) < row["tail_bound"] + 1e-11, "spectral tail")
            require((row["local"] < 0) == rim, "coarse interior and rim sign test")
            yield row


def junction_checks(quick=False):
    widths = (0.05,) if quick else (0.5, 0.125, 0.05, 0.025, 0.01, 0.001)
    for h in widths:
        row = ring.transition(h)
        refined = ring.transition(h, cutoff=4096)
        require(abs(row["masked"] - refined["masked"]) < 1e-6, "transition tail")
        fem = step_poisson(h, RATIO, EPS, degree=3)
        for key in ("bare", "uniform"):
            require(abs(row[key] - fem[key + "_fem"]) < 2e-4, "Poisson control")
        require(row["uniform"] < fem["step_fem"] < row["bare"], "material monotonicity")
        if h <= 0.05:
            require(row["masked"] < 0, "indefinite truncation")
        yield dict(**row, **fem)


def pair_checks():
    for d, eps in ((RATIO, EPS), (2, 4)):
        for spacing in (10, 5, 3, 2.2, 2.02):
            air = np.arccosh(spacing * d / 2)
            require(abs(potential(spacing, d, 1, 32) - air) < 1e-12, "pair air limit")
            a = potential(spacing, d, eps, 32)
            b = potential(spacing, d, eps, 64)
            c = potential(spacing, d, eps, 96)
            require(abs(b - c) < 1e-11, "angular expansion")
            yield dict(**quasitem(spacing, d, eps), change_32_to_64=abs(b - a))


def power_checks(spectrum, fem):
    static, de, dd, heat = spectrum.static(RATIO, LOSSY, derivatives=True)
    y, c = response(spectrum.impedance(PROBE, static=static), GAP)
    pr = radiation(PROBE, c)
    ph = (c.conj() @ spectrum.scale(PROBE, 1j * heat) @ c).real / 2

    def admittance(d, eps):
        matrix = spectrum.impedance(PROBE, static=spectrum.static(d, eps))
        return response(matrix, GAP)[0]

    def slope(op):
        return -(c @ spectrum.scale(PROBE, op) @ c)

    def row(model, y, ph, pr, de, fd, fd_tan, dd=None, fd_d=None):
        tan_error = abs(-1j * LOSSY.real * de - fd_tan) / abs(fd_tan)
        require(tan_error < 1e-6, "loss tangent derivative")
        balance = abs((ph + pr) * 2 / y.real - 1)
        require(0 < ph < y.real / 2 and pr > 0, "passive dielectric")
        require(abs(de - fd) / abs(fd) < 1e-6, "permittivity derivative")
        if dd is not None:
            require(abs(dd - fd_d) / abs(fd_d) < 1e-6, "outer radius derivative")
        return dict(
            model=model,
            accepted_mW=y.real * 500,
            radiation_mW=pr * 1000,
            heat_mW=ph * 1000,
            balance_relative=balance,
            dG_deps_mS=de.real * 1e3,
            dB_deps_mS=de.imag * 1e3,
            eps_derivative_relative_error=abs(de - fd) / abs(fd),
            tangent_derivative_relative_error=tan_error,
            dG_d_ratio_mS=None if dd is None else dd.real * 1e3,
            dB_d_ratio_mS=None if dd is None else dd.imag * 1e3,
            ratio_derivative_relative_error=None if dd is None else abs(dd - fd_d) / abs(fd_d),
        )

    checked = row(
        "static",
        y,
        ph,
        pr,
        slope(de),
        difference(lambda e: admittance(RATIO, e), LOSSY),
        difference(lambda t: admittance(RATIO, LOSSY - 1j * LOSSY.real * t), 0.0),
        slope(dd),
        difference(lambda d: admittance(d, LOSSY), RATIO),
    )
    require(checked["balance_relative"] < 1e-10, "spectral power")
    yield checked
    y, de, ph, pr = fem.solve(PROBE, LOSSY)

    # The refined FEM is susceptible to cancellation in tiny perturbations.
    # A fourth-order stencil permits a much larger change in permittivity.
    def fourth_order(step):
        def evaluate(e):
            return fem.solve(PROBE, e)[0]

        return (4 * difference(evaluate, LOSSY, step) - difference(evaluate, LOSSY, 2 * step)) / 3

    fd = fourth_order(0.01)
    fd_tan = -1j * LOSSY.real * fourth_order(-0.01j)
    checked = row("finite", y, ph, pr, de, fd, fd_tan)
    require(checked["balance_relative"] < 1e-3, "Maxwell flux")
    yield checked


def check():
    for test in (kernel_checks, energy_checks, pair_checks):
        list(test())
    list(junction_checks(quick=True))
    small = Spectrum(64, 4096)
    finite = Axisymmetric.build(GAP)
    list(power_checks(small, finite))
    z = small.impedance(PROBE)
    np.testing.assert_array_equal(small.impedance(PROBE, dynamic=(1, EPS)), z)
    np.testing.assert_array_equal(small.impedance(PROBE, static=small.static(1, EPS)), z)
    z0 = small.impedance(PROBE, dynamic=(RATIO, 1))
    np.testing.assert_allclose(z0, z, rtol=1e-10, atol=2e-8)
    z = small.impedance(PROBE, dynamic=(RATIO, EPS))
    z2 = small.impedance(PROBE, dynamic=(RATIO, EPS), height=0.65)
    np.testing.assert_allclose(z, z2, rtol=1e-10, atol=2e-8)
    y, _ = response(z, GAP)
    static = small.static(RATIO, EPS)
    estimate = response(small.impedance(PROBE, static=static), GAP)[0]
    require(abs(y - estimate) < 0.1e-3, "uniform sleeve approximation")
    y_ext = Axisymmetric.build(GAP, extend=True).solve(PROBE, EPS)[0]
    require(abs(y - y_ext) < 0.05e-3, "independent sleeve calculation")


def resonance(model, solve, *, gap=GAP, strip_mm=0, end_mm=0, bare=False):
    lo, hi = (0.45, 0.51) if bare else (0.4, 0.45)
    x = optimize.brentq(lambda r: solve(r).imag, lo, hi, xtol=1e-8)
    return dict(
        model=model,
        drive_mm=gap * 1000,
        feed_stripped_mm=strip_mm,
        stripped_each_tip_mm=end_mm,
        length_over_lambda=x,
        G_mS=solve(x).real * 1000,
    )


def resonances(spectrum, finite):
    static = spectrum.static(RATIO, EPS)

    def modal(**options):
        return lambda r: response(spectrum.impedance(r, **options), GAP)[0]

    yield resonance("bare spectral", modal(), bare=True)
    yield resonance("bare FEM", lambda r: finite.solve(r, 1)[0], bare=True)
    yield resonance("static", modal(static=static))
    yield resonance("dynamic sleeve", modal(dynamic=(RATIO, EPS)))
    for label, fem in (
        ("sleeve FEM", Axisymmetric.build(GAP, degree=3, extend=True)),
        ("finite FEM", finite),
    ):
        yield resonance(label, lambda r: fem.solve(r, EPS)[0])

    for drive, strip, end_mm in (
        (1, False, 0),
        (4, False, 0),
        (2, True, 0),
        (2, False, 2),
        (2, False, 4),
        (2, False, 8),
    ):
        m = Axisymmetric.build(drive / 1000, degree=3, strip=strip, tip_strip=end_mm / 1000)
        yield resonance(
            "finite FEM",
            lambda r: m.solve(r, EPS)[0],
            gap=drive / 1000,
            strip_mm=drive if strip else 0,
            end_mm=end_mm,
        )


def convergence():
    for modes, cutoff in ((64, 8192), (128, 8192), (192, 8192), (192, 16384)):
        m = Spectrum(modes, cutoff)
        for label, options in (
            ("static", dict(static=m.static(RATIO, EPS))),
            ("dynamic sleeve", dict(dynamic=(RATIO, EPS))),
        ):
            y, _ = response(m.impedance(PROBE, **options), GAP)
            yield dict(
                model=label,
                modes=modes,
                cutoff=cutoff,
                degree=None,
                refinement=None,
                pml_scale=None,
                unknowns=modes,
                G_mS=y.real * 1e3,
                B_mS=y.imag * 1e3,
            )
    for degree, scale, pml in ((2, 1, 1), (3, 1, 1), (3, 1.4, 1), (3, 1, 1.5)):
        for extend in (False, True):
            m = Axisymmetric.build(GAP, degree=degree, scale=scale, extend=extend, pml=pml)
            y = m.solve(PROBE, EPS)[0]
            yield dict(
                model="sleeve FEM" if extend else "finite FEM",
                modes=None,
                cutoff=None,
                degree=degree,
                refinement=scale,
                pml_scale=pml,
                unknowns=len(m.port),
                G_mS=y.real * 1e3,
                B_mS=y.imag * 1e3,
            )


def observations(spectrum, finite):
    # Hand-read centres and curve samples on the Fig. 7 crop in README.
    # Off-grid measured G and B are compared separately, without fitting.
    points = {
        "G": ((463, 602), (482, 538), (527, 233), (555, 314), (575, 457), (598, 522)),
        "B": ((470, 451), (493, 404), (528, 524), (538, 668), (552, 765), (575, 799)),
        "G_curve": ((490, 439), (529, 240), (543, 267), (569, 428), (595, 510)),
        "B_curve": ((490, 418), (529, 642), (543, 746), (569, 827), (595, 823)),
    }
    static = spectrum.static(RATIO, EPS)
    for key, values in points.items():
        part = np.real if key[0] == "G" else np.imag
        for x, y in values:
            ratio = 0.1 + (x - 102) * 0.7 / 907
            measured = (665 - y) / 27.4
            modal = response(spectrum.impedance(ratio, static=static), GAP)[0]
            solved = finite.solve(ratio, EPS)[0]
            yield dict(
                source="time domain" if "_" in key else "measurement",
                component=key[0],
                length_over_lambda=round(ratio, 5),
                read_mS=round(measured, 2),
                static_mS=part(modal) * 1e3,
                finite_fem_mS=part(solved) * 1e3,
            )


def write(name, data):
    rows = list(data)
    with (HERE / (name + ".csv")).open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.10g}" if isinstance(v, float) else v for k, v in row.items()})
    print(f"{name} ({len(rows)} rows)", flush=True)


def main():
    parser = argparse.ArgumentParser()
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--check", action="store_true")
    action.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.check:
        check()
        print("Jacket checks passed")
    else:
        write("kernel", kernel_checks())
        write("energy", energy_checks())
        write("transition", junction_checks())
        write("pair", pair_checks())
        write("convergence", convergence())
        spectrum = Spectrum(192, 8192)
        finite = Axisymmetric.build(GAP, degree=3)
        write("power", power_checks(spectrum, finite))
        write("resonance", resonances(spectrum, finite))
        write("jiao", observations(spectrum, finite))


if __name__ == "__main__":
    main()
