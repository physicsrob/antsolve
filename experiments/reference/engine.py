"""Reference calls with no global PyNEC import so instrumentation stays optional."""

import time

import numpy as np


def prepare(api, model):
    c = api.nec_context()
    g = c.get_geometry()
    for w in model.wires:
        g.wire(w.tag, w.n, *w.a, *w.b, w.radius, 1, 1)
    c.geometry_complete(int(model.ground != -1))
    if model.ek:
        c.set_extended_thin_wire_kernel(True)
    for load in model.loads:
        c.ld_card(*load)
    if model.ground != -1:
        c.gn_card(model.ground, 0, *(model.soil if model.ground != 1 else (0, 0)), 0, 0, 0, 0)
    c.fr_card(0, 1, model.f, 0)
    for tag, i, v in model.sources:
        c.ex_card(0, tag, i, 0, v.real, v.imag, 0, 0, 0, 0)
    return c


def run(api, model, pattern=True, step=3, az_step=6):
    t0 = time.perf_counter()
    c = prepare(api, model)
    t1 = time.perf_counter()
    if pattern:
        nt = (180 if model.ground == -1 else 90) // step + 1
        np_ = 360 // az_step
        c.rp_card(0, nt, np_, 0, 0, 0, 0, 0.0, 0.0, step, az_step, 0.0, 0.0)
    else:
        c.xq_card(0)
    t2 = time.perf_counter()
    port = c.get_input_parameters(0)
    out = {
        "impedance": port.get_impedance().copy(),
        "input_power": port.get_power().copy(),
        "currents": c.get_structure_currents(0).get_current().copy(),
    }
    if pattern:
        pat = c.get_radiation_pattern(0)
        gain = pat.get_gain().copy()
        theta = np.deg2rad(np.arange(nt) * step)
        out.update(
            gain=gain,
            etheta=pat.get_e_theta().copy().reshape(np_, nt).T,
            ephi=pat.get_e_phi().copy().reshape(np_, nt).T,
            sky_fraction=np.trapezoid(np.mean(10 ** (gain / 10), axis=1) * np.sin(theta), theta)
            / 2,
        )
    return out, dict(prepare=t1 - t0, execute=t2 - t1, extract=time.perf_counter() - t2)


def center_currents(arr):
    source, unknown, a, b, c = arr["basis"].T
    out = np.zeros_like(arr["coeff"])
    np.add.at(out, source.astype(int) - 1, (a + c) * arr["coeff"][unknown.astype(int) - 1])
    return out * arr["wavelength"]


def normrel(a, b):
    return float(np.linalg.norm(a - b) / max(np.linalg.norm(b), 1.0e-30))
