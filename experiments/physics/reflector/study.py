"""Power and convergence of the separated line and sheet experiments."""

from argparse import ArgumentParser
import csv
from pathlib import Path

import numpy as np

from ...bends import fields as far, rwg
from . import model


def line_elements(m, currents, order):
    """Independently reconstruct I dl using Gauss points on the actual line intervals."""
    line = m.line
    t, wt = np.polynomial.legendre.leggauss(order)
    half = line.length[:, None] / 2
    s = half * t
    a, b, c = (line.trial @ currents).reshape(-1, 3).T[:, :, None]
    value = a + b * np.sin(m.k * s) + c * (np.cos(m.k * s) - 1)
    tangent = line.tangent[:, None, :]
    point = line.center[:, None, :] + s[..., None] * tangent
    moment = (value * half * wt)[..., None] * tangent
    return point.reshape(-1, 3), moment.reshape(-1, 3)


def radiation(m, x, polar=12, order=6, degree=6):
    """Integrate coherent radiated fields, never using any matrix element for power."""
    theta, phi, w = far.sphere(polar)
    fields = far.field(m.k, line_elements(m, x[: m.nwire], order), theta, phi)
    panel = np.zeros_like(fields)
    if m.sheet is not None:
        outgoing = (m.sheet.inc @ x[m.nwire :]).reshape(-1, 3)
        source = rwg.elements(m.sheet.mesh, outgoing, degree=degree)
        panel = far.field(m.k, source, theta, phi)
    total = fields + panel
    p = np.array([far.norm2(f, w) for f in (fields, panel, total)]) / (2 * rwg.ETA)
    return p, total


def measure(m):
    x = m.solve()
    amp = m.v @ x
    accepted = amp.real / 2
    (pw, ps, rad), pattern = radiation(m, x)
    wl = x[: m.nwire]
    pl = x[m.nwire :]
    work_w = np.vdot(wl, m.line.Z @ wl).real / 2
    work_s = np.vdot(pl, m.Z[m.nwire :, m.nwire :] @ pl).real / 2
    return dict(
        nwire=m.nwire,
        nsheet=len(pl),
        r_ohm=(1 / amp).real,
        x_ohm=(1 / amp).imag,
        accepted_w=accepted,
        air_w=rad,
        error=rad / accepted - 1,
        wire_w=pw,
        sheet_w=ps,
        interference_w=rad - pw - ps,
        wire_error_w=pw - work_w,
        sheet_error_w=ps - work_s,
        mutual_error_w=rad - pw - ps - (accepted - work_w - work_s),
        skew=np.linalg.norm(m.Z - m.Z.T) / np.linalg.norm(m.Z),
        residual=np.linalg.norm(m.Z @ x - m.v) / np.linalg.norm(m.v),
    ), pattern


def strong(m, order, test_on_sheet):
    """Apply minus the full electric field, reversing source and receiver independently."""
    wire = m.line.samples(m.k, order), m.line.trial
    sheet = m.sheet.samples(order), m.sheet.inc
    (s, src), (t, test) = (wire, sheet) if test_on_sheet else (sheet, wire)
    local = np.empty((len(t), 3, src.shape[1]), complex)
    step = max(1, 300000 // (t.shape[1] * src.shape[1]))
    for start in range(0, len(t), step):
        ix = slice(start, start + step)
        points = t[ix, :, :3].reshape(-1, 3)
        e, _ = model._project(m.k, [(s, src)], points, src.shape[1], True, False)
        ef = e.reshape(len(t[ix]), t.shape[1], 3, -1)
        jf = t[ix, :, 3:12].reshape(len(t[ix]), t.shape[1], 3, 3)
        local[ix] = -np.einsum("iqpa,iqab->ipb", jf, ef)
    return test.T @ local.reshape(test.shape[0], -1)


def flux(m, x, radius, polar, order):
    """Outward Poynting flux through a finite sphere centered on the origin."""
    theta, phi, weight = far.sphere(polar)
    normal = np.column_stack(
        [np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)]
    )
    e, h = model.fields(m, radius * normal, order=order)
    E, H = ((op @ x).reshape(-1, 3) for op in (e, h))
    return radius**2 / 2 * (np.sum(normal * np.cross(E, H.conj()).real, axis=1) @ weight)


def relative(delta, ref):
    return np.linalg.norm(delta) / np.linalg.norm(ref)


def checks(m, *, public=False, order=6):
    """Independent cross testing, radiation, real flux and linear solve checks."""
    x = m.solve()
    p, _ = radiation(m, x)
    pa, _ = radiation(m, x, polar=18)
    pq, _ = radiation(m, x, order=4, degree=5)
    z = m.Z[: m.nwire, m.nwire :]
    ze = strong(m, order, test_on_sheet=True).T
    zw = strong(m, order + 1, test_on_sheet=False)
    closed = flux(m, x, radius=1.2 if public else 0.65, polar=14, order=5)
    return dict(
        mutual_vs_sheet_test=relative(z - ze, z),
        mutual_vs_wire_test=relative(z - zw, z),
        strong_reciprocity=relative(ze - zw, z),
        sphere_change=abs(pa[-1] / p[-1] - 1),
        source_change=abs(pq[-1] / p[-1] - 1),
        flux_w=closed,
        flux_vs_far=closed / p[-1] - 1,
    )


def spacing(m, public, order=6):
    """Complex input impedance derivative for rigid motion away from the wires."""
    direction = [0, -1, 0] if public else [-1, 0, 0]
    dz = model.mutual(m.k, m.line, m.sheet, order, motion=direction)
    x = m.solve()
    # Unconjugated reaction. A fixed drive and symmetric matrix need only one solve.
    return 2 * (x[: m.nwire] @ dz @ x[m.nwire :]) / (m.v @ x) ** 2


def impedance(m):
    return 1 / (m.v @ m.solve())


def audit(m, plate, cache):
    public = cache is not None
    result = checks(m, public=public)
    gap = 0.1 if public else 0.15
    derivative = spacing(m, public)
    result.update(
        dR_dgap_ohm_m=derivative.real,
        dX_dgap_ohm_m=derivative.imag,
    )
    for um in (500, 250):
        h = um * 1e-6
        zm, zp = (
            impedance(model.assemble(plate=plate, cache=cache, separation=g))
            for g in (gap - h, gap + h)
        )
        result[f"fd_{um}um_relative"] = abs((zp - zm) / (2 * h * derivative) - 1)

    # A wrong one-way solve gives the sheet incident illumination but deprives
    # the wire of all scattered fields. Keep both objects in the far integral.
    wire = m.bare().solve()
    sheet = np.linalg.solve(m.sheet.Z, -m.Z[m.nwire :, : m.nwire] @ wire)
    p, _ = radiation(m, np.r_[wire, sheet])
    result["one_way_error"] = p[-1] / ((m.line.v @ wire).real / 2) - 1
    return result


def _write(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        for row in rows:
            if any(not np.isfinite(v) for v in row.values()):
                raise ArithmeticError(row)
            w.writerow({k: format(v, ".12g") for k, v in row.items()})


def study(out, cache):
    public = cache is not None
    name = "public" if public else "dipole"
    out.mkdir(parents=True, exist_ok=True)
    cases = [
        (1, 0, {}),
        (1, 8, {}),
        (1, 12, {}),
        (1, 16, {"graded": False}),
        (1, 16, {"flip": True}),
        (1, 16, {}),
        (2, 0, {}),
        (2, 16, {}),
    ]
    if not public:
        cases += [(4, 0, {}), (4, 16, {})]
    cases += [(1, 20, {}), (1, 24, {})]
    data = []
    for subdivisions, plate, opts in cases:
        m = model.assemble(subdivisions=subdivisions, plate=plate, cache=cache, **opts)
        metrics, pattern = measure(m)
        settings = dict(
            subdivisions=subdivisions,
            cells=plate,
            graded=int(opts.get("graded", True)),
            flip=int(opts.get("flip", False)),
        )
        data.append(({**settings, **metrics}, pattern))
        print(name, settings, metrics["r_ohm"], metrics["x_ohm"], metrics["error"], flush=True)
        if plate == 16 and subdivisions == 1 and not opts:
            _write(out / f"{name}-audit.csv", [{**settings, **audit(m, plate, cache)}])
    rows = []
    for values, pattern in data:
        ref = data[-1][1] if values["cells"] else data[0][1]
        rows.append({**values, **far.compare_patterns(pattern, ref)})
    _write(out / f"{name}.csv", rows)


def reversed_normals(m):
    """Reverse every triangle without changing the boundary or diagonal split."""
    s = m.sheet.mesh
    mesh = model.facets.Mesh(s.points, s.triangles[:, [0, 2, 1]], s.drive, s.hz)
    k, inc, z, _ = rwg.equation(mesh, order=12, degree=6, threads=1)
    sheet = model.Sheet(mesh, inc, z)
    c = model.mutual(k, m.line, sheet, 6)
    return model.Metal(m.line, sheet, np.block([[m.line.Z, c], [c.T, z]]), m.v, k)


def check():
    """A small cache-free regression on the joint dipole fixture."""
    m = model.assemble()
    metrics, pattern = measure(m)
    with np.testing.assert_raises_regex(ValueError, "one output column"):
        model._project(m.k, model._sources(m, 2), [[0, 0, 2]], m.nwire, True, False)
    flipped = reversed_normals(m)
    np.testing.assert_allclose(impedance(flipped), impedance(m), rtol=1e-9)
    if relative(measure(flipped)[1] - pattern, pattern) > 1e-9:
        raise ArithmeticError("reversing the same sheet changed the radiated field")
    a = audit(m, 8, None)
    np.testing.assert_allclose(impedance(m.bare()), 85.00020920 + 49.34623588j, rtol=1e-8)
    np.testing.assert_allclose(impedance(m), 39.57531276 + 91.98421517j, rtol=1e-8)
    for key in ("skew", "residual", "sheet_error_w", "mutual_error_w"):
        if abs(metrics[key]) > 1e-10:
            raise ArithmeticError((key, metrics[key]))
    if abs(metrics["error"]) > 3e-5 or abs(a["one_way_error"]) < 0.1:
        raise ArithmeticError("unexpected power or weak negative control")
    for key in (
        "mutual_vs_sheet_test",
        "mutual_vs_wire_test",
        "strong_reciprocity",
        "sphere_change",
        "source_change",
        "flux_vs_far",
    ):
        if abs(a[key]) > 1e-6:
            raise ArithmeticError((key, a[key]))
    if a["fd_250um_relative"] > min(1e-5, 0.3 * a["fd_500um_relative"]):
        raise ArithmeticError("spacing derivative did not converge")
    print("Mixed line and sheet checks passed.")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    action = p.add_mutually_exclusive_group(required=True)
    action.add_argument("--check", action="store_true", help="small cache-free checks")
    action.add_argument("--write", type=Path, help="write convergence and independent checks here")
    p.add_argument("--cache", type=Path, help="select the registered public reflector instead")
    args = p.parse_args()
    if args.check:
        check()
    else:
        study(args.write, args.cache)
