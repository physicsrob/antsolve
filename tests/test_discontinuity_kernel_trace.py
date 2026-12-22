"""Optional EX 5 traces from the two pinned native NEC builds."""

import csv
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import torch

from compatibility.acceptance.inventory import fixtures
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.intermediates import capture as dx
from compatibility.lineage.cards import fixed_records
from compatibility.models import corpus
from compatibility.trace_1981 import capture as printed
from antsolve.kernels.discontinuity import excitation, solve
from tests.test_discontinuity_kernel import controls, guide, prepare
from tests.test_incident_kernel_trace import run
from tests.test_mixed_combinations_reference import _card

_ABC = (
    "WRITE(89,'(6ES26.17E3)') (AIR(IIO),AII(IIO),BIR(IIO),",
    "&BII(IIO),CIR(IIO),CII(IIO),IIO=1,N)",
)
_INSERTIONS = {
    (6433, 7057): ("WRITE(89,'(3I6,3ES26.17E3)') N,IS,JSNO,WLAM,V",),
    (583, 711): ("WRITE(89,'(2ES26.17E3)') (CUR(IIO),IIO=1,N)",),
    (5855, 6430): ("WRITE(89,'(2ES26.17E3)') (EINC(IIO),IIO=1,N)",),
    (1036, 1197): _ABC,
    (1056, 1217): _ABC,
    (5897, 6472): ("WRITE(89,'(5ES26.17E3)') CUX,ZPED,PWR",),
}

_GUIDE_SHA = {
    "fixed": "c7af738d4bdaede8bc5f2625b1329b6bb977afb9fe64b7beca6bcc9f9af9f9dc",
    "free": "bd181dfdf9f1b5560add81e697e2f31ff83ef1ec39c5be39a1f7541ebf7d6577",
}
_CONTROLS_SHA = "3dc09706e9d3d9b06cf8068c8ce8326aa5c50ec066025003140ab5c330d10a3b"


def synthetic(name, model):
    (wire,) = model.wires
    ((tag, index, v),) = model.sources
    lines = [
        f"CE EX 5 inclined dipole {name}",
        _card("GW", (wire.tag, wire.n), *wire.a, *wire.b, wire.radius),
        "GE",
        _card("FR", (0, 1, 0, 0), model.f),
    ]
    for kind, t, i, j, sigma, _, _ in model.loads:
        lines.append(_card("LD", (kind, t, i, j)) + f"{sigma:10.3E}")
    lines.extend([_card("EX", (5, tag, index, 0), v.real, v.imag), "XQ", "EN"])
    return ("\n".join(lines) + "\n").encode("ascii")


def decks(study, profile):
    (f,) = fixtures("public", profile, ("guide01-04",))
    data, _ = f.load(study)
    data = data.split(b"NX\n")[1] + b"EN\n"
    if sha(data) != _GUIDE_SHA[profile]:
        raise driver.Guarded("unexpected guide 2 extraction")
    yield "guide02", data, [guide(200), guide(250), guide(300), guide(300, True)]
    models = controls()
    extra = {name: synthetic(name, m) for name, m in models.items()}
    if sha(b"".join(extra.values())) != _CONTROLS_SHA:
        raise driver.Guarded("unexpected EX 5 controls")
    for name, data in extra.items():
        if max(map(len, data.splitlines())) > 79 or corpus.fingerprint(
            fixed_records(data)
        ) != corpus.fingerprint(corpus.records(data)):
            raise driver.Guarded("EX 5 dialect disagreement")
        yield name, data, [models[name]]


def vector(stream, n, width=1):
    data = torch.tensor(
        [list(map(float, next(stream).split())) for _ in range(n)], dtype=torch.float64
    )
    return torch.view_as_complex(data.reshape(n, width, 2)).squeeze(-1)


def relative(value, ref):
    return float(torch.linalg.vector_norm(value - ref) / torch.linalg.vector_norm(ref))


def compare(model, stream, listing):
    n, j, count, wave, vr, vi = next(stream).split()
    n, j = int(n), int(j)
    wave, v = float(wave), complex(float(vr), float(vi))
    tag, index, voltage = model.sources[0]
    if (n, j, int(count), v) != (model.n, index, 2, voltage):
        raise ValueError("unexpected native EX 5 geometry or drive")
    native_rhs = vector(stream, n)
    native_coeff = vector(stream, n)
    before = vector(stream, n, 3) * wave
    after = vector(stream, n, 3) * wave
    ir, ii, zr, zi, power = map(float, next(stream).split())
    native_port = complex(ir, ii)
    native_z = complex(zr, zi)

    plan, g, basis, factors = prepare(model)
    rhs, correction = excitation(plan, g)
    coeff = torch.linalg.lu_solve(*factors, rhs[:, None])[:, 0]
    abc, source = solve(plan, g, basis, factors)
    center = abc[0] + abc[2]
    native_center = after[:, 0] + after[:, 2]
    port = complex(source[0])
    impedance = v / port
    admittance = port / v
    accepted = 0.5 * (v * port.conjugate()).real
    fields = [x for z in (v, port, impedance, admittance) for x in (z.real, z.imag)]
    row = f" {tag:5d} *{index:4d}" + "".join(f"{x:12.5E}" for x in [*fields, accepted])
    if not any(line == row for line in listing):
        raise AssertionError(f"missing starred port {row}")
    return dict(
        frequency_mhz=model.f,
        loaded=bool(model.loads),
        source=j,
        current=native_port,
        impedance=native_z,
        center=complex(native_center[j - 1]),
        rhs_rel=relative(rhs, native_rhs),
        coeff_rel=relative(coeff, native_coeff),
        correction_rel=relative(torch.stack(correction, 1), after - before),
        abc_rel=relative(torch.stack(abc, 1), after),
        center_rel=relative(center, native_center),
        port_rel=abs(port - native_port) / abs(native_port),
        z_rel=abs(impedance - native_z) / abs(native_z),
        power_rel=abs(accepted - power) / abs(power),
    )


def measure(build, root):
    for i, profile in enumerate(("fixed", "free")):
        ordinary = build / ("printed" if i == 0 else "reference")
        solver = "nec" if i == 0 else "nec2dx"
        pins = json.loads((printed.PIN if i == 0 else dx.PIN).read_text())["executables"]
        if digest(ordinary / solver) != pins[solver]["sha256"]:
            raise ValueError(f"unrecognized {solver}")
        trace = root / profile
        after = {pair[i]: lines for pair, lines in _INSERTIONS.items()}
        if i == 0:
            printed.compile_trace(
                ordinary, build / "reference", trace, after=after, programs=("nec",)
            )
        else:
            with patch.object(dx, "AFTER", after):
                dx.compile_trace(ordinary, trace)
        for case, data, models in decks(build / "recovered-run", profile):
            original = trace / (case + "-original")
            pin = run(ordinary / solver, original, data, None)
            listing = iter(
                (original / ("nec.stdout" if i == 0 else "case.out"))
                .read_text("ascii")
                .splitlines()
            )
            work = trace / case
            if run(trace / solver, work, data, None) != pin:
                raise ValueError(f"trace altered the listing for {case}")
            with (work / "fort.89").open(encoding="ascii") as stream:
                for model in models:
                    row = compare(model, stream, listing)
                    for key, value in row.items():
                        if key.endswith("_rel"):
                            # The electrically short dipole has a strongly
                            # reactive feed. Its real power is tiny.
                            limit = 1e-6 if case == "short" and key == "power_rel" else 1e-9
                            if not value < limit:
                                raise AssertionError(f"{case} {key} = {value}")
                    yield dict(profile=profile, case=case, **row)
                if next(stream, None) is not None:
                    raise ValueError(f"unexpected record for {case}")


class NativeDiscontinuityTests(unittest.TestCase):
    @unittest.skipUnless(os.environ.get("ANTSOLVE_NATIVE"), "requires native builds and a replay")
    def test_unrounded_corrections_and_starred_ports(self):
        with TemporaryDirectory() as folder:
            rows = list(measure(Path(os.environ["ANTSOLVE_NATIVE"]).resolve(), Path(folder)))
        for profile in ("fixed", "free"):
            subset = [r for r in rows if r["profile"] == profile]
            self.assertEqual(len(subset), 8)
            self.assertEqual(sum(r["loaded"] for r in subset), 2)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        rows = list(measure(Path(sys.argv[1]).resolve(), Path(folder)))
        writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
