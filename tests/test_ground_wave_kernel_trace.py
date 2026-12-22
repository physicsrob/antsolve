"""Optional native RP 1 branch, current and complex-field checks."""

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
from antsolve.kernels import Geometry, NEC2
from antsolve.kernels.ground_wave import field
from antsolve.pattern import phase_deg
from tests.test_ground_wave_kernel import MEDIA, SLOPE, solution
from tests.test_incident_kernel_trace import run
from tests.test_mixed_combinations_reference import _card

_INSERTIONS = {
    (4037, 4414): (
        "WRITE(89,'(I6,ES26.17E3)') N,WLAM",
        "WRITE(89,'(14ES26.17E3)') (X(IIO),Y(IIO),Z(IIO),",
        "&CAB(IIO),SAB(IIO),SALP(IIO),SI(IIO),BI(IIO),AIR(IIO),",
        "&AII(IIO),BIR(IIO),BII(IIO),CIR(IIO),CII(IIO),IIO=1,N)",
    ),
    (4049, 4426): ("WRITE(89,'(A)') 'space'",),
    (4059, 4436): ("WRITE(89,'(A)') 'norton'",),
    (6602, 7236): ("WRITE(89,'(9ES26.17E3)') RFLD,PHA,THET,ETH,EPH,ERD",),
}

_PUBLIC = {"test299": 1, "guide03": 10}
_GUIDE_SHA = {
    "fixed": "1b3dfaa9f5dc170179d8ff7a299eddb578a8add95d8f008da10c72ac1fce2f39",
    "free": "76f1fb9535ffc50e7c6f4c7279089e191b1f5432bc1ccf890ddd24b09cdd4de2",
}
_CONTROLS_SHA = "b8355c5c46ec25f4598f5b4534745dcd1506f990ba7d88d991a21072f5e75e8c"


def synthetic(name):
    ground, eps, sigma = MEDIA[name]
    lines = [
        f"CE RP 1 sloping dipole {name}",
        _card("GW", (1, SLOPE.n), *SLOPE.a, *SLOPE.b, SLOPE.radius),
        _card("GE", (int(ground != -1), 0)),
        _card("FR", (0, 1, 0, 0), 149.9),
        _card("EX", (0, 1, 5, 0), 1.0),
    ]
    if ground != -1:
        lines.append(_card("GN", (ground, 0, 0, 0), *((eps, sigma) if ground != 1 else ())))
    for nz, np, z, phi, dz, dp, rho in (
        (3, 2, 0, 15, 0.5, 70, 3),
        (2, 2, 0, 25, 4, 96, 1200),
        (1, 1, 1.5, 0, 0, 0, 0.25),
        (2, 1, 0, 33, 2, 0, 200000),
        (1, 1, 1.1, 72, 0, 0, 200010),
    ):
        lines.append(
            _card("RP", (1, nz, np, 0)) + "".join(f"{a:10.2f}" for a in (z, phi, dz, dp, rho))
        )
    return ("\n".join([*lines, "EN"]) + "\n").encode("ascii")


def guide(data):
    # Third job only, ending just after the one ground-wave request.
    lines = data.split(b"NX\n")[2].splitlines()
    end = [i for i, line in enumerate(lines) if line.startswith(b"RP")][-1]
    return b"\n".join(lines[: end + 1] + [b"EN"]) + b"\n"


def decks(study, profile):
    for f in fixtures("public", profile, ("test299", "guide01-04")):
        data, _ = f.load(study)
        if f.model == "public/test299":
            yield "test299", data, f.listing_sha256
        else:
            data = guide(data)
            if sha(data) != _GUIDE_SHA[profile]:
                raise driver.Guarded("unexpected guide 3 extraction")
            yield "guide03", data, None
    controls = {name: synthetic(name) for name in MEDIA}
    if sha(b"".join(controls.values())) != _CONTROLS_SHA:
        raise driver.Guarded("unexpected RP 1 controls")
    for name, data in controls.items():
        fixed = corpus.fingerprint(fixed_records(data))
        if max(map(len, data.splitlines())) > 79 or fixed != corpus.fingerprint(
            corpus.records(data)
        ):
            raise driver.Guarded("RP 1 dialect disagreement")
        yield name, data, None


def compare(case, stream, listing):
    plan, geom, abc = solution(case)
    records, branches = [], []
    first = None
    for line in stream:
        count, wavelength = line.split()
        if int(count) != plan.n:
            raise ValueError("wrong native segment count")
        wire = torch.tensor(
            [list(map(float, next(stream).split())) for _ in range(plan.n)], dtype=torch.float64
        )
        if first is None:
            first = wire
            wave = wire.new_tensor(float(wavelength))
            native_g = Geometry(wire[:, :3], wire[:, 3:6], wire[:, 6], wire[:, 7], wave)
            native_abc = (torch.view_as_complex(wire[:, 8:].reshape(plan.n, 3, 2)) * wave).unbind(1)
        elif not torch.equal(first, wire) or wave.item() != float(wavelength):
            raise ValueError("unexpected change in native currents or geometry")
        branches.append(next(stream).strip())
        records.append(list(map(float, next(stream).split())))
    if len(records) != _PUBLIC.get(case, 14):
        raise ValueError(f"wrong field count for {case}")
    data = torch.tensor(records, dtype=torch.float64)
    expected = torch.complex(data[:, 3::2], data[:, 4::2])
    coords = data[:, :3].unbind(1)
    isolated = torch.stack(field(plan, native_g, native_abc, *coords), dim=1)
    solved = torch.stack(field(plan, geom, abc, *coords), dim=1)
    # Compare all nine printed tokens with the ordinary executable. The
    # rows appear in request order and are interleaved with other reports.
    lines = iter(listing.splitlines())
    for (rho, phi, z), vector in zip(data[:, :3], solved.numpy(), strict=True):
        tokens = [f"{rho:.2f}", f"{phi/NEC2.radians_per_degree:.2f}", f"{z:.2f}"]
        for component in vector:
            tokens.extend((f"{abs(component):.4E}", f"{phase_deg(component):.2f}"))
        if not any(line.split() == tokens for line in lines):
            raise AssertionError(f"missing ordinary RP 1 row for {case}: {tokens}")

    def relative(value):
        return torch.linalg.vector_norm(value - expected, dim=1) / torch.linalg.vector_norm(
            expected, dim=1
        )

    for branch, coord, ref, isolated_rel, solved_rel in zip(
        branches, data[:, :3], expected, relative(isolated), relative(solved), strict=True
    ):
        if branch not in ("space", "norton") or (branch == "space") != (ref[2] == 0):
            raise ValueError("unexpected GFLD branch")
        # At the horizon, the weak-soil space wave nearly cancels. The
        # test299 end-to-end comparison includes the 299-segment solve.
        horizon = case == "weak" and coord[2] == 0
        if not isolated_rel < (2e-6 if horizon else 1e-10):
            raise AssertionError(f"{case} isolated field error {isolated_rel}")
        if not solved_rel < (2e-6 if horizon or case == "test299" else 1e-10):
            raise AssertionError(f"{case} solved field error {solved_rel}")
        yield dict(
            case=case,
            branch=branch,
            rho_m=float(coord[0]),
            phi_rad=float(coord[1]),
            z_m=float(coord[2]),
            et=complex(ref[0]),
            ep=complex(ref[1]),
            er=complex(ref[2]),
            isolated_rel=float(isolated_rel),
            solved_rel=float(solved_rel),
        )


def measure(build, root):
    for i, profile in enumerate(("fixed", "free")):
        ordinary = build / ("printed" if i == 0 else "reference")
        solver, generator = ("nec", "somnec") if i == 0 else ("nec2dx", "somnec2d")
        pins = json.loads((printed.PIN if i == 0 else dx.PIN).read_text())["executables"]
        for binary in (solver, generator):
            if digest(ordinary / binary) != pins[binary]["sha256"]:
                raise ValueError(f"unrecognized {binary}")
        trace = root / profile
        after = {pair[i]: lines for pair, lines in _INSERTIONS.items()}
        if i == 0:
            printed.compile_trace(
                ordinary, build / "reference", trace, after=after, programs=("nec",)
            )
        else:
            with patch.object(dx, "AFTER", after):
                dx.compile_trace(ordinary, trace)
        for case, data, pin in decks(build / "recovered-run", profile):
            grid = ordinary / generator if case == "sommerfeld" else None
            original_dir = trace / (case + "-original")
            original = run(ordinary / solver, original_dir, data, grid)
            listing = (original_dir / ("nec.stdout" if i == 0 else "case.out")).read_text("ascii")
            work = trace / case
            if (pin and pin != original) or run(trace / solver, work, data, grid) != original:
                raise ValueError(f"unexpected native listing for {case}")
            with (work / "fort.89").open(encoding="ascii") as stream:
                for row in compare(case, stream, listing):
                    yield dict(profile=profile, **row)


class NativeGroundWaveTests(unittest.TestCase):
    @unittest.skipUnless(os.environ.get("ANTSOLVE_NATIVE"), "requires native builds and a replay")
    def test_unrounded_and_printed_fields(self):
        with TemporaryDirectory() as folder:
            rows = list(measure(Path(os.environ["ANTSOLVE_NATIVE"]).resolve(), Path(folder)))
        for profile in ("fixed", "free"):
            subset = [r for r in rows if r["profile"] == profile]
            self.assertEqual(len(subset), 95)
            self.assertEqual(sum(r["branch"] == "norton" for r in subset), 46)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        rows = list(measure(Path(sys.argv[1]).resolve(), Path(folder)))
        writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
