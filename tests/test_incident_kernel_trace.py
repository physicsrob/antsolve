"""Optional plane-wave checks using the native geometry, matrix and CABC basis."""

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
from compatibility.fortran.pilot import listing_hash
from compatibility.intermediates import capture as dx
from compatibility.trace_1981 import capture as printed
from antsolve.kernels import Geometry, mixed
from antsolve.kernels.incident import PlaneWave, plane_rhs
from tests.test_mixed_combinations_reference import _card, _grid, preflight

# Append diagnostics after the specified lines of the pinned NEC and NEC2DX
# sources. All records use one sequential stream in solve order. CMSET stores
# the transpose, including when the first Delaware cube spans disk blocks.
_BLOCK = (
    "WRITE(89,'(2ES26.17E3)') ((CM(IIO,JIO),IIO=1,NROW),",
    "&JIO=1,IT)",
)
_INSERTIONS = {
    (1373, 1551): ("WRITE(89,'(A,2I6)') 'M',N,M",),
    (1414, 1592): ("IF(M.EQ.0)" + _BLOCK[0], _BLOCK[1]),
    (1426, 1604): _BLOCK,
    (582, 710): (
        "WRITE(89,'(A,I6,4ES26.17E3)') 'W',IXTYP,XPR1,XPR2,XPR3,XPR6",
        "WRITE(89,'(2I6,3ES26.17E3)') KSYMP,IPERF,WLAM,EPSR,SIG",
    ),
    (2904, 3193): (
        "IF(N.GT.0)WRITE(89,'(8ES26.17E3)') (X(IIO),Y(IIO),Z(IIO),",
        "&CAB(IIO),SAB(IIO),SALP(IIO),SI(IIO),BI(IIO),IIO=1,N)",
        "IF(M.GT.0)WRITE(89,'(11ES26.17E3)') (X(IIO),Y(IIO),Z(IIO),",
        "&T1X(IIO),T1Y(IIO),T1Z(IIO),T2X(IIO),T2Y(IIO),T2Z(IIO),",
        "&SALP(IIO),BI(IIO),IIO=LD,LD-M+1,-1)",
    ),
    (583, 711): ("WRITE(89,'(2ES26.17E3)') (CUR(IIO),IIO=1,N+2*M)",),
    (5855, 6430): ("WRITE(89,'(2ES26.17E3)') (EINC(IIO),IIO=1,N+2*M)",),
    (1028, 1189): (
        "WRITE(89,'(I6,30(I6,ES26.17E3))') JSNO,",
        "&(JCO(IIO),AX(IIO)+CX(IIO),IIO=1,JSNO)",
    ),
    (612, 740): (
        "IF(N.GT.0)WRITE(89,'(2ES26.17E3)') (CUR(IIO)*WLAM,IIO=1,N)",
        "IF(M.GT.0)WRITE(89,'(2ES26.17E3)') (CUR(IIO),IIO=N+1,N+3*M)",
    ),
}
_PUBLIC = {"guide07-08": 6, "udel-patch01": 1, "udel-patch02": 3, "udel-patch03": 1}
_MIXED_SHA = "1a23e332ca91e67b2b408e8bb156b6ea6acf5dc963b43346c1b0c0e7c576786f"


def decks(study, profile):
    for f in fixtures("public", profile, _PUBLIC):
        data, _ = f.load(study)
        yield f.model.split("/")[1], data, f.listing_sha256
    source = preflight()
    controls = {}
    for medium in ("free", "perfect", "soil", "sommerfeld"):
        original = source[medium].splitlines()
        for kind in (1, 2, 3):
            ex = _card("EX", (kind, 1, 1, 0), 32, 70, 17, 0, 0, 0.45).encode("ascii")
            records = [ex if line.startswith(b"EX") else line for line in original]
            controls[f"{medium}_ex{kind}"] = b"\n".join(records) + b"\n"
    if sha(b"".join(controls.values())) != _MIXED_SHA:
        raise driver.Guarded("unexpected plane-wave controls")
    for name, data in controls.items():
        yield name, data, None


def run(binary, directory, deck, generator):
    directory.mkdir()
    fixed = binary.name == "nec"
    if generator:
        _grid(generator, directory)
    (directory / "case.nec").write_bytes(deck)
    driver.invoke(binary, deck if fixed else driver.INPUT, directory)
    text = (directory / ("nec.stdout" if fixed else "case.out")).read_text("ascii")
    if (directory / (binary.name + ".stderr")).read_bytes() or " RUN TIME =" not in text:
        raise ValueError(f"failed native solve in {directory}")
    return listing_hash(text)


def _values(stream, count, width):
    rows = [list(map(float, next(stream).split())) for _ in range(count)]
    return torch.tensor(rows, dtype=torch.float64).reshape(count, width)


def _complex(stream, count):
    return torch.view_as_complex(_values(stream, count, 2))


def _relative(a, b):
    if not b.numel():
        return None
    return float(torch.linalg.vector_norm(a - b) / torch.linalg.vector_norm(b))


def compare(stream):
    matrix = None
    for record in stream:
        tag, *fields = record.split()
        if tag == "M":
            n, m = map(int, fields)
            size = n + 2 * m
            matrix = _complex(stream, size * size).reshape(size, size)
            continue
        if tag != "W" or matrix is None:
            raise ValueError(f"unexpected record {tag}")
        wave = PlaneWave(int(fields[0]), *map(float, fields[1:]))
        ksymp, iperf, wavelength, eps, sigma = _values(stream, 1, 5)[0]
        ground = -1 if ksymp == 1 else int(iperf)
        wire = _values(stream, n, 8)
        g = Geometry(wire[:, :3], wire[:, 3:6], wire[:, 6], wire[:, 7], wavelength)
        p = None
        if m:
            face = _values(stream, m, 11)
            t = face[:, 3:9].reshape(m, 2, 3)
            tests = -face[:, 9, None, None] * t.flip(1)
            p = mixed.PatchGeometry(face[:, :3], t, face[:, 10], tests)
        native_rhs = _complex(stream, size)
        native_x = _complex(stream, size)
        rhs = plane_rhs(wave, g, p, ground, (float(eps), float(sigma)))
        x = torch.linalg.solve(matrix, rhs)
        # CABC applies the recorded TBF coefficients A+C to get wire
        # center current. The patch output contains Cartesian triples.
        current = x.new_zeros(n)
        for i in range(n):
            count, *terms = next(stream).split()
            if len(terms) != 2 * int(count):
                raise ValueError("wrong basis width")
            for j, weight in zip(terms[::2], terms[1::2], strict=True):
                current[int(j) - 1] += x[i] * float(weight)
        native_current = _complex(stream, n)
        native_surface = _complex(stream, 3 * m).reshape(m, 3)
        yield dict(
            ex=wave.kind,
            theta=wave.theta,
            phi=wave.phi,
            eta=wave.eta,
            ratio=wave.axial_ratio,
            ground=ground,
            n=n,
            m=m,
            wire_rhs_rel=_relative(rhs[:n], native_rhs[:n]),
            patch_rhs_rel=_relative(rhs[n:], native_rhs[n:]),
            x_rel=_relative(x, native_x),
            wire_rel=_relative(current * wavelength, native_current),
            patch_rel=_relative(p.currents(x[n:]), native_surface) if m else None,
            reference_residual=_relative(matrix @ native_x, native_rhs),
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
            grid = ordinary / generator if case.startswith("sommerfeld") else None
            if pin is None:
                pin = run(ordinary / solver, trace / (case + "-original"), data, grid)
            work = trace / case
            if run(trace / solver, work, data, grid) != pin:
                raise ValueError(f"trace altered the listing for {case}")
            with (work / "fort.89").open(encoding="ascii") as stream:
                rows = list(compare(stream))
            if len(rows) != _PUBLIC.get(case, 1):
                raise ValueError(f"unexpected incidence count for {case}")
            for row in rows:
                for key, value in row.items():
                    if key.endswith(("_rel", "_residual")) and value is not None:
                        if not value < 1e-10:
                            raise AssertionError(f"{profile} {case} {key} = {value}")
                yield dict(profile=profile, case=case, **row)


class NativeIncidentTests(unittest.TestCase):
    @unittest.skipUnless(os.environ.get("ANTSOLVE_NATIVE"), "requires native builds and a replay")
    def test_excitation_and_unrounded_currents(self):
        with TemporaryDirectory() as folder:
            rows = list(measure(Path(os.environ["ANTSOLVE_NATIVE"]).resolve(), Path(folder)))
        for profile in ("fixed", "free"):
            subset = [r for r in rows if r["profile"] == profile]
            self.assertEqual(len(subset), 23)
            self.assertEqual(sum(r["n"] for r in subset), 286)
            self.assertEqual(sum(r["m"] for r in subset), 167)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        rows = list(measure(Path(sys.argv[1]).resolve(), Path(folder)))
        writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
