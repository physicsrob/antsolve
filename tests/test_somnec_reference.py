"""Optional replay of both GNU table generators and the recovered 1981 INTRP."""

import argparse
import csv
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile

import numpy as np
import torch

from compatibility.fortran.build import digest
from compatibility.fortran.driver import DX, Ground, invoke
from compatibility.printed.build import HOST_FLAGS, compiler_path
from antsolve.kernels.somnec import generate, interpolate, read_grid

_COMPAT = Path(__file__).resolve().parents[1] / "compatibility"

# Read the generated table in its original COMMON layout. Print each query
# coordinate and the four raw complex interpolated values at full precision.
_QUERY = """      PROGRAM QUERY
      COMPLEX F1,F2,F3,F4,AR1,AR2,AR3,EPSCF
      COMMON /GGRID/ AR1(11,10,4),AR2(17,5,4),AR3(9,8,4),EPSCF,DXA(3),DY
     1A(3),XSA(3),YSA(3),NXA(3),NYA(3)
      READ (21) AR1,AR2,AR3,EPSCF,DXA,DYA,XSA,YSA,NXA,NYA
   1  READ (5,*,END=2) X,Y
      CALL INTRP (X,Y,F1,F2,F3,F4)
      WRITE (6,'(10(ES26.17E3,1X))') X,Y,F1,F2,F3,F4
      GO TO 1
   2  END
"""


def build_query(build, work):
    fixed = json.loads((_COMPAT / "printed/build.json").read_text())
    free = json.loads((_COMPAT / "fortran/build.json").read_text())
    source = build / "printed/nec.f"
    for path, key in (
        (source, fixed["executables"]["nec"]["source_sha256"]),
        (build / "printed/somnec", fixed["executables"]["somnec"]["sha256"]),
        (build / "reference/somnec2d", free["executables"]["somnec2d"]["sha256"]),
    ):
        if digest(path) != key:
            raise ValueError(f"unrecognized reference file {path}")
    compiler, extra = compiler_path(build / "reference", None, False, None, None, False)
    if digest(compiler) != fixed["compiler_sha256"] or HOST_FLAGS + extra != fixed["flags"]:
        raise ValueError("expected the pinned GNU compiler and flags")
    text = source.read_text(encoding="ascii")
    start = text.index("      SUBROUTINE INTRP")
    end = text.index("      SUBROUTINE INTX", start)
    (work / "query.f").write_text(_QUERY + text[start:end], encoding="ascii")
    subprocess.run(
        [compiler, *fixed["flags"], "query.f", "-o", "query"],
        cwd=work,
        check=True,
        timeout=60,
    )


def media(extra):
    yield "typical", (13.0, 0.005, 7.15)
    yield "dry", (4.0, 0.001, 10.0)
    yield "lossless", (5.0, 0.0, 300.0)
    yield "negative", (7.0, -3.0, 0.0)
    yield "sea", (80.0, 4.0, 14.15)
    yield "unity", (1.0, 0.0, 100.0)
    yield "low", (2.0, 0.0001, 100.0)
    yield "wet", (22.0, 0.03, 21.3)
    yield "very_wet", (44.0, 0.2, 1.8)
    rng = random.Random(555)
    for i in range(extra):
        eps = round(rng.uniform(1, 82), 2)
        sigma = 0.0 if i % 4 == 0 else round(10 ** rng.uniform(-4, 0.7), 6)
        mhz = round(10 ** rng.uniform(-0.7, 3.5), 3)
        yield f"sample_{i:02d}", (eps, sigma, mhz)


def queries():
    points = [
        (0, 0),
        (0.052, 0.43),
        (0.178, 1.49),
        (0.23, 0.21),
        (0.93, 0.314),
        (0.321, 1.55),
        (0.984, 0.9),
        (0.2, 0.61),
        (0.5, 0.3490658504),
        (0.33, 0.2),
        (0.66, 0.2),
        (0.5, 0.2),
    ]
    rng = random.Random(123)
    points.extend((rng.random(), rng.random() * 1.5708) for _ in range(1000))
    return points


def measure(build, work, args):
    fixed = "".join(f"{x:>10}" for x in args) + "    0\n"
    if len(fixed) != 36:
        raise ValueError("ground parameters do not fit the 1981 input fields")
    invoke(build / "printed/somnec", fixed.encode("ascii"), work)
    invoke(build / "reference/somnec2d", Ground(*args).stdin(DX), work)
    underflow = []
    for name in ("somnec", "somnec2d"):
        note = (work / f"{name}.stderr").read_text().strip()
        log = (work / f"{name}.stdout").read_text()
        if note == (
            "Note: The following floating-point exceptions are signalling: "
            "IEEE_UNDERFLOW_FLAG IEEE_DENORMAL"
        ):
            underflow.append(name)
        elif note:
            raise ValueError(f"unexpected native diagnostic for {name} on {args}: {note}")
        if "NO CONVERGENCE" in log or "STEP SIZE LIMITED" in log:
            raise ValueError(f"native integration limit for {name} on {args}")
    native = read_grid(work / "fort.21")
    dx = read_grid(work / "SOM2D.NEC")
    ours = generate(*args)
    if native.epsc != dx.epsc or native.epsc != ours.epsc:
        raise ValueError("permittivity mismatch")
    errors = []
    for a, b, c in zip(native.regions, dx.regions, ours.regions, strict=True):
        torch.testing.assert_close(b, a, rtol=0, atol=0)
        torch.testing.assert_close(c, a, rtol=1e-10, atol=1e-9)
        errors.append((c - a).abs().max())

    points = queries()
    data = "".join(f"{r} {theta}\n" for r, theta in points).encode("ascii")
    invoke(work.parent / "query", data, work)
    raw = torch.from_numpy(np.loadtxt(work / "query.stdout"))
    torch.testing.assert_close(
        raw[:, :2], torch.tensor(points, dtype=torch.float64), rtol=0, atol=0
    )
    expected = torch.view_as_complex(raw[:, 2:].reshape(-1, 4, 2))
    results = []
    for grid in (native, ours):
        values = torch.stack(interpolate(grid, *raw[:, :2].T), dim=-1)
        torch.testing.assert_close(values, expected, rtol=1e-10, atol=1e-9)
        results.append(float((values - expected).abs().max()))
    return [float(max(errors)), *results, ",".join(underflow) or "-"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build"))
    parser.add_argument("--extra", type=int, default=0, help="number of additional seeded media")
    args = parser.parse_args()
    build = args.build.resolve()
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        ["case", "eps_r", "sigma", "mhz", "grid_abs", "intrp_abs", "combined_abs", "underflow"]
    )
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        build_query(build, root)
        for name, parameters in media(args.extra):
            case = root / name
            case.mkdir()
            out.writerow([name, *parameters, *measure(build, case, parameters)])


if __name__ == "__main__":
    main()
