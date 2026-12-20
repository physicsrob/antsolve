"""Exercise a verified wheel or its installation with the optional C++17 compiler.

    python -I tests/joint/check_installed.py path/to/the.whl

This is a separate check so ordinary wheel validation stays compiler-free.
"""

import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch


class BlockResearch:
    def find_spec(self, fullname, path=None, target=None):
        if fullname.partition(".")[0] in {
            "experiments",
            "compatibility",
            "research",
            "tests",
            "scipy",
        }:
            raise ImportError(fullname)


def exercise():
    import torch
    from necneo import Modern
    from necneo.solvers.joint import cube, dipole, sheet

    port = dipole((0, 0, -0.25), (0, 0, 0.25), 0.001, 0.5 / 21, around=4)
    reflector = sheet((-0.15, 0, 0), 0.5, 4)
    block = cube((-0.075, 0.025, 0.155), 0.08, 2)
    frequency = 299_792_458
    solver = Modern()

    with patch.dict(os.environ, CXX=str(Path.cwd() / "no-compiler")):
        try:
            solver.solve_surfaces(port, frequency_hz=frequency)
        except RuntimeError as error:
            if "C++17" not in str(error):
                raise
        else:
            raise AssertionError("a fresh process should require the optional compiler")

    shifts = torch.zeros((3, 3), dtype=torch.float64, requires_grad=True)
    eps = torch.tensor(2 - 0.2j, dtype=torch.complex128, requires_grad=True)
    result = solver.solve_surfaces(
        port, frequency_hz=frequency, sheets=(reflector,), solid=block, epsilon_r=eps, shifts=shifts
    )
    if not (result.impedance.isfinite() and result.impedance.real > 0):
        raise AssertionError("invalid feed impedance")
    motion, material = torch.autograd.grad(result.impedance.imag, (shifts, eps))
    if not (
        motion.isfinite().all() and material.isfinite() and motion[2, 0] > 0 and material.real > 0
    ):
        raise AssertionError("unexpected reactance derivative")
    with torch.no_grad():
        ray = torch.tensor([[1.0, 0.0, 0.0]], dtype=torch.float64)
        near = result.near_field(ray)
        for field in (*near, result.far_field(ray)):
            if field.shape != (1, 3) or not field.isfinite().all() or field.norm() == 0:
                raise AssertionError("expected a finite nonzero field")
    print(f"Verified surface solve, fields and gradients. Z = {result.impedance.item():.5f} ohm")


def check(target):
    if not sys.flags.isolated:
        raise RuntimeError("run with python -I to exclude the checkout and PYTHONPATH")
    sys.meta_path.insert(0, BlockResearch())
    sys.path.insert(0, str(target))
    previous = Path.cwd()
    with TemporaryDirectory() as caller:
        os.chdir(caller)
        try:
            exercise()
            for name, module in tuple(sys.modules.items()):
                if name == "necneo" or name.startswith("necneo."):
                    if not Path(module.__file__).is_relative_to(target):
                        raise ImportError(module.__file__)
            if list(Path(caller).iterdir()):
                raise AssertionError("the surface solver created files in the caller's directory")
        finally:
            os.chdir(previous)


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve(strict=True))
