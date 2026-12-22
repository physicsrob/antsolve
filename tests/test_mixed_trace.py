"""Optional unrounded mixed operator replay. Only trusted, pinned fixed decks."""

import csv
from dataclasses import replace
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import torch

from compatibility import patch_join
from compatibility.acceptance.compare import compare
from compatibility.acceptance.inventory import fixtures
from compatibility.fortran.driver import invoke
from compatibility.fortran.pilot import listing_hash
from compatibility.intermediates.stages import relative, residual
from compatibility.trace_1981.capture import compile_trace
from antsolve.compat import simulate
from antsolve.kernels import Plan, mixed

# CMSET stores the transpose. Emit only active columns of each block and
# append blocks in increasing observer order. 1426 follows CMSW and CMSS.
AFTER = {
    1426: (
        "WRITE(91,'(2ES26.17E3)') ((CM(IIO,JIO),IIO=1,NROW),",
        "&JIO=1,IT)",
    ),
    611: ("WRITE(92,'(2ES26.17E3)') (CUR(IIO),IIO=1,N+2*M)",),
    5855: ("WRITE(93,'(2ES26.17E3)') (EINC(IIO),IIO=1,N+2*M)",),
    612: (
        "WRITE(94,'(2ES26.17E3)') (CUR(IIO)*WLAM,IIO=1,N)",
        "WRITE(95,'(2ES26.17E3)') (CUR(IIO),IIO=N+1,N+3*M)",
    ),
    6600: ("WRITE(96,'(4ES26.17E3)') ETH*WLAM,EPH*WLAM",),
}


def cases(study):
    names = [f"udel-patch{i:02}" for i in range(4, 11)]
    for f in fixtures("public", "fixed", names):
        data, _ = f.load(study)
        yield f.model.split("/")[1], data, f.listing_sha256
    patch_join.preflight()
    with patch_join.EVIDENCE.open(encoding="ascii") as stream:
        pins = {
            r["case"]: r for r in csv.DictReader(stream, delimiter="\t") if r["program"] == "nec"
        }
    for case in patch_join.CASES:
        yield case, patch_join.deck(case, True), pins[case]["direct_listing_sha256"]


def report(name, run, folder):
    nstep = len(run.results)
    model = run.results[0].execution.model
    n, m, q = model.n, len(model.patches), model.unknowns

    def unit(i, *shape):
        pairs = np.loadtxt(folder / f"fort.{i}").reshape(nstep, *shape, 2)
        return pairs[..., 0] + 1j * pairs[..., 1]

    matrix, drive, x = unit(91, q, q), unit(92, q), unit(93, q)
    wire, current = unit(94, n), unit(95, m, 3)
    patterns = unit(96, -1, 2) if run.results[0].observations else None
    for k, result in enumerate(run.results):
        event = result.execution
        plan = Plan(replace(event.model, patches=()), kh=event.kh)
        g = plan.geometry()
        basis = plan.basis(g)
        p = mixed.PatchGeometry.from_model(event.model.patches, g.wavelength, plan.alg)
        operator = mixed.assemble(plan, g, basis, plan.assemble(g, basis), p)
        rhs = torch.cat((plan.rhs(g), operator.new_zeros(2 * m)))
        coeff = torch.linalg.solve(operator, rhs)
        a, b, c = operator.numpy(), rhs.numpy(), coeff.numpy()
        row = dict(name=name, mhz=result.frequency_mhz, segments=n, patches=m, unknowns=q)
        for label, rows, cols in (
            ("wire_wire", slice(n), slice(n)),
            ("wire_patch", slice(n), slice(n, None)),
            ("patch_wire", slice(n, None), slice(n)),
            ("patch_patch", slice(n, None), slice(n, None)),
        ):
            ref = matrix[k, rows, cols]
            row[label + "_rel"] = relative(a[rows, cols] - ref, ref)
        row.update(
            rhs_rel=relative(b - drive[k], drive[k]),
            x_rel=relative(c - x[k], x[k]),
            backward=residual(a, b, c),
            reference_backward=residual(matrix[k], drive[k], x[k]),
            wire_rel=relative(result.solution.currents - wire[k], wire[k]),
            surface_rel=relative(result.solution.patch_currents - current[k], current[k]),
            abs_dZ_ohm=max(
                abs(port.impedance - port.voltage / wire[k, port.segment - 1])
                for port in result.solution.ports
            ),
            directions=0 if patterns is None else len(patterns[k]),
            rE_rel=(
                None
                if patterns is None
                else relative(result.observations[0].values - patterns[k], patterns[k])
            ),
        )
        yield row


def measure(base, folder):
    """Compile a trace-only copy and check that every untimed listing is preserved."""
    exe = folder / "trace" / "nec"
    compile_trace(base / "printed", base / "reference", exe.parent, after=AFTER, programs=("nec",))
    for name, data, expected in cases(base / "recovered-run"):
        target = folder / name
        target.mkdir()
        invoke(exe.resolve(), data, target)
        original = (target / "nec.stdout").read_text(encoding="ascii")
        if (target / "nec.stderr").read_bytes() or listing_hash(original) != expected:
            raise ValueError(f"{name} trace changed the native listing")
        run = simulate(data, dialect="fixed-bz")
        score = compare(original, run.listing)
        if not score.passed:
            raise AssertionError(f"{name}: {score.note}")
        yield from report(name, run, target)


class MixedTraceTests(unittest.TestCase):
    @unittest.skipUnless(os.environ.get("ANTSOLVE_NATIVE"), "requires both pinned private builds")
    def test_all_blocks_and_unrounded_observations(self):
        with TemporaryDirectory() as temp:
            rows = list(measure(Path(os.environ["ANTSOLVE_NATIVE"]).resolve(), Path(temp)))
        self.assertEqual(len(rows), 13)
        self.assertEqual(len({r["name"] for r in rows}), 11)
        for row in rows:
            with self.subTest(name=row["name"], frequency=row["mhz"]):
                self.assertLess(row["abs_dZ_ohm"], 1e-6)
                for k, v in row.items():
                    if k.endswith("_rel") and v is not None:
                        self.assertLess(v, 1e-8, k)
                    if k.endswith("backward"):
                        self.assertLess(v, 1e-12, k)


if __name__ == "__main__":
    with TemporaryDirectory() as temp:
        results = list(measure(Path(sys.argv[1]).resolve(), Path(temp)))
        writer = csv.DictWriter(
            sys.stdout, fieldnames=results[0], delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(results)
