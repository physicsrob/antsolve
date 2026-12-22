"""Optional unrounded replay against the 14 pinned historical wire traces."""

import csv
import os
from pathlib import Path
import sys
import unittest

import numpy as np
import torch

from antsolve.compat import simulate
from antsolve.kernels import Plan


def measure(root):
    """Use the independent historical input and trace readers only in this test."""
    from compatibility.intermediates.stages import dense, native, relative, residual
    from compatibility.printed_candidate import rows
    from compatibility.program import parse_program
    from compatibility.trace_1981.replay import array_hash, examples

    pins = {r["name"]: r for r in rows("trace_1981/runs.tsv") if r["program"] == "nec"}
    for case, pin, _ in examples():
        trace = root / case.name / "nec" / ("aligned" if pin["storage"] == "disk" else "trace")
        if array_hash(trace) != pins[case.name]["aligned_units"]:
            raise ValueError(f"unexpected native arrays for {case.name}")
        (event,) = parse_program(case.data, "fixed-bz").executions
        ref = native(trace, event, event.model.f)
        feed = event.feeds[0][1] - 1
        voltage = event.model.sources[0][2]
        ref.verify(feed, voltage)

        plan = Plan(event.model, kh=event.kh)
        g = plan.geometry()
        if g.wavelength.item() != ref.geometry.wavelength or plan.feeds != [feed]:
            raise AssertionError(f"electrical geometry or port mismatch on {case.name}")
        matrix, rhs, x, abc = plan.solve(g, order="legacy", tile=64)
        basis = dense(
            plan.n,
            np.vstack(
                [
                    np.column_stack(
                        (j.numpy() + 1, np.arange(1, plan.n + 1), *(v.numpy() for v in terms))
                    )
                    for j, *terms in plan.basis(g)
                ]
            ),
        )
        interactions = torch.stack(plan.interactions(g, slice(None)))
        if plan.ground in (0, 1):
            interactions += torch.stack(plan.interactions(g, slice(None), image=True))
        current = (abc[0] + abc[2]).numpy()
        z = voltage / current[feed]
        (request,) = event.requests
        angles = plan.alg.arr(list(request.samples())) * plan.profile.radians_per_degree
        np.testing.assert_allclose(angles.numpy(), ref.radians, atol=1e-14, rtol=0)
        field = torch.stack(plan.field(g, abc, *angles.T), dim=-1).numpy()

        # In addition to the isolated kernel, exercise the package parser,
        # LU reuse path and unrounded structured observations from these bytes.
        (result,) = simulate(case.data, dialect="fixed-bz").results
        (obs,) = result.observations
        np.testing.assert_allclose(
            obs.points * plan.profile.radians_per_degree, ref.radians, atol=1e-14, rtol=0
        )
        yield dict(
            name=case.name,
            segments=plan.n,
            directions=len(angles),
            basis_rel=relative(basis - ref.fill_basis, ref.fill_basis),
            kernel_rel=relative(interactions.numpy() - ref.interactions, ref.interactions),
            matrix_rel=relative(matrix.numpy() - ref.matrix, ref.matrix),
            rhs_rel=relative(rhs.numpy() - ref.rhs, ref.rhs),
            x_rel=relative(x.numpy() - ref.x, ref.x),
            backward=residual(matrix.numpy(), rhs.numpy(), x.numpy()),
            abc_rel=relative(torch.stack(abc).numpy() - ref.abc, ref.abc),
            current_rel=relative(current - ref.currents, ref.currents),
            abs_dZ_ohm=abs(z - ref.z),
            rE_rel=relative(field - ref.field, ref.field),
            api_current_rel=relative(result.solution.currents - ref.currents, ref.currents),
            api_abs_dZ_ohm=abs(result.impedances[0] - ref.z),
            api_rE_rel=relative(obs.values - ref.field, ref.field),
        )


class TraceTests(unittest.TestCase):
    @unittest.skipUnless(
        os.environ.get("ANTSOLVE_TRACE_1981"), "needs the historical trace directory"
    )
    def test_unrounded(self):
        rows = list(measure(Path(os.environ["ANTSOLVE_TRACE_1981"])))
        self.assertEqual(len(rows), 14)
        self.assertEqual(sum(row["segments"] for row in rows), 617)
        self.assertEqual(sum(row["directions"] for row in rows), 38008)
        for row in rows:
            with self.subTest(name=row["name"]):
                self.assertLess(row["backward"], 1e-12)
                self.assertLess(row["abs_dZ_ohm"], 1e-6)
                self.assertLess(row["api_abs_dZ_ohm"], 1e-6)
                for key, error in row.items():
                    if key.endswith("_rel"):
                        self.assertLess(error, 1e-8, key)


if __name__ == "__main__":
    torch.set_num_threads(1)
    results = list(measure(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout, list(results[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
