"""Independent geometry checks for the endpoint-inclusive reference integral."""

import json
from pathlib import Path
import numpy as np
from .wire_reference import integral, vec, real


def unpack(v):
    x = vec(v)
    return x[..., 0] + 1j * x[..., 1]


def tilt(case, angle):
    v, w = vec(case["v"]), vec(case["w"])
    a, b = np.cos(real(angle)), np.sin(real(angle))
    return dict(case, v=v * a + w * b, w=w * a - v * b)


def check():
    data = json.loads(Path(__file__).with_name("wire_reference.json").read_text())
    cases = {c["label"]: c for c in data["cases"]}
    assert len(cases) == 12
    np.testing.assert_allclose(
        unpack(cases["brief"]["M"])[0, 0], -8.47449773979 - 0.100662735003j, atol=1e-10, rtol=0
    )
    np.testing.assert_allclose(
        unpack(cases["brief"]["dM"])[0, 0], 12.5197527186 + 0.07555413168j, atol=1e-10, rtol=0
    )
    for key in ["M", "dM"]:
        np.testing.assert_allclose(
            unpack(cases["parallel"][key]) * [-1, 1, -1],
            unpack(cases["antiparallel"][key]),
            rtol=2e-13,
            atol=1e-12,
        )
    for label, c in cases.items():
        M, dM = unpack(c["M"]), unpack(c["dM"])
        # Swap the integration order and use the opposite separation vector.
        reverse = dict(
            c, S=c["T"], T=c["S"], u=c["v"], v=c["u"], w=[1.0, 0.0, 0.0], delta=-vec(c["delta"])
        )
        rev = integral(reverse, 16)[0][0].T
        np.testing.assert_allclose(rev, M, rtol=2e-13, atol=1e-11)
        print(label, "swap discrepancy", float(abs(rev - M).max()), flush=True)
    for name in ["brief", "parallel", "tilt-plus", "near-skew", "far", "touching-angled"]:
        c = cases[name]

        def slope(step):
            def f(m):
                return integral(tilt(c, real(step) * m), 16)[0][0]

            return (f(-2) - f(2) + 8 * (f(1) - f(-1))) / (12 * real(step))

        dM = unpack(c["dM"])
        h = 1e-4 if name in ["brief", "far"] else 2e-6
        if name == "touching-angled":
            h = 2e-7
        errs = [float(abs(slope(delta) - dM).max()) for delta in [h, h / 2]]
        print(name, "rotation derivative discrepancy", errs, flush=True)
        assert max(errs) < 2e-7


if __name__ == "__main__":
    check()
