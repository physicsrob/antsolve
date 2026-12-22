"""Small independent check using a numerical limit and a QR projector."""

import json
from pathlib import Path

import numpy as np

from antsolve.solvers.joint import solid
from ..wall import control, loops, study


def run():
    body = solid.box(control.CENTER, control.SIZE, (4, 1, 8))
    k = control.FREQ * control.K_PER_HZ
    v = loops.loops(body)
    q, _ = np.linalg.qr(v[:, 1:])
    n = body.n
    limit = solid.matrix(body, k * 1e-6, 1, order=8)[:n, n:].real
    delta = q @ (q.T @ limit @ q) @ q.T
    delta = 0.5 * (delta + delta.T)
    result = []
    for ratio in (1.0, 0.1, 0.01):
        current_k = k * ratio
        a = solid.matrix(body, current_k, 1, order=8)
        rhs = study.incident(body, current_k, 14)[:, 0]
        for corrected in (False, True):
            if corrected:
                a[:n, n:] -= delta
                a[n:, :n] += delta
            x = np.linalg.solve(a, rhs)
            reaction = -rhs[:n] @ x[:n] + rhs[n:] @ x[n:]
            lk = v.T @ a[:n, n:] @ v
            result.append(
                dict(
                    hz=ratio * control.FREQ,
                    corrected=corrected,
                    magnetic=np.linalg.norm(lk),
                    air=[reaction.real, reaction.imag],
                )
            )
    return result


if __name__ == "__main__":
    text = json.dumps(run(), allow_nan=False, indent=2)
    print(text)
    Path(__file__).with_name("pilot.json").write_text(text + "\n")
