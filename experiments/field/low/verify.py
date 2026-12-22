"""Small independent checks on an irregular tetrahedron and a thin box."""

import json
from pathlib import Path

import numpy as np
from numpy.linalg import norm

from antsolve.solvers.joint import solid, mesh
from antsolve.solvers.joint.integrals import self_matrix
from ..wall import control
from ..wall.loops import loops
from .projection import lift, terms


def fixtures():
    tet = mesh.surface(
        [[0.0, 0.0, 0.0], [0.8, 0.15, 0.0], [0.1, 0.5, 0.1], [-0.15, 0.1, 0.7]],
        [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]],
        closed=True,
    )
    yield "tetrahedron", tet
    yield "thin_box", solid.box(control.CENTER, control.SIZE, (2, 1, 4))


def checks(name, body, order):
    k = control.K_PER_HZ * control.FREQ
    waves = [(k, 1), (k, control.EPS)]
    n = body.n
    v = loops(body)
    static, weak = terms(body, waves, order)
    delta = lift(v, static)
    # Independent QR and low-frequency limit of the unchanged operator.
    tiny = self_matrix(body, k * 1e-6, dielectric=True, order=order)[:n, n:].real
    q, _ = np.linalg.qr(v[:, 1:])
    qr = q @ (q.T @ tiny @ q) @ q.T
    # Grounding a different vertex must give the same physical correction.
    swap = lift(v[:, ::-1], static[::-1, ::-1])
    for (freq, eps), reference in zip(waves, weak, strict=True):
        a = self_matrix(body, freq, epsilon=eps, dielectric=True, order=order)
        old = v.T @ a[:n, n:] @ v
        new = v.T @ (a[:n, n:] - delta) @ v
        yield dict(
            body=name,
            order=order,
            epsilon=[eps.real, eps.imag],
            QR=norm(delta - qr),
            projected=norm(v.T @ delta @ v - static),
            gauge=norm(swap - delta),
            before=norm(old - reference),
            after=norm(new - reference),
            weak=norm(reference),
            reciprocity=norm(delta - delta.T),
            work=norm(
                (a[:n, n:] - delta)
                + (-a[:n, n:] + delta).conj().T
                - (a[:n, n:] - a[:n, n:].conj().T)
            ),
        )


if __name__ == "__main__":
    rows = [
        entry
        for name, body in fixtures()
        for order in (8, 16)
        for entry in checks(name, body, order)
    ]
    data = json.dumps(rows, allow_nan=False, indent=2)
    print(data)
    Path(__file__).with_name("verify.json").write_text(data + "\n")
