"""Check the magnetic half jump using fields just inside a closed shell."""

import numpy as np

from .sphere import ETA


def check(p, current, offset):
    """Relative error against the direct inward limit of -eta n x H^s."""
    b = p.body
    psi = p.system("magnetic")[0] @ current
    q = b._outer
    pos = q[:, :3] @ b.xyz
    x, y, z = b.xyz.transpose(1, 0, 2)
    normal = np.cross(y - x, z - x)
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    target = (pos - offset * normal[:, None]).reshape(-1, 3)
    h = b.potentials(np.r_[current, np.zeros_like(current)], target)[1]
    field = -ETA * np.cross(normal[:, None], h.reshape(pos.shape))
    # Integrate independently of the Gram matrix and magnetic trace.
    local = np.einsum(
        "q,tqi,tqji->tj", q[:, 3] / 2, field, pos[:, :, None, :] - b.xyz[:, None, :, :]
    )
    response = np.zeros(b.n, complex)
    np.add.at(response, abs(b.mapping) - 1, np.sign(b.mapping) * local)
    return np.linalg.norm(response - psi) / np.linalg.norm(psi)
