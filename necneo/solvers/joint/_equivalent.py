"""Plane-wave polarization of equivalent electric and magnetic currents."""

import numpy as np


def downward(B):
    """Map electric transforms (rays, TE/TM, edges) to columns [J, M/eta].

    For the downward direction n, n × s = -p and n × p = s. Project
    J - n × (M/eta) onto s and p without conjugating either basis vector,
    including when the vertical wave number is imaginary.
    """
    if B.ndim != 3 or B.shape[1] != 2:
        raise ValueError("expected two polarizations for each direction")
    rays, _, edges = B.shape
    result = np.empty((rays, 2, 2 * edges), dtype=np.complex128)
    result[:, :, :edges] = B
    np.negative(B[:, 1], out=result[:, 0, edges:])
    result[:, 1, edges:] = B[:, 0]
    return result
