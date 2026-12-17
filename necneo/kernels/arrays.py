"""Copy results into caller-visible buffers without exposing mutable solver state."""

import numpy as np
import torch


def host(value):
    return (
        value.detach().resolve_conj().cpu().numpy() if torch.is_tensor(value) else np.asarray(value)
    )


def snapshot(value):
    """Do not let an array handed to a caller alias a reusable solver tensor."""
    array = host(value)
    if array.dtype.hasobject:
        raise TypeError("object arrays cannot be exported as raw buffers")
    return np.frombuffer(array.tobytes(), dtype=array.dtype).reshape(array.shape)


class SnapshotRecord:
    """Preserve immutable host arrays when transferring individual records.

    Each record restores its own arrays once, even when shared between
    results. Tensor geometry keeps its original PyTorch representation.
    """

    def __setstate__(self, state):
        for name, value in state.items():
            # NumPy restores writable arrays under protocol 4. Protocol 5
            # can already preserve the original immutable byte backing.
            if isinstance(value, np.ndarray) and value.flags.writeable:
                value = snapshot(value)
            object.__setattr__(self, name, value)
