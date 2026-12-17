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


