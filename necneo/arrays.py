"""Copy results into caller-visible buffers without exposing mutable solver state."""

from dataclasses import fields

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


def restore_snapshots(*records):
    """Restore immutable buffers on freshly unpickled result records.

    NumPy's protocol 4 restores writable arrays. A read-only flag alone
    would let callers re-enable writes. Protocol 5 can preserve the byte
    backing already, as can earlier visits to the same shared solution.
    """
    for record in records:
        if record is None:
            continue
        for field in fields(record):
            value = getattr(record, field.name)
            if isinstance(value, np.ndarray) and value.flags.writeable:
                object.__setattr__(record, field.name, snapshot(value))
