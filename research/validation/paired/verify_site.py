"""At each winning NEC2DX height, independently form both open drive solutions."""

import torch
from antsolve import NEC2

from ..nbs.replay import model, pairs
from .native import HERE, emit, rows


@torch.no_grad()
def verify():
    torch.set_num_threads(1)
    for pair, row in zip(pairs(), rows(HERE / "site.csv"), strict=True):
        key = int(row["mhz"]), row["pol"], int(row["separation_m"])
        if key != pair.key:
            raise ValueError("wrong site")
        cm = int(row["rx_cm"])
        loss, asymmetry = model(pair, solver=NEC2())(cm)
        yield dict(**row, via_Y_db=f"{loss:.6f}", reciprocity=f"{asymmetry:.4e}")


if __name__ == "__main__":
    emit(verify())
