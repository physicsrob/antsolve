"""Produce the preregistered opposing and co-directed mode predictions."""

import csv
import sys

from .modes import Pair, branch


MATERIALS = {"equal": (2.3, 2.3), "unequal": (2.3, 4), "lossy": (2.3 - 0.04j, 4 - 0.16j)}


def predictions():
    for case, eps in MATERIALS.items():
        for mode, guess in (("differential", 1.16), ("common", 1.025)):
            if case == "lossy" and mode == "common":
                continue
            for n in (6, 12, 24):
                p, ratio, residual = branch(Pair(eps), guess, n)
                if (mode == "differential") != (ratio.real < 0):
                    raise ArithmeticError("lost branch")
                yield dict(
                    case=case,
                    mode=mode,
                    order=n,
                    p_re=p.real,
                    p_im=p.imag,
                    ratio_re=ratio.real,
                    ratio_im=ratio.imag,
                    residual=residual,
                )


if __name__ == "__main__":
    rows = list(predictions())
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
