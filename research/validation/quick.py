"""Refresh two measured comparisons with Antsolve. No network, fitting or release gate."""

import torch

from .check import rows
from .dipole.predict import isolated
from .nbs.replay import pairs, predict


def crossing(values):
    lo, hi = values
    if not lo <= 0 < hi:
        raise ValueError(
            "first dipole crossing left 900–950 MHz, inspect the full sweep"
        )
    return 900 - lo * 50 / (hi - lo)


@torch.no_grad()
def main():
    torch.set_num_threads(1)
    case = next(p for p in pairs() if p.key == (143, "h", 3))
    site = predict(case)
    saved = next(
        r
        for r in rows("nbs/scan.csv")
        if (int(r["mhz"]), r["pol"], int(r["separation_m"])) == case.key
    )
    loss = float(site["loss_db"])
    print(f"NBS 143 MHz horizontal, d = 3 m, {site['samples']} height samples")
    print(
        f"  Antsolve minimum {loss:.4f} dB at {int(site['rx_cm']) / 100:.2f} m, measured {case.measured_db:.1f} dB"
    )
    print(f"  Change since saved run {loss - float(saved['loss_db']):+.6f} dB")

    def x(path, **match):
        table = {
            int(r["MHz"]): float(r["X_ohm"])
            for r in rows(path)
            if all(r[k] == v for k, v in match.items())
        }
        return [table[900], table[950]]

    current = crossing([isolated(True, 1, f)[0].imag for f in (900, 950)])
    baseline = crossing(x("dipole/predicted.csv", pins="1", factor="1"))
    measured = crossing(x("dipole/measured.csv"))
    print("Georgia Tech dipole, linear interpolation between 900 and 950 MHz")
    print(f"  Antsolve X zero {current:.2f} MHz, measured curve {measured:.2f} MHz")
    print(f"  Change since saved run {current - baseline:+.6f} MHz")


if __name__ == "__main__":
    main()
