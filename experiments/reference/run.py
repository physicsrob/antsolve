import argparse
import csv
import resource

import numpy as np

from .engine import center_currents, normrel, run
from .models import MODELS, RESULTS, ROOT, corpus


def generate(probe, subset):
    if probe:
        from .probe import Probe

        p = Probe()
        api = p.api
    else:
        import PyNEC as api
    folder = ROOT / ".build" / ("snapshots" if probe else "plain")
    folder.mkdir(parents=True, exist_ok=True)
    for name, m in corpus():
        if subset and name not in subset:
            continue
        print(name, m.n, flush=True)
        (MODELS / (name + ".nec")).write_text(m.deck(name))
        if probe:
            p.start()
        out, t = run(api, m)
        z = out["impedance"][0]
        row = dict(
            name=name,
            n=m.n,
            f_mhz=m.f,
            R=z.real,
            X=z.imag,
            power_W=out["input_power"].sum(),
            peak_dBi=out["gain"].max(),
            sky_fraction=out["sky_fraction"],
        )
        if probe:
            arr = p.arrays()
            row.update(
                coeff_residual=normrel(arr["matrix"] @ arr["coeff"], arr["rhs"]),
                center_error=normrel(center_currents(arr), out["currents"]),
            )
            out.update(arr)
            t.update(p.profile())
        for v in out.values():
            assert np.isfinite(v).all()
        np.savez(folder / (name + ".npz"), **out)
        if probe and m.n < 200:
            np.savez_compressed(RESULTS / (name + ".npz"), **out)
        row.update(t, peak_process_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        print(
            f"  {z:.7g}  sky={out['sky_fraction']:.6f} exec={t['execute']:.4f}s  err={row.get('center_error')}",
            flush=True,
        )
        yield row


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--plain", action="store_true")
    ap.add_argument("cases", nargs="*")
    args = ap.parse_args()
    rows = list(generate(not args.plain, args.cases))
    if not args.cases:
        with open(RESULTS / ("plain.csv" if args.plain else "reference.csv"), "w") as f:
            w = csv.DictWriter(f, rows[0].keys())
            w.writeheader()
            w.writerows(rows)
