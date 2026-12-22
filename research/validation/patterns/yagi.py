"""NBS TN 688 Fig. 9 versus Table 1. Original six decks remain unchanged."""

from argparse import ArgumentParser
from pathlib import Path

from ..paired.native import emit, rows, run
from ..yagi.change import CASES, ROOT, model

HERE = Path(__file__).resolve().parent
FREE = ROOT / "benchmarks/nbs/free"
WAVE = 299.79563769272923 / 400  # Match the deck generator, in metres.


def read_length(column):
    """Unrotated Fig. 9, 180 dpi. Interpolate between .50 and .40 wavelength ticks."""
    return 0.5 - 0.1 * (column - 144) / (806 - 144)


def designs():
    for r in rows(HERE / "figure9.csv"):
        n = int(r["elements"])
        first = float(r["first_lambda"])
        yield n, "table", first
        chart = read_length(int(r["first_x"]))
        if abs(first - chart) > 0.001:
            yield n, "figure", round(chart, 3)


def deck(n, first, case="original", shift=0):
    """Alter only D1 unless a separate control specifies a common rod shift or driver."""
    length, gap, parts = CASES[case]
    cards = model(n, length, gap).splitlines()
    for i in range(6, 5 + n):
        tag = i - 1
        card = cards[i].split()
        if card[:3] != ["GW", str(tag), "21"]:
            raise ValueError("missing parasitic element")
        original = round(2 * float(card[7]) / WAVE, 3)
        target = (first if tag == 6 else original) + shift
        if target != original:
            half = target * WAVE / 2
            card[4], card[7] = f"{-half:.7f}", f"{half:.7f}"
            cards[i] = " ".join(card)
    return cards, parts


def cuts(cards):
    from compatibility.validation.nbs import CUTS

    # Forward E and H, then rear E and H. Both halves include the sector boundaries.
    return (
        "\n".join(cards[:-2])
        + "\n"
        + CUTS
        + ("RP 0 1 721 0 90 90 0 .25\nRP 0 721 1 0 0 180 .25 0\nEN\n")
    )


def metrics(levels, reference):
    import numpy as np
    from compatibility.validation.nbs import beamwidth

    e, h, rear_e, rear_h = levels
    angles = np.arange(-360, 361) / 4
    np.testing.assert_allclose([e[360], rear_e[360]], [h[360], rear_h[360]], atol=1e-7)
    return dict(
        gain_dBd=e[360] - reference,
        E_deg=beamwidth(angles, e),
        H_deg=beamwidth(angles, h),
        FB_dB=e[360] - rear_e[360],
        rear_E_dB=e[360] - max(rear_e),
        rear_H_dB=e[360] - max(rear_h),
    )


def points():
    a = [i / 4 for i in range(-360, 361)]
    return (
        [(90, x) for x in a],
        [(90 + x, 0) for x in a],
        [(90, 180 + x) for x in a],
        [(90 + x, 180) for x in a],
    )


def main_runs(paths):
    import numpy as np
    import torch
    from necneo import Modern
    from ..expanded.engines import check_build
    from ..expanded.replay import open_batch
    from ..paired.wires import pattern

    torch.set_num_threads(1)
    if paths:
        check_build(*paths)
    methods = [("modern", Modern(), None)]
    if paths:
        methods += [("nec2", paths[0], run), ("opennec", paths[1], open_batch)]
    reference = (FREE / "reference.nec").read_text().splitlines()
    reference[-2] = "RP 0 1 1 0 90 0"
    ref = "\n".join(reference) + "\n"
    grid = points()
    for name, method, runner in methods:
        if runner:
            base = pattern(runner(method, [ref]), [(90, 0)])[90, 0]
        else:
            (obs,) = method.simulate(ref).results[0].observations
            base = obs.pattern.total_db[0]
        for n, source, first in designs():
            text = cuts(deck(n, first)[0])
            if runner:
                db = pattern(runner(method, [text]), [p for cut in grid for p in cut])
                levels = [np.array([db[p] for p in cut]) for cut in grid]
            else:
                results = method.simulate(text).results
                levels = []
                for result, expected in zip(results, grid, strict=True):
                    (obs,) = result.observations
                    np.testing.assert_array_equal(obs.points, expected)
                    levels.append(obs.pattern.total_db)
            yield dict(
                solver=name,
                elements=n,
                source=source,
                D1_lambda=first,
                **{k: f"{v:.6f}" for k, v in metrics(levels, base).items()},
            )


def moments(solution):
    """Midpoint current moments projected onto y, normalized to the folded driver."""
    g = solution.geometry
    jy = solution.currents * g.direction[:, 1] * g.length
    x = g.center[:, 0]
    drive = jy[x == 0].sum()
    return (jy[x < 0].sum() / drive, jy[x > 0].sum() / drive)


def controls():
    """Three-element length ambiguity and the same five-element comparison throughout."""
    import torch
    from necneo import Modern

    torch.set_num_threads(1)
    method = Modern()
    for n, source, first in designs():
        if n > 5:
            continue
        changes = [(key, 0.0, 0.0) for key in CASES]
        if source == "figure":
            changes += [("original", x, 0.0) for x in (-0.001, 0.001)]
        changes += [("original", 0.0, x) for x in (-0.005, 0.005)]
        for case, dx, shift in changes:
            cards, parts = deck(n, first + dx, case, shift)
            cards[-2] = "RP 0 9 2 0 82 0 1 180"
            for ground in (
                (False, True) if case == "original" and not (dx or shift) else (False,)
            ):
                text = "\n".join(cards) + "\n"
                if ground:
                    text = text.replace("GE 0\n", "GE 1\nGN 1\n").replace(
                        "RP 0 9", "RP 0 8"
                    )
                (result,) = method.simulate(text, subdivisions=parts).results
                (obs,) = result.observations
                gains = dict(
                    zip(map(tuple, obs.points), obs.pattern.total_db, strict=True)
                )
                row = dict(
                    elements=n,
                    source=source,
                    driver=case,
                    read_shift=dx,
                    rod_shift=shift,
                    ground="pec" if ground else "free",
                )
                for el in (0, 1, 5, 8):
                    row[f"FB_{el}_dB"] = (
                        ""
                        if ground and el == 0
                        else (gains[90 - el, 0] - gains[90 - el, 180])
                    )
                # Only three-element arrays have one director at +0.2 wavelength.
                r, d = (
                    moments(result.solution)
                    if not ground and n == 3 and parts == 1
                    else (None, None)
                )
                for key, z in (("R", r), ("D", d)):
                    row[key + "_re"] = "" if z is None else z.real
                    row[key + "_im"] = "" if z is None else z.imag
                yield row


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--native", nargs=2, type=Path, metavar=("REF", "ONEC"))
    mode.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    emit(controls() if args.controls else main_runs(args.native))
