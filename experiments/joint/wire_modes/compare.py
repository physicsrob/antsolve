"""Read saved edge and spectral results without running a solver."""

import csv
from pathlib import Path

HERE = Path(__file__).parent


def rows(file):
    with (HERE / file).open(newline="") as f:
        return list(csv.DictReader(f))


def response(row, key):
    return complex(float(row[key + "_real"]), float(row[key + "_imag"]))


def compare(a, b):
    return tuple(100 * abs(response(a, key) / response(b, key) - 1) for key in ("Y", "dY"))


def main():
    data = rows("faceted.csv")
    reference = rows("circular.csv")
    for drive in ("opposite", "equal"):

        def selected(rows):
            return [r for r in rows if r["drive"] == drive]

        limits = selected(reference)
        (circle,) = [r for r in limits if r["level"] == "64" and r["order"] == "14"]
        print(drive)
        for earlier in (r for r in limits if r is not circle):
            print(
                "Circular comparison",
                earlier["level"],
                earlier["order"],
                "Y %.4f%%  slope %.4f%%" % compare(earlier, circle),
            )
        for n in sorted({int(r["around"]) for r in data}):
            samples = [r for r in selected(data) if int(r["around"]) == n]
            (full,) = [r for r in samples if int(r["order"]) == n // 2]
            skew = max(float(full[key]) for key in ("skew", "derivative_skew"))
            if not skew < 1e-8:
                raise AssertionError("half-turn did not interchange the conductors")
            print(n, "sides vs circular model", "Y %.4f%%  slope %.4f%%" % compare(full, circle))
            print("order  Y (mS)                Y error    slope error   ring error    facing")
            for r in samples:
                bands = 26 * int(r["level"])
                rank = min(1 + 2 * int(r["order"]), n)
                if int(r["unknowns"]) != 2 * rank * (3 * bands - 1):
                    raise AssertionError("incorrect number of independent angular coefficients")
                ey, ed = compare(r, full)
                print(
                    f"{int(r['order']):3}    {response(r, 'Y') * 1000:>18.6f}    {ey:7.3f}%"
                    f"     {ed:7.3f}%       {100 * float(r['ring_rms']):7.3f}%     {float(r['facing']):.4f}"
                )

    print("Static comparison to circular lines")
    for r in rows("section.csv"):
        print(
            f"{r['sides']:>3} sides {r['cuts']:>2} cuts   "
            f"C {100 * float(r['C_ratio']):.3f}%  slope {100 * float(r['slope_ratio']):.3f}%"
        )


if __name__ == "__main__":
    main()
