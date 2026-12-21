"""What changes at the antenna reference plane as the panel moves into place?"""

from math import isclose

from ..site import check as site
from ..volume import check as volume, check_copper


def compare(row, *, cells):
    """All input rows use a peak voltage of one volt. Subtract before taking magnitudes."""
    if cells:
        off, on, prefix, ground = "air_Z", "wall_Z", "bare_", "ground_"
        wall = row["heat_W"]
    else:
        off, on, prefix, ground = "base_Z", "Z", "base_", ""
        wall = row["wall_W"]
    z0, z1 = site.number(row, off), site.number(row, on)
    y0, y1 = 1 / z0, 1 / z1
    g0, g1 = ((z - 50) / (z + 50) for z in (z0, z1))
    if abs(g1 - g0 - 100 * (z1 - z0) / ((z1 + 50) * (z0 + 50))) > 1e-15:
        raise ValueError("50 ohm transformation")

    def difference(k):
        return row[k + "_W"] - row[prefix + k + "_W"]

    extra = difference("feed")
    channels = dict(
        sky=difference("sky"),
        soil=difference(ground + "prop") + difference(ground + "evan"),
        copper=difference("metal"),
        jacket=difference("jacket"),
        panel=wall,
    )
    if not isclose(extra, 0.5 * (y1 - y0).real, abs_tol=1e-17):
        raise ValueError("incremental feed work differs from conductance change")
    if not isclose(extra, sum(channels.values()), rel_tol=1e-4):
        raise ValueError("incremental power imbalance")
    return dict(
        impedance=z1 - z0,
        admittance=y1 - y0,
        reflection=g1 - g0,
        magnitude_change=abs(g1) - abs(g0),
        voltage=wall,
        current=wall * abs(0.001 * z1) ** 2,
        power=wall * 0.001 / row["feed_W"],
        accepted=extra,
        **channels,
    )


def readings():
    data = check_copper.read(volume.HERE / "copper.csv")
    for tag in ("copper_bare", "copper"):
        for suffix in ("_guide", ""):
            row = site.read(site.HERE, tag + suffix)
            site.validate(tag + suffix, row)
            yield tag, "guide" if suffix else "surface", compare(row, cells=False)
        for grid, row in data[tag].items():
            yield tag, grid, compare(row, cells=True)


def report():
    for stock, model, value in readings():
        print(stock, model)
        print(f"  ΔZ {value['impedance']:.6f} Ω, ΔY {1e6 * value['admittance']:.6f} µS")
        print(
            f"  |ΔΓ| {abs(value['reflection']):.7g}, Δ|Γ| {value['magnitude_change']:+.7g} at 50 Ω"
        )
        print("  Panel heat in nW at 1 V peak, 1 mA peak, 1 mW accepted")
        print(" ", *(f"{1e9 * value[k]:.6f}" for k in ("voltage", "current", "power")))
        print("  Change in nW at 1 V peak, feed, sky, soil, copper, insulation, panel")
        print(
            " ",
            *(
                f"{1e9 * value[k]:.6f}"
                for k in ("accepted", "sky", "soil", "copper", "jacket", "panel")
            ),
        )


if __name__ == "__main__":
    report()
