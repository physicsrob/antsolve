"""Draw the two numerical predictions of the wall effect and check every plotted cut."""

from argparse import ArgumentParser

from ..expanded.figures import axis
from ..paired.figures import Figure, INK, OUTPUT, PAPER, RUST, TEAL
from .site_check import HERE, Z, channels, profiles, read


def chart(narrow):
    data = profiles(read(HERE / "profiles.csv"))
    tube, line, local_tube, local_line = (
        channels(data, f"{case}_offset")["delta_C"] for case in ("guide", "line", "edge", "local")
    )

    def differences(a, b):
        return [100 * abs((x - y) / y) for x, y in zip(a, b, strict=True)]

    before, after = differences(tube, line), differences(local_tube, local_line)
    title = "Wall beside a doublet with 9 m and 11 m arms"
    fig = Figure(
        (470, 810) if narrow else (920, 432),
        title,
        "Two numerical calculations give almost identical changes in common current. "
        "The largest local difference is 4.75% at 2.5 m. With extra cuts on both wires "
        "the largest difference drops to 0.43%. The shaded area reaches the top of the wall.",
    )
    fig.label(235 if narrow else 460, 32, title, 20 if narrow else 23, INK, bold=True)

    def plot(index, head, ticks, ticks_y, legend, curves):
        left = 51 if narrow else 51 + index * 452
        top = 129 + (index * 378 if narrow else 0)
        height, width = 220, 385
        x0, x1 = ticks[0], ticks[-1]
        edge = left + width * (3.7 - x0) / (x1 - x0)
        bottom = top + height
        fig.path(
            [(left, top), (edge, top), (edge, bottom), (left, bottom)],
            "none",
            fill="#e2edef",
        )
        x, y = axis(fig, left, top, width, height, head, ticks, ticks_y, "Height above ground, m")
        fig.path([(edge, top), (edge, bottom)], "#809da9", 1.5, dotted=True)
        for j, (name, values, color) in enumerate(zip(legend, curves, (RUST, TEAL), strict=True)):
            a = left + j * 172
            points = [(x(z), y(v)) for z, v in zip(Z, values, strict=True) if z <= x1]
            if len(values) != 25 or max(values) > ticks_y[-1] or min(values) < 0:
                raise ValueError("feeder samples exceed the figure bounds")
            if index or j:
                fig.path(points, color, 2.6)
                fig.path([(a - 3, top - 60), (a + 24, top - 60)], color, 2.6)
            fig.label(a + 34, top - 54, name, 17, color, "start", True)
            for u, v in [*points, (a + 10, top - 60)]:
                if j:
                    fig.dot(u, v, 3.1, color, color, 0.5)
                else:
                    fig.dot(u, v, 5.5, PAPER, color, 2.2)

    plot(
        0,
        "Wall contribution per wire, µA/V",
        (2, 4, 6, 8, 10, 12, 14),
        (0, 2, 4, 6, 8),
        ("Antsolve", "Line and volume"),
        ([1e6 * abs(v) for v in tube], [1e6 * abs(v) for v in line]),
    )
    plot(
        1,
        "Difference between calculations, %",
        (2, 3, 4, 5, 6),
        (0, 1, 2, 3, 4, 5),
        ("Original cuts", "Extra wire cuts"),
        (before, after),
    )
    return fig.finish()


def render(write=False):
    for suffix in ("", "-narrow"):
        path = OUTPUT / f"wall-current{suffix}.svg"
        svg = chart(bool(suffix))
        if write:
            path.write_text(svg, encoding="utf-8")
        if path.read_text(encoding="utf-8") != svg:
            raise ValueError(f"stale figure {path}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    render(parser.parse_args().write)
