"""Plot the eleven Cambridge comparisons without interpolating narrow minima."""

import numpy as np

from .compare import GRID, HERE, blocks, receive


def figure():
    def read(name):
        return np.loadtxt(HERE / f"{name}.csv", delimiter=",", skiprows=1)

    h = blocks(read("nominal"), 3, GRID)[:, 3:, :3]
    forward, reciprocal = blocks(read("measurements"), 3, GRID, measured=True)
    levels = [receive(s)[2] for s in (h, forward, reciprocal)]
    yield """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 910 388" role="img" aria-labelledby="title desc">
<metadata>Receiver fractions derived from Schaich, Molnar, Al Rawi and Payne, https://doi.org/10.17863/CAM.65674, https://creativecommons.org/licenses/by/4.0/</metadata>
<title id="title">Common power fraction at the first two receivers</title>
<desc id="desc">The three-wire air model overestimates the synthesized common signal at 50 MHz and 984 MHz but underestimates it at 330 MHz. Measured forward and reciprocal levels are much closer to each other.</desc>
<rect width="910" height="388" rx="12" fill="#f3f7fa"/>
<g font-family="DejaVu Sans, sans-serif" font-size="16" fill="#153448">
<text x="24" y="31" font-weight="bold" font-size="20">Common power fraction in the received pair</text>
<text x="886" y="31" text-anchor="end">Third wire terminated at both ends</text>
<g transform="translate(96 63)">
<path d="M0 -7L7 0L0 7L-7 0Z" fill="#b14516"/>
<text x="16" y="6">Metal in air</text>
<circle cx="219" r="5" fill="#105744"/>
<text x="235" y="6">Measured forward</text>
<circle cx="509" r="9" stroke="#2664a1" stroke-width="2" fill="none"/>
<text x="528" y="6">Reciprocal estimate</text>
</g>"""

    def y(db):
        return 105 + 6.25 * (-20 - db)

    for db in range(-20, -51, -10):
        yield f'<path d="M69 {y(db)}H882" stroke="#bed1db"/>'
        yield f'<text x="58" y="{y(db) + 5}" text-anchor="end">−{-db}</text>'
    yield '<text x="15" y="89">dB</text>'
    for j, (m, a, b) in enumerate(zip(*levels, strict=True)):
        x = 90 + 77 * j
        hz = 50 + GRID[j] * (15000 - 50) / 1600
        yield f'<g transform="translate({x} 0)">'
        yield f'<path d="M0 {y(m):.2f}V{y(a):.2f}" stroke="#8a9ea8" stroke-width="2"/>'
        yield f'<circle cy="{y(b):.2f}" r="9" stroke="#2664a1" stroke-width="2" fill="none"/>'
        yield f'<circle cy="{y(a):.2f}" r="5" fill="#105744"/>'
        yield f'<path d="M0 {y(m) - 7:.2f}l7 7l-7 7l-7 -7Z" fill="#b14516"/>'
        yield f'<text y="338" text-anchor="middle">{hz:.0f}</text></g>'
    yield '<text x="475" y="371" text-anchor="middle">Frequency (MHz)</text></g></svg>'


if __name__ == "__main__":
    (HERE / "fraction.svg").write_text("\n".join(figure()) + "\n")
