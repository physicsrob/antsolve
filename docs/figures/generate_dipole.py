"""Rebuild the README's dipole figure with the installed solver and NumPy."""

from pathlib import Path

import numpy as np
import torch

from necneo import Galerkin
from necneo.design import Point, Voltage, mesh_for, wire

FREQUENCY = 299_792_458


def dipole(length):
    a, b = Point(0, 0, -0.25 / 21), Point(0, 0, 0.25 / 21)
    wires = {
        "lower": wire(Point(0, 0, -length / 2), a, radius=0.001),
        "upper": wire(b, Point(0, 0, length / 2), radius=0.001),
    }
    return wires, Voltage(a, b)


def measure():
    method = Galerkin()
    mesh = mesh_for(*dipole(0.5), counts={"lower": (10,), "upper": (10,)})

    def solve(length):
        return method.solve(*dipole(length), mesh=mesh, frequency_hz=FREQUENCY)

    length = torch.tensor(0.50, dtype=torch.float64)
    for _ in range(3):
        x = solve(length.requires_grad_()).impedance_ohm.imag
        (slope,) = torch.autograd.grad(x, length)
        length = (length - x / slope).detach()

    with torch.no_grad():
        antenna = solve(length)
        elevation = np.linspace(-90, 90, 101)
        gain = antenna.gain(azimuth_deg=0, elevation_deg=elevation).numpy()
        curve = [(mm, solve(mm / 1000).impedance_ohm.imag.item()) for mm in range(440, 511, 2)]
        return float(length) * 1000, np.radians(elevation), gain, curve


def line(points):
    return "M" + " ".join(f"{x:.1f},{y:.1f}" for x, y in points)


def surface(el, gain):
    """Draw an orthographic wireframe of linear power gain, normalized to its maximum."""
    az = np.linspace(-np.pi, np.pi, 129)
    angle = np.radians(26)
    radius = 205 * gain[:, None] / gain.max()
    x = radius * np.cos(el[:, None]) * np.sin(az)
    depth = radius * np.cos(el[:, None]) * np.cos(az)
    z = radius * np.sin(el[:, None])
    y = depth * np.sin(angle) - z * np.cos(angle)
    xy = np.stack((x + 250, y + 202), axis=-1)
    # Use thin curves on the back half so the shape remains legible through the front.
    front, back = [], []
    for i in range(10, 92, 4):
        back.extend((line(xy[i, :33]), line(xy[i, 96:])))
        front.append(line(xy[i, 32:97]))
    for j in range(0, 128, 4):
        (back if j < 32 or j > 96 else front).append(line(xy[::2, j]))
    return "".join(back), "".join(front)


def figure():
    resonance, elevation, gain, curve = measure()
    back, front = surface(elevation, gain)
    reactance = dict(curve)[500]
    broadside_db = 10 * np.log10(gain.max())

    def px(mm):
        return 608 + (mm - 440) * 6.4

    def py(ohms):
        return 209 - 1.70 * ohms

    trace = line((px(length), py(x)) for length, x in curve)
    ticks = []
    for ohms in (-60, -30, 0, 30, 60):
        y = py(ohms)
        ticks.append(f'<path d="M608 {y}H1056" stroke="{"#93b7c3" if ohms==0 else "#284354"}"/>')
        ticks.append(f'<text x="593" y="{y+5}" text-anchor="end">{ohms}</text>')
    for mm in (440, 460, 480, 500):
        x = px(mm)
        ticks.append(f'<path d="M{x} 82V336" stroke="#284354"/>')
        ticks.append(f'<text x="{x}" y="360" text-anchor="middle">{mm}</text>')
    grid = "\n".join(ticks)
    r = px(resonance)
    start = py(reactance)
    return f"""<svg xmlns="http://www.w3.org/2000/svg" width="1104" height="420" viewBox="0 0 1104 420" role="img" aria-labelledby="title desc">
<title id="title">Tuning a dipole at {FREQUENCY/1e6:g} MHz</title>
<desc id="desc">The surface is proportional to linear gain at resonance. The 21-segment Galerkin calculation predicts {reactance:.1f} ohms of reactance at 500 mm, falling to zero at {resonance:.2f} mm.</desc>
<defs>
  <radialGradient id="sky" cx=".24" cy=".52" r=".55">
    <stop stop-color="#10394a"/>
    <stop offset="1" stop-color="#0b1c2d"/>
  </radialGradient>
  <linearGradient id="wire" x1="0" y1="0" x2="0" y2="1">
    <stop stop-color="#88ffd9"/><stop offset=".55" stop-color="#4fd8cd"/><stop offset="1" stop-color="#3e9cc8"/>
  </linearGradient>
</defs>
<rect width="1104" height="420" rx="20" fill="url(#sky)"/>
<g font-family="DejaVu Sans, sans-serif" font-size="16" fill="#b3ced8">
  <text x="250" y="45" text-anchor="middle" fill="#eef9fc" font-size="22" font-weight="bold">Radiation at resonance</text>
  <g fill="none" stroke-linejoin="round">
    <path d="{back}" stroke="#5088aa" stroke-opacity=".55" stroke-width="1.1"/>
    <path d="M250 75V193M250 211V329" stroke="#ffbd84" stroke-linecap="round" stroke-width="6"/>
    <circle cx="250" cy="202" r="6" stroke="#ffdeb2" stroke-width="2.5"/>
    <path d="{front}" stroke="url(#wire)" stroke-width="1.4" stroke-opacity=".9"/>
  </g>
  <text x="250" y="392" text-anchor="middle">Linear gain · {broadside_db:.2f} dBi peak</text>
  <path d="M506 32V388" stroke="#2e495a"/>
  <text x="558" y="45" font-size="22" font-weight="bold" fill="#eef9fc">Feed reactance (Ω)</text>
  <text x="1056" y="45" text-anchor="end" fill="#90aecc">{FREQUENCY/1e6:.2f} MHz</text>
  <g fill="#a6c4d1">{grid}</g>
  <g fill="none" stroke-linecap="round">
    <path d="{trace}" stroke="#6be9ce" stroke-width="4"/>
    <path d="M{r:.1f} 209V336 M992 {start:.1f}V336" stroke-dasharray="4 7" stroke="#8ca8bb" stroke-width="1.3"/>
  </g>
  <circle cx="992" cy="{start:.1f}" r="7" stroke="#0a1e2d" stroke-width="3" fill="#ffbf83"/>
  <text x="972" y="{start-9:.1f}" text-anchor="end" fill="#ffca98" font-weight="bold" font-size="19">+{reactance:.1f} Ω</text>
  <circle cx="{r:.1f}" cy="209" r="8" stroke="#0a1e2d" stroke-width="3" fill="#82ffda"/>
  <text x="{r-10:.1f}" y="183" text-anchor="end" fill="#82ffda" font-size="19" font-weight="bold">{resonance:.2f} mm</text>
  <text x="832" y="395" text-anchor="middle">Tip-to-tip length (mm)</text>
</g>
</svg>
"""


if __name__ == "__main__":
    Path(__file__).with_name("dipole.svg").write_text(figure(), encoding="utf-8")
