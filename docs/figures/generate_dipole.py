"""Recreate the 20-metre-band dipole comparison in the worked examples."""

from pathlib import Path

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.design import Point, Soil, Voltage, mesh_for, wire


def dipole(height):
    a, b = Point(-0.025, 0, height), Point(0.025, 0, height)
    wires = {
        "left": wire(Point(-5, 0, height), a, radius=0.001),
        "right": wire(b, Point(5, 0, height), radius=0.001),
    }
    return wires, Voltage(minus=a, plus=b)


AZ = np.linspace(0.0, 360.0, 129)
EL = np.linspace(0.0, 90.0, 73)


@torch.no_grad()
def patterns():
    solver = DefaultSolver()
    soil = Soil(epsilon_r=13, conductivity_s_per_m=0.005)
    mesh = mesh_for(*dipole(6), max_length_m=0.25)
    result = []
    for height in (6, 12):
        antenna = solver.solve(*dipole(height), mesh=mesh, ground=soil, frequency_hz=14.2e6)
        surface = antenna.gain(azimuth_deg=AZ[None, :], elevation_deg=EL[:, None])
        angles = np.linspace(0.0, 90.0, 901)
        broadside = antenna.gain(azimuth_deg=90, elevation_deg=angles)
        result.append((surface.numpy(), 10 * np.log10(broadside.numpy())))
    return result


SPIN, TILT = np.deg2rad([24, 20])
SCALE = 8  # Pixels per metre of physical wire and height


def field_radius(gain):
    """Plot field amplitude on the same scale for both antennas at equal accepted power."""
    return 250 * np.sqrt(gain / 6)


def line(points):
    clean = np.asarray(points).round(1) + 0.0  # Collapse the two signs of zero.
    return "M" + " ".join(f"{x:.1f},{y:.1f}" for x, y in clean)


def project(x, y, z):
    """Orthographic projection from above the plane of the dipole."""
    depth = x * np.cos(SPIN) + y * np.sin(SPIN)
    return np.stack(
        (y * np.cos(SPIN) - x * np.sin(SPIN), depth * np.sin(TILT) - z * np.cos(TILT)), axis=-1
    )


def surface(gain):
    az, el = np.radians(AZ[None, :]), np.radians(EL[:, None])
    radius = field_radius(gain)
    x = radius * np.cos(el) * np.cos(az)
    y = radius * np.cos(el) * np.sin(az)
    z = radius * np.sin(el)
    xy = project(x, y, z)
    # A lighter stroke on the far side makes the intersecting lobes easier to see.
    back, front = [], []
    for j in range(0, 128, 4):
        (front if j <= 40 or j >= 105 else back).append(line(xy[:, j]))
    for i in range(2, 72, 3):
        back.append(line(xy[i, 40:106]))
        front.append(line(xy[i, :41]))
        front.append(line(xy[i, 105:]))
    return "".join(back), "".join(front)


def panel(x, height, data, color):
    gain, cut = data
    back, front = surface(gain)
    lines = []
    for a in range(-144, 145, 36):
        lines.extend(
            (
                line([project(a, -144, 0), project(a, 144, 0)]),
                line([project(-144, a, 0), project(144, a, 0)]),
            )
        )
    ground = "".join(lines)
    wire = line((project(-5 * SCALE, 0, 0), project(5 * SCALE, 0, 0)))
    rise = height * SCALE * np.cos(TILT)
    y = 304 - rise
    peak = cut.argmax() / 10
    elevation = np.deg2rad(15)
    radius = field_radius(10 ** (cut[150] / 10))
    ax, ay = project(0, radius * np.cos(elevation), radius * np.sin(elevation))
    sightline = f"M0 0L{ax:.1f} {ay:.1f}"
    return f"""
<g transform="translate({x},0)">
   <text y="44" fill="{color}" font-size="26" font-weight="bold">{height} m above ground</text>
   <g transform="translate(0,304)" stroke-linejoin="round" fill="none">
     <path d="{ground}" stroke="#345369" stroke-opacity=".62"/>
     <path d="M0 0V-{rise:.1f}" stroke="#a2c1d3" stroke-dasharray="4 4" stroke-width="1.6"/>
     <circle r="2" fill="#a2c1d3"/>
   </g>
   <g transform="translate(0,{y:.1f})" fill="none" stroke-linejoin="round">
     <path d="{back}" stroke="{color}" stroke-width="1.1" stroke-opacity=".36"/>
     <path d="{front}" stroke="{color}" stroke-width="1.45" stroke-opacity=".95"/>
     <path d="{wire}" stroke="#ffffff" stroke-width="4.8" stroke-linecap="round"/>
     <path d="{sightline}" stroke="#061a27" stroke-opacity=".7" stroke-width="4.8"/>
     <path d="{sightline}" stroke="#fff" stroke-width="1.9" stroke-dasharray="5 4"/>
     <circle cx="{ax:.1f}" cy="{ay:.1f}" r="6" fill="#f8feff" stroke="#0b2434" stroke-width="2.5"/>
     <circle r="4" fill="#fff" stroke="#142f40" stroke-width="2"/>
   </g>
   <text y="395" fill="#eef8ff" font-size="22" font-weight="bold">{cut[150]:.1f} dBi at 15°</text>
   <text y="426" fill="#bbd0d9" font-size="19">Peak gain {cut.max():.1f} dBi at {peak:g}°</text>
</g>"""


def figure():
    low, high = patterns()
    return f"""<svg xmlns="http://www.w3.org/2000/svg" width="1104" height="454" viewBox="0 0 1104 454" role="img" aria-labelledby="title desc">
<title id="title">Raising a horizontal dipole on the 20-metre band</title>
<desc id="desc">The wireframe shows field strength for equal accepted power above soil. White dots mark 15° elevation broadside to the wire. The broadside peak moves from {low[1].argmax()/10:g} degrees to {high[1].argmax()/10:g} degrees at 14.2 MHz.</desc>
<defs>
  <radialGradient id="sky" cx=".52" cy=".46" r=".64">
    <stop stop-color="#103646"/><stop offset="1" stop-color="#08192b"/>
  </radialGradient>
</defs>
<rect width="1104" height="454" fill="url(#sky)" rx="21"/>
<path d="M552 24V430" stroke="#335264"/>
<g font-family="DejaVu Sans, sans-serif" text-anchor="middle">
{panel(276,6,low,"#ffbb78")}
{panel(828,12,high,"#6af4d7")}
</g>
</svg>
"""


if __name__ == "__main__":
    Path(__file__).with_name("dipole.svg").write_text(figure(), encoding="utf-8")
