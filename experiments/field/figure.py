"""Draw the example wall in plan and show the actual 8 by 16 front mesh."""

from pathlib import Path

from .wall.control import A, FRONT, HEIGHT, THICKNESS, WIDTH, xcuts

FILE = Path(__file__).resolve().parents[2] / "docs/figures/feeder-wall.svg"


def diagram():
    # Plan at 450 px/m, face at 120 px/m. Only the two wire radii are exaggerated.
    plan, face = 450, 120
    mid, front = 298, 159
    width, depth = WIDTH * plan, THICKNESS * plan
    left, back = mid - width / 2, front - depth
    near, far = (front + plan * (FRONT - y) for y in (A, -A))
    top = 54
    height = HEIGHT * face
    cuts = [748 + x * face for x in xcuts(8, "center")]
    rows = [top + j * height / 16 for j in range(17)]
    edges = [f"M{x:.2f} {top}v{height:g}" for x in cuts]
    edges += [f"M{cuts[0]:g} {z:g}h{WIDTH * face:g}" for z in rows]
    for i, (x, y) in enumerate(zip(cuts, cuts[1:])):
        for j, (z, w) in enumerate(zip(rows, rows[1:])):
            a, b = (x, y) if (i + j) % 2 else (y, x)
            edges.append(f"M{a:.2f} {z:g}L{b:.2f} {w:g}")
    return f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 910 395" role="img" aria-labelledby="title description">
  <title id="title">A ladder line beside a finite wall</title>
  <desc id="description">A plan view shows two wires on 50 mm centres with 200 mm clearance from the near face of a 150 mm thick wall. The wall is 1.2 m wide and 2.4 m tall. The facing triangles are narrower near the wires.</desc>
  <rect width="910" height="395" rx="12" fill="#f3f7fa"/>
  <g font-family="DejaVu Sans, sans-serif" fill="#153448" font-size="16">
    <g font-weight="bold" font-size="19">
      <text x="28" y="32">Looking down the line</text>
      <text x="748" y="32" text-anchor="middle">Wall facing the line</text>
    </g>
    <path d="M623 22V372" stroke="#c2d5df"/>
    <rect x="{left:g}" y="{back:g}" width="{width:g}" height="{depth:g}" rx="1" fill="#bce5da" stroke="#146958" stroke-width="1.5"/>
    <text x="{mid}" y="131" font-weight="bold" text-anchor="middle" fill="#105744">Dielectric wall</text>
    <path d="M28 64V85M568 64V85M28 72H568M574 91.5H594M574 159H594M586 91.5V159" fill="none" stroke="#526e7d" stroke-width="1.4"/>
    <text x="{mid}" y="63" text-anchor="middle">1.2 m</text>
    <text transform="translate(606 125) rotate(-90)" text-anchor="middle" font-size="14">150 mm</text>
    <path d="M{mid} {front}V297" stroke="#809aa8" stroke-dasharray="3 4"/>
    <g fill="#bb451c" stroke="#76300c" stroke-width="1">
      <circle cx="{mid}" cy="{near:.2f}" r="5"/><circle cx="{mid}" cy="{far:.2f}" r="5"/>
    </g>
    <path d="M305 {near:.2f}H440M430 {front}V{near:.2f}M419 {front + 1}H441" stroke="#526e7d" stroke-width="1.4" fill="none"/>
    <text x="443" y="201">200 mm</text>
    <text x="443" y="222" fill="#496172">air gap</text>
    <path d="M192 233H245L289 {near:.2f}M192 288H245L289 {far:.2f}" stroke="#a33814" fill="none" stroke-width="1.6"/>
    <text x="28" y="254" font-weight="bold">Two wires</text>
    <text x="28" y="276">50 mm on centre</text>
    <text x="28" y="327">The nearer wire runs 200 mm from the front face.</text>
    <text x="28" y="351">Both wires are 2 mm in diameter, enlarged here.</text>
    <text x="28" y="375" fill="#496172" font-size="14">The views use different scales.</text>
    <rect x="{cuts[0]:g}" y="{top}" width="{WIDTH * face:g}" height="{height:g}" fill="#c7e8df"/>
    <path d="{" ".join(edges)}" fill="none" stroke="#317565" stroke-width="0.78"/>
    <path d="M831 54H852M831 342H852M843 54V342" fill="none" stroke="#526e7d" stroke-width="1.4"/>
    <text transform="translate(865 198) rotate(-90)" text-anchor="middle">2.4 m</text>
    <text x="765" y="373" text-anchor="middle" font-size="15">Finer opposite the wires</text>
  </g>
</svg>
'''


if __name__ == "__main__":
    FILE.write_text(diagram(), encoding="utf-8")
