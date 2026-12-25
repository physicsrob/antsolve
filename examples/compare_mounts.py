"""Compare stock beam mast positions in the separate and welded drawings."""

if __package__:
    from . import bonded_mount, installed_beam
    from ._comparison import pair_readings, rank_changes
else:
    import bonded_mount
    import installed_beam
    from _comparison import pair_readings, rank_changes


POSITIONS = (-70, 70)
DRAWINGS = ("separate", "welded")
BASELINE = dict(level=2, m=2, order=10, mutual_order=7)
WELDED_MESH = dict(around=12, axial=2)
AXES = {
    "level": ((1, 2, 3), 2),
    "m": ((1, 2, 3), 2),
    "quadrature": (((8, 6), (10, 7), (12, 9)), (10, 7)),
    "around": ((8, 12, 16), 12),
    "axial": ((1, 2, 3), 2),
}


def _score(drawing, position, *, order, mutual_order, **geometry):
    if drawing == "separate":
        port, passive = installed_beam.beam(boom=True, mast_x_mm=position, **geometry)
    elif drawing == "welded":
        port, passive, _ = bonded_mount.beam(position, **geometry)
    else:
        raise ValueError(f"unknown drawing: {drawing!r}")
    solution = installed_beam.solve(port, passive, order=order, mutual_order=mutual_order)
    # Mismatch cancels in the difference between realized gains.
    wanted, other = installed_beam.directional_results(solution, 0, (0, 135))
    return (wanted - other).item()


def _read(drawing, settings):
    if drawing == "welded":
        settings = WELDED_MESH | settings
    return [_score(drawing, position, **settings) for position in POSITIONS]


def compare():
    """Return the rank, witness drawings, and signed extrema of +70 minus -70 mm."""
    baseline = {drawing: _read(drawing, BASELINE) for drawing in DRAWINGS}
    refinements = {}
    for axis, (levels, center) in AXES.items():
        refinements[axis] = grid = {}
        for level in levels:
            readings = baseline.copy()
            if level != center:
                changes = (dict(zip(("order", "mutual_order"), level))
                           if axis == "quadrature" else {axis: level})
                drawings = ("welded",) if axis in WELDED_MESH else DRAWINGS
                for drawing in drawings:
                    readings[drawing] = _read(drawing, BASELINE | changes)
            pairs = pair_readings({
                position: [(drawing, readings[drawing][i]) for drawing in DRAWINGS]
                for i, position in enumerate(POSITIONS)
            })
            grid[level] = {drawing: values[2] for drawing, values in pairs.items()}
    return rank_changes(POSITIONS, refinements, practical_margin=0.3, numerical_margin=0.2)


def main():
    import torch

    torch.set_num_threads(1)
    status, witnesses, by_drawing = compare()
    print("Wanted (0°) minus 135° gain. Signed change from -70 to +70 mm.")
    for drawing, (result, low, high) in by_drawing.items():
        pick = f"{result:+d} mm" if result in POSITIONS else result
        print(f"{drawing} | {pick} | {low[2]:+.3f} dB at {low[:2]} "
              f"to {high[2]:+.3f} dB at {high[:2]}")
    pick = f"{status:+d} mm" if status in POSITIONS else status
    print(f"Across drawings | {pick} | {', '.join(witnesses)}")


if __name__ == "__main__":
    main()
