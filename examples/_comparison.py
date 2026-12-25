"""Keyed comparisons for the beam and feeder examples."""

from math import isfinite


def pair_readings(alternatives):
    """Pair two named alternatives on one axis and level.

    Supply an ordered mapping from name to iterable of (physical key, reading)
    rows. The keys can include frequency, direction and build. Return one
    (first, second, second minus first) tuple per key, preserving complex values.
    Compare readings in the same units and at the same reference plane.
    """
    if len(alternatives) != 2:
        raise ValueError("supply two named alternatives")

    grids = []
    for rows in alternatives.values():
        grid = {}
        for key, reading in rows:
            if key in grid:
                raise ValueError(f"duplicate reading key {key!r}")
            grid[key] = reading
        grids.append(grid)

    first, second = grids
    if not first or first.keys() != second.keys():
        raise ValueError(
            f"unmatched or empty grid: first only {first.keys() - second.keys()!r}, "
            f"second only {second.keys() - first.keys()!r}"
        )
    return {key: (value, second[key], second[key] - value) for key, value in first.items()}


def rank_changes(alternatives, refinements, *, practical_margin, numerical_margin):
    """Rank signed real changes from matched refinement grids.

    Pass (first, second) names and {axis: {level: {physical_key: change}}}.
    Positive changes favor second. Use at least three distinct levels per axis,
    varying one setting per axis. Margins are absolute and in the change's
    units. The numerical margin bounds the full sampled span at each key.
    A win requires every change there to clear the practical margin. This
    describes the supplied samples and does not estimate continuous extrema.

    Return (status, witness_keys, by_key). Each per-key result contains its
    status and the (axis, level, change) triples at its minimum and maximum.
    """
    first, second = alternatives
    if first == second or {first, second} & {"too close", "unresolved", "physical reversal"}:
        raise ValueError("supply distinct alternative names outside the status labels")
    if any(not isfinite(margin) or margin < 0 for margin in (practical_margin, numerical_margin)):
        raise ValueError("margins must be finite and nonnegative")
    if not refinements or any(not levels for levels in refinements.values()):
        raise ValueError("supply at least one level on each refinement axis")

    enough = all(len(levels) >= 3 for levels in refinements.values())
    samples = {}
    for axis, levels in refinements.items():
        for level, changes in levels.items():
            if not samples:
                samples = {key: [] for key in changes}
            if not samples or samples.keys() != changes.keys():
                raise ValueError(f"unmatched or empty refinement grid at {(axis, level)!r}")
            for key, change in changes.items():
                if isinstance(change, complex) or not isfinite(change):
                    raise ValueError(f"expected a finite real change at {(key, axis, level)!r}")
                samples[key].append((axis, level, change))

    by_key = {}
    for key, rows in samples.items():
        low = min(rows, key=lambda row: row[2])
        high = max(rows, key=lambda row: row[2])
        minimum, maximum = low[2], high[2]
        status = "unresolved"
        sign_flip = minimum < 0 < maximum
        if enough and not sign_flip and maximum - minimum <= numerical_margin:
            if minimum > practical_margin:
                status = second
            elif maximum < -practical_margin:
                status = first
            elif minimum >= -practical_margin and maximum <= practical_margin:
                status = "too close"
        by_key[key] = status, low, high

    unresolved = tuple(key for key, (status, _, _) in by_key.items() if status == "unresolved")
    if unresolved:
        return "unresolved", unresolved, by_key
    winners = {status for status, _, _ in by_key.values()} - {"too close"}
    if winners == {first, second}:
        return "physical reversal", tuple(
            key for key, (status, _, _) in by_key.items() if status in winners
        ), by_key
    close = tuple(key for key, (status, _, _) in by_key.items() if status == "too close")
    if close:
        return "too close", close, by_key
    winner = winners.pop()
    limiting = min(
        by_key, key=lambda key: by_key[key][1][2] if winner == second else -by_key[key][2][2]
    )
    return winner, (limiting,), by_key
