"""Do two renderings admit common marker positions up to one change in x?"""

from functools import lru_cache
from statistics import median

from ..delta.curves import HERE, read


def part(name, component, scale=1, *, paper=None):
    path = paper if name == "peters" else HERE.parent / "fixture" / f"{name}.csv"
    return [
        (
            float(row["length_over_lambda"]) / scale,
            float(row["read_mS"]),
            float(row["dx"]) / scale,
            float(row["dy_mS"]),
        )
        for row in read(path)
        if row["component"] == component
    ]


def align(a, b, *, horizontal=False):
    """Longest order-preserving matches with overlapping ordinate intervals."""

    @lru_cache(None)
    def suffix(i, j):
        if i == len(a) or j == len(b):
            return {()}
        choices = suffix(i + 1, j) | suffix(i, j + 1)
        overlap = abs(a[i][0] - b[j][0]) <= a[i][2] + b[j][2]
        if (overlap or not horizontal) and abs(a[i][1] - b[j][1]) <= a[i][3] + b[j][3]:
            choices.update(((i, j), *tail) for tail in suffix(i + 1, j + 1))
        n = max(map(len, choices))
        return {c for c in choices if len(c) == n}

    (matching,) = suffix(0, 0)
    return [(a[i], b[j]) for i, j in matching]


def combined(factor, *, paper=None):
    """Intersect boxes for repeated markers. Keep every unmatched marker."""
    result = []
    for component in "GB":
        first = part("burke" if paper is None else "peters", component, paper=paper)
        chains = [[point] for point in first]
        for name in ("burke", "miller_burke", "jiao"):
            if name == "burke" and paper is None:
                continue
            other = part(name, component, factor if name == "jiao" else 1)
            matches = align(first, other, horizontal=True)
            links = {b: a for a, b in matches}
            for point in other:
                if point in links:
                    chains[first.index(links[point])].append(point)
                else:
                    chains.append([point])
        for chain in chains:
            left = max(x - dx for x, _, dx, _ in chain)
            right = min(x + dx for x, _, dx, _ in chain)
            low = max(y - dy for _, y, _, dy in chain)
            high = min(y + dy for _, y, _, dy in chain)
            assert left < right and low < high
            result.append(
                (
                    component == "B",
                    (left + right) / 2,
                    (low + high) / 2,
                    (right - left) / 2,
                    (high - low) / 2,
                )
            )
    assert len(result) == (28 if paper is None else 41)
    return result


def limits(pairs):
    factors, offsets = [], []
    for (x, _, dx, _), (y, _, dy, _) in pairs:
        factors.append(((y - dy) / (x + dx), (y + dy) / (x - dx)))
        offsets.append((y - x - dy - dx, y - x + dy + dx))

    def common(intervals):
        return max(left for left, _ in intervals), min(right for _, right in intervals)

    return common(factors), common(offsets)


def main():
    for name in ("miller_burke", "jiao"):
        all_pairs = []
        for component in "GB":
            pairs = align(part("burke", component), part(name, component))
            all_pairs.extend(pairs)
            print(name, component, len(pairs), "matches")
            print("Median x shift", median(b[0] - a[0] for a, b in pairs))
        factors, offsets = limits(all_pairs)
        print("Common factors", *factors, "common offsets", *offsets)
        print(
            "Pairs disjoint at zero shift",
            sum(abs(a[0] - b[0]) > a[2] + b[2] for a, b in all_pairs),
        )


if __name__ == "__main__":
    main()
