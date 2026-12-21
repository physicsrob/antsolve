"""Check repeatability of graph readings without a solver or curve fit."""

from csv import DictReader
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).parent
MHZ_PER_UNIT = 299.792458 / 0.2032


@dataclass(frozen=True)
class Sample:
    part: str
    x: float
    y: float
    dx: float
    dy: float


def read(path):
    with path.open() as f:
        return [
            Sample(
                r["component"],
                float(r["length_over_lambda"]),
                float(r["read_mS"]),
                float(r.get("dx", 0)),
                float(r.get("dy_mS", 0)),
            )
            for r in DictReader(f)
            if r["source"] == "measurement" or path.stem == "trace"
        ]


def zero(samples):
    """Linear interpolant on the descending B flank, with coordinate allowances."""
    data = [p for p in samples if p.part == "B"]
    dx, dy = max(p.dx for p in data), max(p.dy for p in data)

    def find(target):
        for left, right in zip(data, data[1:]):
            if left.y >= target > right.y:
                return left.x + (right.x - left.x) * (left.y - target) / (left.y - right.y)
        raise ValueError("No descending crossing")

    return find(0), find(dy) - dx, find(-dy) + dx


def check_pairs(description, pairs):
    errors = []
    for p, q in pairs:
        x, y = abs(p.x - q.x), abs(p.y - q.y)
        if p.part != q.part or x > p.dx + q.dx or y > p.dy + q.dy:
            raise ValueError(f"Check marker correspondence {p} {q}")
        errors.append((x, y))
    mx, my = map(max, zip(*errors))
    print(f"{description}, {len(errors)} pairs, max |Δx| {mx:.5f}, |Δy| {my:.3f} mS")


def main():
    plots = {
        name: read(HERE / (name + ".csv")) for name in ("burke", "miller_burke", "jiao", "trace")
    }
    for name, samples in plots.items():
        x, low, high = zero(samples)
        print(
            f"{name:13s} B zero {x:.5f} [{low:.5f}, {high:.5f}], "
            f"{x * MHZ_PER_UNIT:.2f} MHz [{low * MHZ_PER_UNIT:.2f}, {high * MHZ_PER_UNIT:.2f}]"
        )
    # Same order in both printings, with one additional early B dot in 1989.
    reference = [p for p in plots["burke"] if p.x > 0.25]
    check_pairs("1989 vs 1991", zip(reference, plots["miller_burke"], strict=True))
    previous = read(HERE.parent.parent / "physics" / "jacket" / "jiao.csv")
    # Match by visible symbol in our larger set. Preserve the omitted points
    # of the earlier table, which sampled only the central part of Figure 7.
    matching = [plots["jiao"][i] for i in (2, 3, 4, 6, 7, 8, 14, 15, 16, 17, 18, 19)]
    check_pairs("Jiao vs earlier reading", zip(previous, matching, strict=True))
    print("Burke to Jiao, B near the zero")
    a = [p for p in plots["burke"] if p.part == "B" and 0.42 < p.x < 0.47]
    b = [p for p in plots["jiao"] if p.part == "B" and 0.42 < p.x < 0.47]
    for p, q in zip(a, b, strict=True):
        print(f"{p.x:.5f} {p.y:+.3f} -> {q.x:.5f} {q.y:+.3f}, Δx {q.x - p.x:+.5f}")


if __name__ == "__main__":
    main()
