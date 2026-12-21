"""Reproduce four derived monopole impedances and compare frozen predictions."""

from argparse import ArgumentParser
from bisect import bisect
from cmath import exp
import csv
from hashlib import sha256
from math import pi
from pathlib import Path

from experiments.lab.delta.curves import read


HERE = Path(__file__).resolve().parent
FREQUENCY = 599600000
# File identifiers under https://osf.io/download/{id}/ and hashes published
# via OSF API pke4b / Figure7Data. Offsets are in a separate file.
SOURCES = {
    100: (
        "66750e128dfe8900d7cb714c",
        "f923e8b483bef0ad49d02e5b5d21717c77131ef65fbc4fec8981aacc21d04b6e",
    ),
    187: (
        "66750e16993d1500fa0492ed",
        "9c042acc76ec086874e809e94a3d7b30efc0f5589979c351f10dbbe88ba0c18b",
    ),
    300: (
        "66750e147a556800dc07c5a8",
        "16c4740bed3460b341ab93b3ac180e755e367fdb046624fac5c09d58be3aac45",
    ),
    450: (
        "66750e12993d1500f20493c4",
        "430d6160754bc6013088c16bb51c0d163ed07edbebe50f1a5eac5f9e0eee0111",
    ),
    "offset": (
        "66750e19993d1500f5049702",
        "e364038aeeb5e9f7490cf0378b114d4a73d1c8b4f127c859f46aae0f335f5785",
    ),
}
RADII = (100, 187, 300, 450)


def extract(folder):
    def lines(key):
        file, check = SOURCES[key]
        data = (folder / f"{file}.csv").read_bytes()
        if sha256(data).hexdigest() != check:
            raise ValueError(f"check OSF file {file}")
        return data.decode().splitlines()

    table = list(csv.reader(lines("offset")))
    quarter = table[2].index("0.25")
    for i, radius in enumerate(RADII):
        key = table[3 + i]
        if float(key[0]) != radius / 500:
            raise ValueError("wrong ground radius in offsets")
        distance = float(key[quarter])
        text = lines(radius)
        data = csv.reader(text[text.index("BEGIN") + 1 :])
        trace = {int(f): complex(float(a), float(b)) for f, a, b in data}
        x = sorted(trace)
        idx = bisect(x, FREQUENCY)
        f, g = x[idx - 1], x[idx]
        if (f, g) != (599500000, 600000000):
            raise ValueError("wrong bracketing samples")
        raw = trace[f] + (trace[g] - trace[f]) * (FREQUENCY - f) / (g - f)
        shift = exp(4j * pi * FREQUENCY * (distance / 1000) / 299792458)
        result = dict(radius_mm=radius, offset_mm=distance)
        for name, gamma in (("deembed", raw * shift), ("raw", raw), ("reverse", raw / shift)):
            z = 50 * (1 + gamma) / (1 - gamma)
            result[name + "_R"] = f"{z.real:.8f}"
            result[name + "_X"] = f"{z.imag:.8f}"
        yield result


def compare(data, predictions):
    if tuple(int(r["radius_mm"]) for r in data) != RADII:
        raise ValueError("unexpected disk sequence")
    models = {
        (int(r["radius_mm"]), float(r["pin_mm"]), int(r["level"])): complex(
            float(r["R_ohm"]), float(r["X_ohm"])
        )
        for r in predictions
    }
    if len(models) != 10 or max(abs(float(r["balance"])) for r in predictions) > 0.003:
        raise ValueError("check bare disk prediction set")
    z = {r: models[r, 0.625, 1] for r in RADII}
    mesh = max(abs(z[r] - models[r, 0.625, 2]) for r in (100, 450))
    pin = max(abs(z[r] - models[r, 0.5, 1]) for r in RADII)
    print(f"max mesh change {mesh:.5g} Ω, pin change {pin:.5g} Ω")
    for label in ("deembed", "raw", "reverse"):
        obs = {
            int(r["radius_mm"]): complex(float(r[label + "_R"]), float(r[label + "_X"]))
            for r in data
        }
        print(
            label,
            "radius mm, predicted Ω, measured Ω, difference Ω, difference relative to 450 mm Ω",
        )
        errors = {r: z[r] - obs[r] for r in RADII}
        for r in RADII:
            print(r, f"{z[r]:.4f} {obs[r]:.4f} {errors[r]:+.4f} {errors[r] - errors[450]:+.4f}")
        for part in ("real", "imag"):

            def order(values):
                return sorted(values, key=lambda r: getattr(values[r], part))

            worst = max(abs(getattr(d, part)) for d in errors.values())
            print(part, order(z), order(obs), f"max |error| {worst:.5g} Ω")


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--sources", type=Path)
    p.add_argument("--predictions", type=Path, default=HERE / "bare.csv")
    p.add_argument("--write", type=Path)
    args = p.parse_args()
    if args.sources is None and args.write is not None:
        p.error("--write requires local --sources")
    rows = list(extract(args.sources)) if args.sources else read(HERE / "measured.csv")
    if args.write:
        with args.write.open("x", newline="") as f:
            writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    compare(rows, read(args.predictions))


if __name__ == "__main__":
    main()
