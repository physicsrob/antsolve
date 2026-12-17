"""Compare the exact table supplied to NEC with the 1981 SOMNEC printout."""

import csv
import struct

from compatibility.fortran import driver

from .cards import HERE

# Part III p. 154, with the later SOMNEC2D list-directed input reader.
SAMPLE = b"4     .001     10.     1\n"
GROUND = driver.Ground(4.0, 0.001, 10.0)


def samples():
    with (HERE / "ground.tsv").open(encoding="ascii", newline="") as file:
        for row in csv.DictReader(file, delimiter="\t"):
            # AR1(11,10,4) precedes AR2(17,5,4) in the unformatted record.
            base, nr, nt = {"1": (0, 11, 10), "2": (440, 17, 5)}[row["grid"]]
            component = ("ERV", "EZV", "ERH", "EPH").index(row["component"])
            ir, ith = int(row["IR"]) - 1, int(row["ITH"]) - 1
            if not 0 <= ir < nr or not 0 <= ith < nt:
                raise ValueError("ground checkpoint outside grid")
            index = base + ir + nr * (ith + nt * component)
            yield index, (row["real"], row["imag"])


def verify(blob):
    driver.verify_grid(blob, driver.FREE, GROUND)
    for index, expected in samples():
        # Read past the record marker and round the binary numbers to the
        # printed precision. The modern program's text output has fewer digits.
        value = struct.unpack_from("=dd", blob, 4 + index * 16)
        observed = tuple(format(x, ".5E") for x in value)
        if observed != expected:
            raise ValueError(f"ground sample {index} expected {expected}, got {observed}")
