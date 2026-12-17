"""Read the 1981 Part II scan from its original bilevel pixels and verify every page."""

import argparse
import os
from pathlib import Path
import subprocess
import tempfile

from compatibility.fortran.build import digest, sha
from . import CARD, CELLS, LISTING, PDF, ROWS, SOURCES, SPLIT, blocks, glyphs


def bitmap(folder, number):
    """pdfimages gives the original pixels. Rendering at nominal DPI introduces resampling."""
    import numpy as np

    (path,) = folder.glob(f"scan-{number:03}-*.pbm")
    with path.open("rb") as f:
        if f.readline().strip() != b"P4":
            raise ValueError("expected raw PBM")
        width, height = map(int, f.readline().split())
        if width != 1728 or not 1900 <= height <= 2400:
            raise ValueError(f"unexpected raster dimensions on page {number}")
        packed = np.frombuffer(f.read(), dtype=np.uint8).reshape(height, width // 8)
    return np.unpackbits(packed, axis=1)


def baselines(ink, x, start, n):
    """One local maximum for each printed row, independently in each gutter."""
    import numpy as np
    from scipy.ndimage import gaussian_filter1d
    from scipy.signal import find_peaks

    signal = ink[:, x - 29 : x + 30].sum(1).astype(float)
    peaks, _ = find_peaks(gaussian_filter1d(signal, 5), height=0.68, distance=20)
    peaks = peaks[(peaks > 110) & (peaks < len(signal) - 110)]
    offset = np.abs(peaks - start).argmin()
    line = peaks[offset : offset + n]
    if (
        len(line) != n
        or abs(line[0] - start) > 2
        or np.any((np.diff(line) > 36) | (np.diff(line) < 20))
    ):
        raise ValueError(f"lost a row near ({x}, {start})")
    return line


def smooth(x):
    """Remove stray marks and isolated narrow numerals from the margin estimate."""
    import numpy as np
    from scipy.ndimage import gaussian_filter1d, median_filter

    center = gaussian_filter1d(median_filter(x, 5, mode="reflect"), 1.6, mode="nearest")
    return gaussian_filter1d(np.where(abs(center - x) > 2.7, center, x), 1.9, mode="nearest")


def centers(ink, b):
    """Fit the 85-column grid to a skewed and slightly curved line-printer page.

    Distance between the two units digits is 80 columns, about 1176 pixels.
    Start with measured ends for each row, then use the phase of the periodic
    ink pattern to refine each character's center. The phases are averaged as
    complex values so they stay continuous across the cut at half a cell.
    """
    import numpy as np
    from scipy.ndimage import gaussian_filter

    n = b.count
    left = baselines(ink, b.x - 1176, b.y_left, n)
    right = baselines(ink, b.x, b.y_right, n)
    edge = b.x + np.arange(-66, 67)
    marks = ink[(right[:, None] + np.arange(-10, 11))[:, :, None], edge].sum(1)
    last = np.argmax(marks.cumsum(1) > marks.sum(1, keepdims=True) * 0.979, axis=1)
    xr = smooth(edge[last] - 4.0)
    if n <= 2:  # a trailing dash on the last record affects single-line estimates
        xr[:] = b.x + 2.0

    offsets = np.arange(-1240, 10)
    x = offsets + np.rint(xr).astype(int)[:, None]
    y = np.rint(right[:, None] + (offsets / 1176.0) * (right - left)[:, None]).astype(int)
    vertical = np.arange(-10, 11)
    pixels = ink[y[:, :, None] + vertical, x[:, :, None]]
    columns = pixels.sum(2)
    first = np.argmax(columns.cumsum(1) > columns[:, :73].sum(1, keepdims=True) * 0.019, axis=1)
    xl = x[np.arange(n), first] + 4.0
    numbers = np.arange(n) + b.number
    xl += 14.7 * ((numbers >= 10).astype(int) + (numbers >= 100).astype(int))
    xl = smooth(np.clip(xl, xr - 1187.0, xr - 1165.0))
    pitch = (xr - xl) / 80
    fractional = (x - xr[:, None]) / pitch[:, None]
    bins = np.clip(np.rint(fractional).astype(int) + 84, 0, 84) + np.arange(n)[:, None] * CELLS

    def phase(signal, scale, period):
        def components(values):
            total = np.bincount(bins.ravel(), weights=values.ravel(), minlength=n * CELLS)
            return gaussian_filter(total.reshape(n, CELLS), scale, mode="constant")

        average = components(signal.real) + 1j * components(signal.imag)
        return np.angle(average) * period / (2 * np.pi)

    dx = phase(columns * np.exp(2j * np.pi * fractional), (2.1, 3.4), 14.7)
    dy = phase(pixels @ np.exp(2j * np.pi * vertical / 28.0), (0.95, 3.0), 28.0)
    col = np.arange(-84, 1)
    cx = xr[:, None] + col * pitch[:, None] + np.clip(dx, -5.7, 5.7)
    cy = right[:, None] + (col / 80) * (right - left)[:, None] + np.clip(dy, -3.0, 3.0)
    return np.rint(cx).astype(int), np.rint(cy).astype(int)


def features(ink, b):
    """Return the active cell numbers and their 12 x 8 smoothed ink samples."""
    import numpy as np

    x, y = centers(ink, b)
    pixels = ink[
        y.ravel()[:, None, None] + np.arange(-11, 12)[:, None],
        x.ravel()[:, None, None] + np.arange(-7, 8),
    ]
    active = np.flatnonzero(pixels[:, :, 2:-2].sum((1, 2)) >= 3)
    v = np.pad(pixels[active], ((0, 0), (2, 2), (2, 2)))
    v = v[:, 1:-1] + 2 * v[:, 2:] + v[:, :-2]
    v = v[:, :, 1:-1] + 2 * v[:, :, 2:] + v[:, :, :-2]
    return active + (b.row - 1) * CELLS, v[:, 1::2, 1::2].reshape(len(active), 96)


def classify(active, features):
    """Fit a fourth-degree polynomial kernel to the proofread glyphs in this PDF."""
    import numpy as np

    samples = {k: ord(c) for k, c, _ in glyphs("font")}
    positions = np.array(sorted(samples))
    indices = np.searchsorted(active, positions)
    if not np.array_equal(active[indices], positions):
        raise ValueError("calibration points outside detected characters")
    known = np.array([samples[k] for k in positions], dtype=np.uint8)
    alphabet = np.unique(known)
    pixels = features.astype(float)
    pixels /= np.linalg.norm(pixels, axis=1, keepdims=True)
    anchors = pixels[indices]

    def kernel(x):
        similarity = x @ anchors.T
        similarity *= similarity
        similarity *= similarity
        return similarity

    gram = kernel(anchors)
    gram.flat[:: len(anchors) + 1] += 0.01
    weights = np.linalg.solve(gram, (known[:, None] == alphabet).astype(float))
    output = np.full(ROWS * CELLS, ord(" "), dtype=np.uint8)
    for start in range(0, len(active), 2048):
        section = slice(start, start + 2048)
        scores = kernel(pixels[section]) @ weights
        output[active[section]] = alphabet[scores.argmax(1)]
    output[positions] = known
    for k, c, observed in glyphs("corrections"):
        if k in samples or chr(output[k]) != observed:
            raise ValueError(f"unexpected reading at row {k//CELLS+1}, cell {k%CELLS+1}")
        output[k] = ord(c)
    return [row.tobytes().decode("ascii") for row in output.reshape(ROWS, CELLS)]


def verify(lines):
    """Check both printed numbers, the two-letter tag and the exact bytes on every page."""
    if len(lines) != ROWS:
        raise ValueError("wrong number of source lines")
    for b in blocks():
        for row, number in b.addresses():
            line = lines[row - 1]
            if (
                len(line) != CELLS
                or line[:6] != f"{number:5} "
                or line[78:] != f" {b.tag} {number:3}"
            ):
                raise ValueError(f"unexpected margin at PDF page {b.page}, row {row}")
        if sha(records(lines[b.row - 1 : b.row + b.count - 1])) != b.sha256:
            raise ValueError(f"transcription differs on PDF page {b.page}")
    if sha(records(lines)) != LISTING:
        raise ValueError("unexpected full transcription")
    source = [s[CARD].rstrip() for s in lines]
    result = {"nec": records(source[:SPLIT]), "somnec": records(source[SPLIT:])}
    if {name: sha(data) for name, data in result.items()} != SOURCES:
        raise ValueError("unexpected fixed-form cards")
    return result


def records(lines):
    return ("\n".join(lines) + "\n").encode("ascii")


def extract(pdf, directory):
    if digest(pdf) != PDF:
        raise ValueError("expected the 443-page January 1981 Part II scan")
    directory.mkdir(parents=True)
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        folder = Path(tmp)
        subprocess.run(["pdfimages", "-p", pdf, folder / "scan"], check=True, timeout=180)
        samples = [features(bitmap(folder, b.page), b) for b in blocks()]
    import numpy as np

    columns, pixels = zip(*samples)
    lines = classify(np.concatenate(columns), np.vstack(pixels))
    source = verify(lines)
    (directory / "listing.txt").write_bytes(records(lines))
    for name, data in source.items():
        (directory / f"{name}.f").write_bytes(data)
    return source


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ.setdefault(variable, "1")
    for name, source in extract(args.pdf, args.output).items():
        print(f"{name}.f   {len(source.splitlines())} lines   {sha(source)}")
