"""Make a portable copy of the checked reports and their numerical comparisons."""

import csv
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from .layout import headers, rnd
from .version import rev

PDFS = {"catalog": "Antsolve-antenna-accuracy.pdf", "brief": "Antsolve-brief.pdf"}
TABLES = {
    "overview": "overview",
    "comparisons": "reconstructed",
    "cylinder-controls": "cylinder-controls",
    "box-comparisons": "box-comparisons",
    "square-comparisons": "square-comparisons",
    "disk-comparisons": "disk-comparisons",
    "sphere-patterns": "sphere-patterns",
    "cube-scattering": "cube-scattering",
    "parallel-rods": "parallel-rods",
    "rod-phasors": "rod-phasors",
    "pickup-signals": "pickup-signals",
    "rod-resonances": "rod-resonances",
    "frequency-search": "frequency-search",
    "rod-cuts": "rod-cuts",
    "length-search": "length-search",
    "rod-feeds": "rod-feeds",
}


def overview_rows(metrics):
    """Keep full precision for analysis and the displayed precision for visible ties."""
    for page, experiment, quantity, count, values, digits, flags in metrics:
        others = flags or "_" * len(headers)
        errors = [rnd(v, digits) if v is not None else None for v in values]
        eligible = [e for e, f in zip(errors, others, strict=True) if e is not None and f == "_"]
        for method, value, flag, error in zip(headers, values, others, errors, strict=True):
            role = {"C": "omitted material", "_": "prediction", "L": "lower bound"}[flag]
            ranked = error is not None and flag == "_" and len(eligible) >= 2
            yield {
                "catalog_page": page,
                "experiment": experiment,
                "quantity": quantity,
                "n": count,
                "statistic": (
                    "RMSE"
                    if experiment == "Two-wire feed"
                    else "MAPE"
                    if quantity == "Frequency, %"
                    else "MAE"
                ),
                "solver": method,
                "role": "absent" if error is None else role,
                "error": value,
                "displayed_error": error,
                "lowest_displayed_error": int(error == min(eligible)) if ranked else None,
            }


def write_overview(folder, metrics):
    rows = list(overview_rows(metrics))
    with (folder / "overview.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def contents(folder):
    """Whitelist all files so working copies and raw browser output stay private."""
    guide = Path(__file__).with_name("contents.md.in").read_text(encoding="utf-8")
    data = {"README.md": guide.replace("@revision@", rev).encode("utf-8")}
    for name in PDFS.values():
        data[name] = (folder / name).read_bytes()
    for name, stem in TABLES.items():
        data["Antsolve-" + name + ".csv"] = (folder / (stem + ".csv")).read_bytes()
    linked = set(re.findall(r"\]\((Antsolve-[^)]+)\)", guide))
    if linked != set(data) - {"README.md"}:
        raise ValueError("the report guide and included files disagree")
    data["SHA256SUMS"] = "".join(
        f"{sha256(blob).hexdigest()}  {name}\n" for name, blob in data.items()
    ).encode("ascii")
    return data


def package(folder):
    data = contents(folder)
    target = folder / "Antsolve-validation.zip"
    with TemporaryDirectory(dir=folder) as temp:
        partial = Path(temp) / target.name
        with ZipFile(partial, "w") as out:
            for name, blob in data.items():
                record = ZipInfo(name)
                record.create_system = 3
                record.external_attr = 0o100644 << 16
                out.writestr(record, blob, compress_type=ZIP_DEFLATED, compresslevel=8)
        with ZipFile(partial) as archive:
            if archive.namelist() != list(data) or any(
                archive.read(k) != v for k, v in data.items()
            ):
                raise ValueError("damaged report archive")
        partial.replace(target)
    return target
