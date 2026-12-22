"""Keep clipped nulls in the error budget without treating −50 dBsm as an exact datum."""

import csv
from io import StringIO
from math import isclose, log10, pi

from .engines import HERE
from .polyethylene import ANGLES
from ..paired.report import require, table

TARGET = HERE / "cube.csv"


def data():
    measured = table(HERE / "eyraud.csv", "figure", "angle")
    model = table(HERE / "polyethylene.csv", "figure", "angle", "divisions", "epsilon")
    require(len(model) == 6 * len(measured) == 6 * len(ANGLES) * 3, "cube stations")
    for r in model.values():
        a = complex(float(r["amplitude_re"]), float(r["amplitude_im"]))
        require(
            isclose(
                float(r["rcs_dBsm"]), 10 * log10(4 * pi * abs(a) ** 2), abs_tol=1e-9
            ),
            r,
        )
        require(float(r["residual"]) < 1e-9 and r["order"] == "12", r)
    for fig in ("6", "7", "8"):
        for angle in ANGLES:
            key = (fig, str(angle))
            r = measured[key]

            def predict(n=8, eps=2.3):
                return float(model[(*key, str(n), str(eps))]["rcs_dBsm"])

            obs, cdm = r["measured_dBsm"], r["CDM_dBsm"]
            null = fig == "8" and angle == 0
            clipped = fig == "8" and angle == -10
            require((obs == "<-50") == clipped and (cdm == "<-50") == null, key)
            if null:
                # The symmetry plane forces a zero. Its finite numerical
                # amplitude, far below the plot, is not a physical estimate.
                require(max(predict(4), predict(6), predict()) < -100, "cube symmetry")
            yield dict(
                figure=fig,
                incidence_deg=90 if fig == "6" else 30,
                rotation_deg=0 if fig == "6" else -45,
                polarization="cross" if fig == "8" else "co",
                receiver_deg=angle,
                measured_dBsm=obs,
                authors_CDM_dBsm=cdm,
                default_kernel_dBsm="<-50" if null else f"{predict():.3f}",
                kernel_6_per_side_dBsm="<-50" if null else f"{predict(6):.3f}",
                kernel_eps_2_18_dBsm="<-50" if null else f"{predict(eps=2.18):.3f}",
                kernel_eps_2_42_dBsm="<-50" if null else f"{predict(eps=2.42):.3f}",
                kernel_eps_2_35_dBsm="<-50" if null else f"{predict(eps=2.35):.3f}",
            )


def csv_text():
    out = StringIO()
    data_rows = list(data())
    writer = csv.DictWriter(out, fieldnames=list(data_rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data_rows)
    return out.getvalue()
