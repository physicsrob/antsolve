"""Material inputs and heights (mm) registered in ../solvers/default/ground-protocol.md."""

MEDIA = {"soil": (13.0, 0.005), "dry": (4.0, 0.001), "conductive": (81.0, 5.0)}
ADDITIONAL = (
    (55, "dry"),
    (55, "conductive"),
    (175, "dry"),
    (175, "soil"),
    (470, "dry"),
    (470, "conductive"),
    (900, "soil"),
    (900, "conductive"),
)
