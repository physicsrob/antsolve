"""Near-field, radiation, ground-wave and normalized gain tables."""

from ..kernels import NEC2
from ..pattern import field_columns, phase_deg


def pattern(obs, wavelength):
    distance = obs.grid.distance
    mag, phase, offset = field_columns(obs.values, wavelength, distance)
    yield "\n\n\n" + " " * 48 + "- - - RADIATION PATTERNS - - -" + (
        "" if distance >= 1e-20 else "\n"
    )
    if distance >= 1e-20:
        yield " " * 54 + f"RANGE={distance:13.6E} METERS"
        yield " " * 54 + f"EXP(-JKR)/R={1/distance:12.5E} AT PHASE{offset:7.2f} DEGREES\n\n"
    label = "- DIRECTIVE" if obs.grid.directive else "    - POWER"
    yield f"  - - ANGLES - -       {label} GAINS -       - - - POLARIZATION - - -    - - - E(THETA) - - -    - - - E(PHI) - - -"
    labels = "VERT.   HOR. " if obs.grid.vertical_horizontal else "MAJOR   MINOR"
    yield f"  THETA     PHI        {labels}   TOTAL      AXIAL     TILT   SENSE     MAGNITUDE    PHASE      MAGNITUDE    PHASE "
    yield " DEGREES  DEGREES       DB      DB      DB        RATIO     DEG.              VOLTS/M    DEGREES      VOLTS/M    DEGREES"
    gains = obs.pattern
    first, second, total = gains.first_db, gains.second_db, gains.total_db
    axial, tilt, sense = gains.axial_ratio, gains.tilt_deg, gains.sense
    points = () if obs.grid.average_only else obs.points
    for i, (theta, phi) in enumerate(points):
        row = (
            f" {theta:7.2f}{phi:9.2f}   {first[i]:8.2f}{second[i]:8.2f}{total[i]:8.2f}"
            f"{axial[i]:11.5f}{tilt[i]:9.2f}  {sense[i]:6}"
            f"{mag[i,0]:15.5E}{phase[i,0]:9.2f}{mag[i,1]:15.5E}{phase[i,1]:9.2f}"
        )
        if len(row) != 120:
            raise ValueError("far-field row overflow")
        yield row
    if obs.grid.average:
        average, area = gains.average_gain, gains.solid_angle_sr / NEC2.pi
        yield f"\n\n   AVERAGE POWER GAIN={average:12.5E}       SOLID ANGLE USED IN AVERAGING=({area:7.4f})*PI STERADIANS.\n\n"

    if obs.grid.normalization:
        yield from _normalized(obs)


def _normalized(obs):
    """RDPAT fills up to three vertical groups, with shorter groups on the right."""
    labels = (" MAJOR AXIS ", " MINOR AXIS ", "   VERTICAL ", " HORIZONTAL ", "      TOTAL ")
    yield "\n\n" + " " * 37 + "- - - - NORMALIZED GAIN - - - -\n"
    yield " " * 37 + labels[obs.grid.normalization - 1] + "GAIN"
    yield " " * 38 + f"NORMALIZATION FACTOR ={obs.pattern.normalization_db:9.2f} DB\n"
    yield "    - - ANGLES - -      GAIN           - - ANGLES - -      GAIN           - - ANGLES - -      GAIN"
    yield "    THETA     PHI        DB            THETA     PHI        DB            THETA     PHI        DB"
    yield "   DEGREES  DEGREES                   DEGREES  DEGREES                   DEGREES  DEGREES"
    values = obs.pattern.normalized_db
    n, extra = divmod(len(values), 3)
    heights = [n + int(j < extra) for j in range(3)]
    for row in range(heights[0]):
        groups = []
        index = row
        for count in heights:
            if row < count:
                j, i = divmod(index, obs.grid.counts[0])
                theta = obs.grid.start[0] + i * obs.grid.step[0]
                phi = obs.grid.start[1] + j * obs.grid.step[1]
                cell = f" {theta:9.2f}{phi:9.2f} {values[index]:9.2f}"
                if len(cell) != 29:
                    raise ValueError("normalized gain row overflow")
                groups.append(cell)
            index += count
        yield "      ".join(groups)


def ground_wave(obs):
    yield "\n\n\n" + " " * 29 + "- - - RADIATED FIELDS NEAR GROUND - - -\n"
    yield "        - - - LOCATION - - -          - - E(THETA) - -        - - E(PHI) - -        - - E(RADIAL) - -"
    yield "       RHO      PHI         Z            MAG      PHASE         MAG      PHASE         MAG      PHASE"
    yield "     METERS   DEGREES    METERS        VOLTS/M   DEGREES      VOLTS/M   DEGREES      VOLTS/M   DEGREES\n"
    for (rho, phi, z), values in zip(obs.points, obs.values, strict=True):
        row = f"   {rho:9.2f}  {phi:7.2f}  {z:9.2f} "
        row += "".join(f"   {abs(v):11.4E}  {float(phase_deg(v)):7.2f}" for v in values)
        if len(row) != 102:
            raise ValueError("ground-wave row overflow")
        yield row


def near(obs):
    name, prefix, units = (
        ("ELECTRIC", "E", "VOLTS/M") if obs.grid.kind == "NE" else ("MAGNETIC", "H", " AMPS/M")
    )
    yield "\n\n\n" + " " * 35 + f"- - - NEAR {name} FIELDS - - -\n"
    yield " " * 12 + "-  LOCATION  -" + " " * 21 + (" " * 15).join(
        f"-  {prefix}{a}  -" for a in "XYZ"
    )
    yield "        X          Y          Z          MAGNITUDE   PHASE      MAGNITUDE   PHASE      MAGNITUDE   PHASE"
    yield "      METERS     METERS     METERS        " + "      ".join([units + "   DEGREES"] * 3)
    for point, values in zip(obs.points, obs.values, strict=True):
        row = "  " + "".join(f"  {x:9.4f}" for x in point) + " "
        row += "".join(f"   {abs(v):11.4E}  {float(phase_deg(v)):7.2f}" for v in values)
        if len(row) != 105:
            raise ValueError("near-field row overflow")
        yield row


