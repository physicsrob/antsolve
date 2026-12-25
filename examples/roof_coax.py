"""Compare two 435 MHz coax routes with the same fixed roof and source case.

Run with `python -m examples.roof_coax`. The shield exterior is continuous
PEC with impressed voltage bands. The ideal TEM interior and illustrative
series choke enter through the circuit coupling. Phasors use exp(+j omega t)
and peak amplitudes. Results describe this model at the chosen mesh.
"""

from argparse import ArgumentParser
from math import pi, sqrt

import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import coax, coax_roof
from antsolve.solvers.joint.types import ETA, K_PER_HZ

FREQUENCY_HZ = 435e6
VOLTAGE = 1.0
SOURCE_OHM = 50.0
LINE_OHM = 50.0
EPSILON_R = 2.1
BOND_OHM = 0.0
AVAILABLE_POWER_W = VOLTAGE**2 / (8 * SOURCE_OHM)
ROUTES = (-1, 1)
CHOKES_OHM = (0, 500 + 200j)
AZIMUTH_DEG = tuple(range(0, 360, 15))
REFINED = dict(around=16, divisions=6, rings=3, vertical=2, whip_axial=24,
               shield_axial=40, case_axial=8, port_panels=4, order=10)


def geometry(route, *, detour=0.060, **mesh):
    """Use the same three bands for both loads. The detour is in metres."""
    return coax_roof(route=route, detour=detour, choke=True, **mesh)


def shield_rings(roof):
    """Indices at the underside bond and 30 mm down, matched by depth."""
    underside = roof.shield.centers[0, 2]
    return 0, roof.shield.index_at_z(underside - 0.030)


def electrical_length(roof, frequency_hz=FREQUENCY_HZ):
    """Return the TEM phase length in radians, using the surface wavenumber."""
    return frequency_hz * K_PER_HZ * sqrt(EPSILON_R) * roof.tem_length


def realized_gain(state, directions):
    """Return linear realized gain at unit directions, referred to source availability."""
    field = state.far_field(directions)
    return (4 * pi / (2 * ETA * AVAILABLE_POWER_W)) * field.abs().square().sum(dim=-1)


def _relative_error(actual, expected):
    return ((actual - expected).norm() / expected.norm()).item()


def _measure(roof, circuit, state, power_order):
    exterior = state.accepted_power
    radiated = state.radiated_power(order=power_order)
    ideal_source = (VOLTAGE * circuit.input_current.conj()).real / 2
    total = exterior + circuit.choke_power + circuit.bond_power + circuit.source_series_power
    current = roof.shield.measure(state.currents[0])
    azimuth = torch.tensor(AZIMUTH_DEG, dtype=torch.float64).deg2rad()
    directions = torch.stack((azimuth.cos(), azimuth.sin(), torch.zeros_like(azimuth)), dim=1)
    gain = 10 * realized_gain(state, directions).log10()
    return dict(
        circuit=circuit, exterior=state,
        input_impedance_ohm=circuit.input_impedance.item(),
        shield_current_a=tuple(current[i].item() for i in shield_rings(roof)),
        exterior_power_w=exterior.item(), radiated_power_w=radiated.item(),
        choke_power_w=circuit.choke_power.item(),
        source_series_power_w=circuit.source_series_power.item(),
        source_power_w=ideal_source.item(),
        port_error=_relative_error(state.current, circuit.current),
        exterior_work_error=_relative_error(exterior, circuit.accepted_power),
        radiation_error=_relative_error(radiated, exterior),
        power_balance_error=_relative_error(total, ideal_source),
        gain_x_dbi=gain[0].item(), azimuth_gain_dbi=gain,
    )


def solve_route(route, *, frequency_hz=FREQUENCY_HZ, chokes_ohm=CHOKES_OHM,
                order=8, mutual_order=6, power_order=16,
                limit_bytes=4 * 2**30, **mesh):
    """Prepare one route. Return its roof, theta, Y, reciprocity error and loads.

    Provide the choke impedances at this frequency. Include 0 for the
    unloaded cable. Each entry includes the circuit and surface solution.
    Errors are relative norms. Compare radiation error under mesh and
    quadrature refinement. The azimuth cut runs from +x toward +y at z=0.
    """
    chokes = tuple(chokes_ohm)
    if not chokes or len(set(chokes)) != len(chokes):
        raise ValueError("provide one or more distinct choke impedances")
    roof = geometry(route, **mesh)
    theta = electrical_length(roof, frequency_hz)
    prepared = DefaultSolver().prepare_surfaces(
        roof.ports, frequency_hz=frequency_hz, order=order, mutual_order=mutual_order,
        limit_bytes=limit_bytes,
    )
    y = prepared.admittance_matrix()
    circuits = tuple(
        coax.solve(y, zc=LINE_OHM, theta=theta, vs=VOLTAGE, zs=SOURCE_OHM,
                   bond_ohm=BOND_OHM, choke_ohm=z)
        for z in chokes
    )
    states = prepared.solve_drives(torch.stack([c.voltage for c in circuits]))
    loads = {z: _measure(roof, c, state, power_order)
             for z, c, state in zip(chokes, circuits, states, strict=True)}
    return dict(roof=roof, frequency_hz=frequency_hz, theta_rad=theta, admittance_s=y,
                reciprocity_error=_relative_error(y.T, y), loads=loads)


def compare(**options):
    """Return the route results keyed by -1 and +1."""
    return {route: solve_route(route, **options) for route in ROUTES}


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--detour-mm", type=float, default=60, help="maximum offset to each side")
    cli.add_argument("--refine", action="store_true", help="use the 4,840 unknown mesh")
    cli.add_argument("--pattern", action="store_true", help="print the full horizontal cuts")
    args = cli.parse_args()
    torch.set_num_threads(1)
    results = compare(detour=args.detour_mm / 1000, **(REFINED if args.refine else {}))
    print("435 MHz, 1 V peak behind 50 ohms. Shield current points toward the case.")
    if args.pattern:
        print("Horizontal realized gain (dBi) at azimuths", AZIMUTH_DEG)
    for route, result in results.items():
        print(f"Offset {route * args.detour_mm:+g} mm | length {result['roof'].tem_length:.6f} m | "
              f"theta {result['theta_rad']:.5g} rad | "
              f"reciprocity error {result['reciprocity_error']:.2e}")
        for choke, row in result["loads"].items():
            underside, down = row["shield_current_a"]
            print(f"  Choke {choke:.5g} ohm | Zin {row['input_impedance_ohm']:.5g} ohm | "
                  f"+x {row['gain_x_dbi']:.3f} dBi")
            print(f"  I underside {underside*1000:.4g} mA | I 30 mm down {down*1000:.4g} mA "
                  f"(|I| {abs(down)*1000:.3f} mA)")
            print(f"  Power (W) exterior {row['exterior_power_w']:.5g}, "
                  f"radiated {row['radiated_power_w']:.5g}, choke {row['choke_power_w']:.5g}, "
                  f"source series {row['source_series_power_w']:.5g}, "
                  f"ideal source {row['source_power_w']:.5g}")
            print("  Relative errors", ", ".join(
                f"{name} {row[name + '_error']:.2e}"
                for name in ("port", "exterior_work", "radiation", "power_balance")
            ))
            if args.pattern:
                print("  Cut", " ".join(f"{g:.2f}" for g in row["azimuth_gain_dbi"]))
    for choke in results[ROUTES[0]]["loads"]:
        left, right = (results[r]["loads"][choke]["azimuth_gain_dbi"] for r in ROUTES)
        print(f"Gain toward +x, right minus left at {choke:.5g} ohm "
              f"{(right - left)[0]:+.3f} dB")


if __name__ == "__main__":
    main()
