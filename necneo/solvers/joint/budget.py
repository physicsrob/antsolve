"""Preflight one dense solve with surface currents."""

from numbers import Integral

DEFAULT_LIMIT_BYTES = 4 * 2**30


def _positive(value, name):
    if isinstance(value, bool) or not isinstance(value, Integral) or value < 1:
        raise ValueError(f"{name} must be a positive integer")
    # Convert NumPy integer scalars before multiplication to prevent overflow.
    return int(value)


def guard(
    unknowns,
    *,
    limit_bytes=DEFAULT_LIMIT_BYTES,
    gradients=False,
    max_matrix_bytes=None,
    order=12,
    bodies=1,
    ports=1,
    columns=1,
    circular=0,
    resistive=0,
    ground=False,
):
    """Estimate bytes before assembly and reject an oversized dense calculation.

    Count the full metal edges plus twice the solid edges, even if a later
    projection reduces the solve. The ordinary per-matrix cap and this peak
    estimate apply independently. Use the higher of the two quadrature
    orders and count each separate metal or dielectric surface once.
    This excludes existing tensors, mesh storage, libraries, fields
    and other solves retained by the caller.
    """
    n = _positive(unknowns, "unknowns")
    limit = _positive(limit_bytes, "limit_bytes")
    order = _positive(order, "order")
    bodies = _positive(bodies, "bodies")
    ports = _positive(ports, "ports")
    columns = _positive(columns, "columns")
    for name, value in (("circular", circular), ("resistive", resistive)):
        if isinstance(value, bool) or not isinstance(value, Integral) or value < 0:
            raise ValueError(f"{name} must be a nonnegative integer")
    if bodies > n:
        raise ValueError("each of the bodies requires at least one unknown")
    if not isinstance(gradients, bool):
        raise ValueError("gradients must be a boolean")
    matrix = 16 * n * n
    if max_matrix_bytes is not None:
        cap = _positive(max_matrix_bytes, "max_matrix_bytes")
        width = max(n, ports)
        if 16 * width * max(columns, width) > cap:
            raise ValueError(
                f"Modern surface assembly needs {16 * width * max(columns, width)} bytes "
                f"for one {width} x {max(columns, width)} "
                f"complex128 array, exceeding max_matrix_bytes={cap}."
            )

    # Allow for self and mutual blocks, assembly, a projected matrix, LU
    # and scratch copies. Backward can materialize a matrix cotangent and
    # three displacement derivatives. Two connected meshes have at most
    # n+2 triangles. Reserve 40 temporary triangles for near-pair refinement.
    # An equilateral triangle stores three collapsed rules, each with
    # order² (xyz, weight) tuples, plus the smooth rule and local geometry.
    arrays = 10 if gradients else 6
    estimate = arrays * matrix + (n + 2 + 40) * (3 * 32 * order**2 + 1024) + 256 * n
    # Many tiny surfaces can have more storage in per-pair objects than
    # in their coefficients. Budget for keys, arrays, tensor metadata and
    # optional autograd state on each distinct pair of bodies.
    pairs = bodies * (bodies - 1) // 2
    estimate += pairs * (6144 if gradients else 2048)
    # Shared drive and measurement columns, RHS, solution, residual and
    # terminal matrix. The scalar case is covered by the linear allowance.
    if ports > 1:
        estimate += 16 * (8 * ports * n + 3 * ports**2) * (2 if gradients else 1)
    if columns > ports:
        estimate += 16 * (columns - ports) * (8 * n + 3 * ports) * (2 if gradients else 1)
    # Store the conductivity drop Z separately for heat measurements.
    # Sparse circular lifts and per-pair quadrature are reused, never
    # expanded to all pairs of angular moments on all panels.
    if circular:
        estimate += 1024 * int(circular) + 4 * 2**20
    estimate += 16 * int(resistive)
    if ground:
        # Reflected self and mutual blocks, optional tangent, and five
        # modal workspaces with two polarizations per 256-point batch.
        estimate += (2 if gradients else 1) * matrix + 16 * 5 * 512 * n + 4 * 2**20
    if columns > 1:
        estimate += columns * (2 + bodies) * (6144 if gradients else 2048)
    if estimate > limit:
        kind = " with gradients" if gradients else ""
        raise ValueError(
            f"Modern surface solve{kind} for {n} unknowns on {bodies} "
            f"{'body' if bodies == 1 else 'bodies'} estimates {estimate} bytes, "
            f"exceeding limit_bytes={limit}. Use fewer triangles or increase limit_bytes."
        )
    return estimate
