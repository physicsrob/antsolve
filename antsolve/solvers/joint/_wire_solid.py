"""Reaction of thin-wire currents on the triangles of a dielectric solid.

Distances are metres in global coordinates and k is the free-space wave
number in rad/m. The wire is a filament on its centerline. The solid is
fixed, while wire points, tangents and tests may carry gradients.
"""

from math import pi

import numpy as np
import torch
from torch.utils.checkpoint import checkpoint

from . import clearance, mesh
from .coupling import _rule
from .types import ETA


# Kernel values per tile of panels: triangle points * wire nodes.
_TILE = 1 << 18
# A panel of bounding radius rho about its centroid is integrated against a
# segment whose nearest Gauss node lies d from that centroid only when
# rho <= _RADIUS * d and k * rho <= _PHASE. Otherwise it is split.
_RADIUS = 0.30
_PHASE = 0.75
# Safeguards per original face and segment pair. Exceeding either raises.
_DEPTH = 20
_LEAVES = 16384


def _contract(k, bary, weights, corners, points, tangent, current, charge, face, seg, tri, mass):
    """Reactions (panels, 2, 3, 3) of panels tri with their own segments.

    Axis 1 is electric then magnetic, axis 2 the corner of the original
    face corners[face] and axis 3 the local wire shape. Each panel covers
    the fraction mass of its face. A pure function of its arguments, so it
    can be replayed by a checkpoint.
    """
    pos = bary @ tri  # (panels, rule, 3)
    w = mass * weights
    wire = current[seg]
    # Subtract coordinates before taking any norm or product, so a
    # distant origin costs no digits. Contract the wire nodes at once.
    sep = pos[:, :, None, :] - points[seg][:, None]
    dist = torch.linalg.vector_norm(sep, dim=-1)
    green = torch.polar(1 / (4 * pi * dist), -k * dist)
    potential = torch.einsum("ptq,pqc->ptc", green, wire)
    scalar = torch.einsum("t,ptq,pqc->pc", w.to(torch.complex128), green, charge[seg])
    # H = grad G x t with grad G = -green * (1 + j k R) / R^2 * sep,
    # hence -H . f = green * (1 + j k R) / R^2 * sep . (t x f).
    slope = green * torch.complex(torch.ones_like(dist), k * dist) / dist**2
    moment = torch.einsum("ptqx,pqc->ptxc", slope[..., None] * sep, wire)

    # Flux (r - vertex) / (2 area) of the original face out of each of its
    # corners, times the area weight of the panel. Its surface divergence
    # integrates to the weights. Shape (panels, rule, corner, 3).
    shape = (pos[:, :, None, :] - corners[face][:, None]) * (w[:, None, None] / 2)
    along = (shape * tangent[seg][:, None, None, :]).sum(-1)
    turn = torch.linalg.cross(tangent[seg][:, None, None, :], shape)
    electric = torch.einsum("pta,ptc->pac", along.to(torch.complex128), potential)
    electric = 1j * ETA * k * (electric - scalar[:, None, :] / k)
    magnetic = ETA * torch.einsum("ptax,ptxc->pac", turn.to(torch.complex128), moment)
    return torch.stack((electric, magnetic), dim=1)


def _split(tri):
    """Four equal children of each triangle through its edge midpoints."""
    mid = (tri + np.roll(tri, -1, axis=1)) / 2  # edges 01, 12, 20
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    ab, bc, ca = mid[:, 0], mid[:, 1], mid[:, 2]
    kids = [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
    return np.stack([np.stack(kid, axis=1) for kid in kids], axis=1).reshape(-1, 3, 3)


def cross(surface, samples, k, *, order=8):
    """Test [-E, -ETA H] of each local wire current on the edges of a solid.

    Row e holds the reaction of signed edge flux e with the electric field,
    row surface.n + e the same with ETA times the magnetic field. Columns
    are wire segments, each with its three local shapes A, B, C as weighted
    by samples.current (A m) and samples.charge (derivative over k).
    Returns complex128 (2 * surface.n, n, 3) in ohms.

    surface is a mesh snapshot, samples a trusted _wire.Samples of float64
    CPU tensors and k a positive float, all validated by the caller. Call
    check_clearance first.

    Each face is integrated separately for each segment. A triangle rule
    of the given order is applied to a panel only when the panel is small
    against its distance to the Gauss nodes of that segment (_RADIUS) and
    against the wavelength (_PHASE). Any other panel is split through its
    edge midpoints into four children, which are tested again. The edge
    shapes of the original face are kept throughout, so no unknown is
    added. A well separated face is integrated once, as a whole.

    Raises ValueError naming the face and segment when a pair would need
    more than _DEPTH levels or _LEAVES panels, or when a distance is zero
    or nonfinite. No unresolved panel is ever accepted. The kernel has no
    singularity treatment, so the wire must stay clear of the solid.

    The corners of each face are rotated to start at its smallest vertex
    index, so the nodes do not depend on the cyclic order of a triangle.
    The partition follows detached coordinates. A gradient differentiates
    the selected partition, so verify sensitive slopes against fresh
    solves. Kernel scratch space is bounded by _TILE in both directions.
    With live wire inputs each tile is checkpointed and recomputed on the
    way back. Its panel coordinates, indices and graph records are kept
    until then, so retained memory grows with the accepted panel count.
    """
    points, tangent = samples.points, samples.tangent
    n, q = points.shape[:2]
    current = samples.current.to(torch.complex128)
    charge = samples.charge.to(torch.complex128)
    live = any(x.requires_grad for x in (points, tangent, current, charge))
    spots = points.detach().numpy()

    rule = torch.from_numpy(_rule(order))
    bary, weights = rule[:, :3], rule[:, 3]
    turn = (surface.triangles.argmin(1)[:, None] + np.arange(3)) % 3
    xyz = np.take_along_axis(surface.xyz, turn[:, :, None], axis=1)
    corners = torch.from_numpy(xyz)
    labels = np.take_along_axis(surface.mapping.astype(np.int64), turn, axis=1)
    # A free edge has label zero and carries no flux.
    sign = torch.from_numpy(np.sign(labels).astype(np.float64))
    edge = np.maximum(np.abs(labels), 1) - 1
    edges = surface.n
    row = torch.from_numpy(np.stack((edge, edges + edge), axis=1) * n)  # (faces, 2, 3)
    rows = torch.zeros((2 * edges * n, 3), dtype=torch.complex128)

    chunk = max(1, _TILE // (len(rule) * q))
    pairs = len(xyz) * n
    for start in range(0, pairs, chunk):
        face, seg = np.divmod(np.arange(start, min(start + chunk, pairs)), n)
        count = np.ones(len(face), dtype=np.int64)  # panels per original pair
        # Depth first, so pending panels stay within a few chunks per level.
        stack = [(np.arange(len(face)), xyz[face], np.full(len(face), np.inf), 0)]
        while stack:
            slot, tri, last, depth = stack.pop()
            if len(slot) > chunk:
                stack.append((slot[chunk:], tri[chunk:], last[chunk:], depth))
                slot, tri, last = slot[:chunk], tri[:chunk], last[:chunk]
            center = tri.mean(1)
            rho = np.linalg.norm(tri - center[:, None], axis=2).max(1)
            near = np.linalg.norm(center[:, None] - spots[seg[slot]], axis=2).min(1)
            done = (rho <= _RADIUS * near) & (k * rho <= _PHASE)
            more = ~done
            count += 3 * np.bincount(slot[more], minlength=len(count))
            # Halving must shrink a panel. Anything else would never end.
            bad = ~(np.isfinite(rho) & np.isfinite(near) & (near > 0))
            bad |= more & ((depth >= _DEPTH) | ~(rho < last) | (count[slot] > _LEAVES))
            if bad.any():
                i = slot[bad.argmax()]
                raise ValueError(
                    f"cannot resolve triangle {face[i]} of a dielectric against wire "
                    f"segment {seg[i]}. Check for contact, increase the clearance or "
                    "refine the triangles near the wire"
                )

            if done.any():
                f = torch.from_numpy(face[slot[done]])
                s = torch.from_numpy(seg[slot[done]])
                panels = torch.from_numpy(tri[done])
                args = (k, bary, weights, corners, points, tangent, current, charge)
                args += (f, s, panels, 0.25**depth)
                if live:
                    # Keep only the tile inputs until the backward pass.
                    out = checkpoint(_contract, *args, use_reentrant=False)
                else:
                    out = _contract(*args)
                out = out * sign[f][:, None, :, None]
                index = (row[f] + s[:, None, None]).reshape(-1)
                rows.index_add_(0, index, out.reshape(-1, 3))
            if more.any():
                kids = _split(tri[more])
                stack.append((slot[more].repeat(4), kids, rho[more].repeat(4), depth + 1))

    return rows.view(2 * edges, n, 3)


def _array(value):
    return torch.as_tensor(value).detach().to("cpu", torch.float64).numpy()


def check_clearance(system, surface):
    """Require every wire segment to lie in air, clear of a closed solid.

    Each segment of true radius a and length L reserves a coaxial solid
    cylinder of radius a + c, extended by c beyond both end planes, with
    c = max(a, L / 2). No triangle may touch or enter it, and no segment
    may lie inside the solid. Raises ValueError otherwise.

    The margin is a screen, not an error bound. cross puts the wire
    current on the centerline and integrates each segment with a fixed
    Gauss rule, without any singularity treatment. Half a segment length
    keeps the solid far enough that the kernel stays smooth on the scale
    of one segment. One radius beyond the wire surface excludes the range
    where the field varies around the wire and a filament no longer
    represents it. Both are deliberately cautious rules of thumb. Passing
    them does not show that the reaction has converged.

    The face integration needs no screen here. cross subdivides every
    face that is large compared with its distance to the Gauss nodes of a
    segment, and raises when it cannot resolve one. The wire rule along
    each segment stays fixed and relies on this margin alone.

    The union of cylinders contains the sweep of the same margin about
    the wire, so the test errs toward rejection at bends and open ends.
    surface is a mesh snapshot. This uses the current values of live wire
    dimensions and has no gradient.
    """
    g = system.geometry
    wave = _array(g.wavelength)
    center = _array(g.center) * wave
    direction = _array(g.direction)
    half = _array(g.length) * wave / 2
    radius = _array(g.radius) * wave
    triangles = surface.xyz
    # A nonfinite value would fail every comparison below and pass unseen.
    if not (np.isfinite(center).all() and np.isfinite(half).all() and np.isfinite(radius).all()):
        raise ValueError("invalid wire dimensions")

    margin = np.maximum(radius, half)
    scale = max(abs(center).max(), half.max(), radius.max(), abs(triangles).max())
    tol = 256 * np.finfo(float).eps * scale
    reach = radius + margin + tol
    axial = half + margin + tol
    extent = np.abs(direction) * axial[:, None] + reach[:, None]
    lo, hi = center - extent, center + extent
    first, last = triangles.min(1), triangles.max(1)

    for i in range(len(center)):
        candidates = np.all((first <= hi[i]) & (last >= lo[i]), axis=1)
        if not candidates.any():
            continue
        # Any right-handed frame with its third axis along the segment.
        t = direction[i] / np.linalg.norm(direction[i])
        e = np.cross(t, np.eye(3)[np.abs(t).argmin()])
        e = e / np.linalg.norm(e)
        frame = np.stack([e, np.cross(t, e), t], axis=1)
        for j in np.flatnonzero(candidates):
            if clearance._overlap((triangles[j] - center[i]) @ frame, axial[i], reach[i]):
                raise ValueError(
                    f"wire segment {i} and triangle {j} of a dielectric touch or lack "
                    "clearance of half a segment length and one wire radius"
                )

    # No reserved cylinder meets the boundary, so each segment lies on one
    # side of it. Test every center, since wires need not be connected.
    boxed = np.all((center >= first.min(0)) & (center <= last.max(0)), axis=1)
    for i in np.flatnonzero(boxed):
        if mesh._inside(center[i], triangles):
            raise ValueError(
                f"wire segment {i} lies inside a dielectric. Positive air clearance is required"
            )
