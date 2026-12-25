"""Domain of continuous tensor overrides for a fixed wire topology."""

from collections import defaultdict
import math

import torch

MAX_ROUND_ORDER = 9


class MeshContactError(ValueError):
    """Distinct wire nodes fall inside the contact tolerance for these cuts."""


def grounded(model):
    ge = getattr(model, "ge", None)
    return model.ground == 1 if ge is None else ge == 1


def corner_joints(points, ends, *, plane=False):
    """Mark branches and turns of at least 45 degrees in the initial layout.

    Each tangent points away from the vertex. A smooth continuation has
    cosine −1. Include the reflected conductor at a ground contact.
    """
    rays = defaultdict(list)
    for a, b in ends:
        d = math.dist(points[a], points[b])
        if d == 0:
            continue  # The geometry validator reports degenerate legs.
        u = tuple((x - y) / d for x, y in zip(points[a], points[b], strict=True))
        rays[b].append(u)
        rays[a].append(tuple(-x for x in u))
    # Include the 45° tie despite rounding in translated endpoint
    # coordinates. A 1e-12 cosine tolerance is under 1e-10 degrees here.
    cutoff = -math.sqrt(0.5) - 1e-12
    marked = []
    for j, tangents in rays.items():
        if plane and points[j][2] == 0:
            x, y, z = tangents[0]
            tangents = [tangents[0], (x, y, -z)]
        if len(tangents) > 2 or (
            len(tangents) == 2 and sum(x * y for x, y in zip(*tangents, strict=True)) >= cutoff
        ):
            marked.append(j)
    return tuple(sorted(marked))


def check_segment_axis(name, value, n):
    """Leading batch axes may broadcast. The physical segment axis may not."""
    if getattr(value, "shape", ())[-1:] != (n,):
        raise ValueError(f"{name} must have one value per segment, trailing shape ({n},)")


def check_currents(abc, n):
    try:
        a, b, c = abc
    except (TypeError, ValueError) as exc:
        raise ValueError("expected three segment current coefficient arrays") from exc
    for value in (a, b, c):
        check_segment_axis("current coefficient", value, n)
    return a, b, c


def check_shapes(starts, ends, radii, wave, count):
    if starts.shape[-2:] != (count, 3) or ends.shape[-2:] != (count, 3):
        raise ValueError(f"wire starts and ends must have trailing shape ({count}, 3)")
    if radii.shape[-1:] != (count,):
        raise ValueError(f"wire radii must have trailing shape ({count},)")
    try:
        batch = torch.broadcast_shapes(
            starts.shape[:-2], ends.shape[:-2], radii.shape[:-1], wave.shape
        )
    except RuntimeError as exc:
        raise ValueError("incompatible wire geometry batch dimensions") from exc
    if 0 in batch:
        raise ValueError("empty wire geometry batch")


@torch.no_grad()
def check_dimensions(g):
    """Check normalized lengths too, since finite inputs can underflow or overflow."""
    if not (torch.isfinite(g.wavelength) & (g.wavelength > 0)).all():
        raise ValueError("frequency must be finite and positive in Hz")
    if not (torch.isfinite(g.radius) & (g.radius > 0)).all():
        raise ValueError("wire radii must be finite and positive")
    if not (torch.isfinite(g.length) & (g.length > 0)).all():
        raise ValueError("segment lengths must be finite and positive")
    if not torch.isfinite(g.center).all() or not torch.isfinite(g.direction).all():
        raise ValueError("nonfinite wire position or direction")


def _check_contacts(points, limits, groups):
    """Sweep along the widest axis. Use linear storage even for a dense cluster."""
    n = points.shape[-2]
    if n < 2:
        return
    extent = points.amax(-2) - points.amin(-2)
    axis = extent.argmax(-1)[..., None, None].expand(*points.shape[:-1], 1)
    position, order = points.gather(-1, axis).squeeze(-1).sort(-1)
    ordered = points.gather(-2, order[..., None].expand_as(points))
    lengths = limits.gather(-1, order)
    labels = groups[order]
    bound = lengths.amax(-1, keepdim=True)
    for offset in range(1, n):
        if not (position[..., offset:] - position[..., :-offset] <= bound).any():
            break
        distance = (ordered[..., offset:, :] - ordered[..., :-offset, :]).abs().sum(-1)
        # A one-way near match is also outside the current topology.
        near = distance <= torch.maximum(lengths[..., offset:], lengths[..., :-offset])
        if (near & (labels[..., offset:] != labels[..., :-offset])).any():
            raise MeshContactError("new wire contact at a segment node, rebuild the plan")


class Nodes:
    """Original endpoint equivalence classes and interior segment nodes.

    An interpreted span has no interior junction. Connecting at an existing
    interior node requires splitting that span and constructing a new plan.
    """

    def __init__(self, model, alg):
        group = {}
        owners, fractions, labels, images = [], [], [], []
        self.above_plane = model.ground != -1
        self.grounded = grounded(model)
        # GN 0 permits a deck endpoint on the plane only with a GE 1
        # image. Direct models without a GE card retain their own topology.
        self.reject_ground_contact = model.ground == 0 and getattr(model, "ge", None) in (-1, 0)
        patch_ends = {(i, side) for i, side, _ in getattr(model, "patch_connections", ())}
        anchors = {}
        base = 0
        for wire, w in enumerate(model.wires):
            for i in range(w.n + 1):
                endpoint = w.a if i == 0 else w.b if i == w.n else None
                image = self.grounded and endpoint is not None and endpoint[2] == 0
                number = len(owners)
                if (base + 1, -1) in patch_ends and i == 0:
                    anchors[number] = endpoint
                if (base + w.n, 1) in patch_ends and i == w.n:
                    anchors[number] = endpoint
                owners.append(wire)
                fractions.append(i / w.n)
                labels.append(
                    number if image or endpoint is None else group.setdefault(endpoint, number)
                )
                images.append(image)
            base += w.n
        self.anchors = alg.arr(list(anchors), "int64")
        self.positions = alg.arr(list(anchors.values()))
        self.owners = alg.arr(owners, "int64")
        self.fractions = alg.arr(fractions)
        self.labels = alg.arr(labels, "int64")
        self.images = alg.arr(images, "bool")

    @torch.no_grad()
    def check(self, starts, ends, lengths):
        if self.above_plane:
            lo, hi = starts[..., 2], ends[..., 2]
            if (lo < 0).any() or (hi < 0).any() or ((lo == 0) & (hi == 0)).any():
                raise ValueError("wire below ground or in the ground plane")
            if self.reject_ground_contact and ((lo == 0).any() or (hi == 0).any()):
                raise ValueError("unverified ground contact, GN 0 requires GE 1 on the plane")
        start, end = starts[..., self.owners, :], ends[..., self.owners, :]
        points = torch.lerp(start, end, self.fractions[:, None])
        if self.anchors.numel() and (points[..., self.anchors, :] != self.positions).any():
            raise ValueError("moved wire-to-patch contact, rebuild the plan")
        if (points != points[..., self.labels, :]).any():
            raise ValueError("separated wire endpoints at an existing junction, rebuild the plan")
        limits = lengths[..., self.owners] * 0.001
        labels = self.labels
        if self.grounded:
            # GE 1 ground takes precedence over all other contacts. An
            # existing image endpoint must stay exactly on the plane.
            z = points[..., 2]
            if torch.where(self.images, z != 0, z <= limits).any():
                raise ValueError("ground-image connection changed, rebuild the plan")
            points = points[..., ~self.images, :]
            limits = limits[..., ~self.images]
            labels = labels[~self.images]
        _check_contacts(points, limits, labels)
