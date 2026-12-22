"""Select tested equations by body type and reuse fixed numerical reactions.

A cache belongs to one preparation at one frequency. Its keys use identity
of the immutable body snapshots. Dropping a body never reassigns its stored
pair to a new neighbour. Only NumPy arrays, without derivative history,
survive between solves.
"""

import torch

from . import composite, coupling, gradients, mesh, metal, round as circular, solid
from ._system import Operators


def live(value):
    """Detect either AD mode, including a live scalar in a sequence of inputs."""
    if isinstance(value, (tuple, list)):
        return any(live(v) for v in value)
    # Preflight can see the original tensor before the solver copies it.
    # no_grad suppresses reverse-mode recording but leaves duals active.
    return isinstance(value, torch.Tensor) and (
        (torch.is_grad_enabled() and value.requires_grad)
        or torch.autograd.forward_ad.unpack_dual(value).tangent is not None
    )


def _check(source, target, shift, dielectric, source_dielectric):
    if isinstance(source, circular.RoundTube):
        if isinstance(target, circular.RoundTube):
            circular.check_separation(source, target, shift)
        else:
            from . import clearance

            clearance.check_surface(source, target, shift, closed=dielectric)
    else:
        mesh.check_separation(
            source, target, shift, closed=dielectric, first_closed=source_dielectric
        )


class Reactions:
    def __init__(self, k, order, mutual_order):
        self.k = k
        self.order = order
        self.mutual_order = mutual_order
        self.metals = {}
        self.media = {}
        self.static = {}

    def _metal(self, body, conductivity):
        if body not in self.metals:
            matrix = metal.matrix
            if isinstance(body, circular.RoundTube):
                from . import curved

                matrix = curved.matrix
            block = matrix(body, self.k, order=self.order)
            drop = None
            if conductivity is not None:
                from . import loss

                drop = loss.matrix(body, self.k, conductivity)
                block += drop
            self.metals[body] = block, drop
        return torch.from_numpy(self.metals[body][0])

    def heating(self, body, current):
        """Use exactly the same complex voltage drop as in the equations."""
        drop = self.series(body)
        if drop is None:
            return current.real.new_zeros(())
        return torch.vdot(current, drop @ current).real / 2

    def series(self, body):
        """Internal impedance acts on conduction current alone."""
        drop = self.metals[body][1]
        return None if drop is None else torch.from_numpy(drop)

    def _solid(self, body, epsilon):
        if isinstance(body, composite._Regions):
            if live(epsilon):
                return composite.matrix(body, self.k, epsilon, self.order)
            key = tuple(epsilon.tolist())
            entry = self.media.get(body)
            if entry is None or entry[0] != key:
                block = composite.matrix(body, self.k, epsilon, self.order)
                entry = key, block.detach().numpy()
                self.media[body] = entry
            return torch.from_numpy(entry[1])
        # Static magnetic coupling vanishes between surface curls of
        # vertex potentials. Enforce the same identity for live and cached
        # materials, even when the material itself matches the exterior.
        options = dict(order=self.order, loop_correction=True)
        if live(epsilon):
            return gradients.dielectric(body, self.k, epsilon, **options)
        key = epsilon.item()
        entry = self.media.get(body)
        if entry is None or entry[0] != key:
            entry = key, solid.matrix(body, self.k, key, **options)
            self.media[body] = entry
        return torch.from_numpy(entry[1])

    def _lower(self, bodies, metal_count, shifts):
        lower = {}
        pending = {}
        # Validate *all* contacts before starting the first integration.
        for i, target in enumerate(bodies):
            for j, source in enumerate(bodies[:i]):
                offset = shifts[i] - shifts[j]
                # The mixed kernel tests a round source on triangles. Two
                # metals can always be exchanged by ordinary transpose.
                swap = isinstance(target, circular.RoundTube) and not isinstance(
                    source, circular.RoundTube
                )
                a, b = (source, target) if swap else (target, source)
                if swap:
                    offset = -offset
                shift = tuple(x.item() for x in offset)
                cache = not any(shift) and not live(offset)
                if cache and (a, b) in self.static:
                    array = self.static[a, b]
                    lower[i, j] = torch.from_numpy(array.T if swap else array)
                    continue
                _check(b, a, shift, i >= metal_count, j >= metal_count)
                pending[i, j] = a, b, offset, shift, cache, swap

        for (i, j), (a, b, offset, shift, cache, swap) in pending.items():
            options = dict(dielectric=i >= metal_count, order=self.mutual_order)
            if j >= metal_count:
                options["source_dielectric"] = True
            if live(offset):
                block = gradients.mutual(a, b, self.k, offset, **options)
            else:
                kernel = coupling.mutual
                if isinstance(b, circular.RoundTube):
                    from . import mixed

                    kernel = mixed.mutual
                array = kernel(a, b, self.k, shift, **options)
                if cache:
                    self.static[a, b] = array
                block = torch.from_numpy(array)
            lower[i, j] = block.T if swap else block
        return lower

    def assemble(self, metals, solids, conductivity, shifts, epsilon):
        lower = self._lower(metals + solids, len(metals), shifts)
        diagonal = tuple(self._metal(b, s) for b, s in zip(metals, conductivity, strict=True))
        diagonal += tuple(self._solid(b, e) for b, e in zip(solids, epsilon, strict=True))
        return Operators(diagonal, lower, len(solids))
