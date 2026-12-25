"""Join tested electric and magnetic equations in one reciprocal solve."""

from dataclasses import dataclass

import torch


def _flip_magnetic(x, axis):
    electric, magnetic = x.chunk(2, dim=axis)
    return torch.cat((electric, -magnetic), dim=axis)


def reverse(block: torch.Tensor, *, dielectric: bool, source_dielectric=False) -> torch.Tensor:
    """Reverse a reaction without conjugating the propagation phase.

    For every penetrable body use J followed by M / eta. Exchanging the
    testing and source bodies multiplies the transpose by diag(+1,-1)
    at each such end. In particular the magnetic-to-magnetic block keeps
    its sign when both bodies transmit fields.
    """
    if dielectric:
        block = _flip_magnetic(block, 0)
    if source_dielectric:
        block = _flip_magnetic(block, 1)
    return block.T


@dataclass(frozen=True, eq=False)
class Operators:
    """Lower triangle of body interactions, with metals preceding solids."""

    diagonal: tuple[torch.Tensor, ...]
    lower: dict[tuple[int, int], torch.Tensor]
    solids: int
    reflected_self: tuple[torch.Tensor, ...] = ()

    @property
    def metals(self):
        return len(self.diagonal) - self.solids

    def block(self, i, j):
        if i == j:
            return self.diagonal[i]
        if i > j:
            return self.lower[i, j]
        return reverse(
            self.lower[j, i], dielectric=j >= self.metals, source_dielectric=i >= self.metals
        )

    def matrix(self):
        if len(self.diagonal) == 1:
            return self.diagonal[0]
        indices = range(len(self.diagonal))
        return torch.cat([torch.cat([self.block(i, j) for j in indices], dim=1) for i in indices])

    def project(self, lift):
        """Restrict the driven tube in every interaction.

        A 1D integer lift lists the retained coefficients, which are gathered
        without matrix products. A 2D lift is one real map that mixes them.
        """
        first = self.diagonal[0]
        if lift.ndim == 1:
            first = first[lift[:, None], lift]
            lower = {
                (i, j): block[:, lift] if j == 0 else block for (i, j), block in self.lower.items()
            }
        else:
            first = lift.T @ first @ lift
            lower = {
                (i, j): block @ lift if j == 0 else block for (i, j), block in self.lower.items()
            }
        return Operators((first, *self.diagonal[1:]), lower, self.solids, self.reflected_self)

    def solve(self, rhs, lift=None):
        """Solve one or more columns with one factorization, returning full currents.

        Each solid sees the external illumination plus scattering by every
        *other* object. The latter is the negative of that object's term on
        the left. Stack those incident fields in the original solid order.
        """
        ops = self if lift is None else self.project(lift)
        selected = lift is not None and lift.ndim == 1
        if lift is None:
            tests = rhs
        elif selected:
            tests = (rhs[0].index_select(0, lift), *rhs[1:])
        else:
            tests = (lift.T @ rhs[0], *rhs[1:])
        matrix = ops.matrix()
        excitation = torch.cat(tests)
        scale = excitation.detach().abs().amax(dim=0)
        if not torch.isfinite(scale).all() or not (scale > 0).all():
            raise ValueError("the excitation has no finite, nonzero projection on these currents")
        solution = torch.linalg.solve(matrix, excitation)
        with torch.no_grad():
            norm = torch.linalg.vector_norm
            error = matrix @ solution - excitation
            # A voltage normalization must not change the test. Scale both
            # norms per column before the sum of squares can over/underflow.
            residual = (norm(error / scale, dim=0) / norm(excitation / scale, dim=0)).max()
            if not torch.isfinite(residual):
                raise ArithmeticError("nonfinite residual in the surface solve")
        parts = solution.split([len(b) for b in tests])
        if selected:
            # Dropped coefficients stay zero. index_copy keeps gradients.
            full = parts[0].new_zeros(rhs[0].shape).index_copy(0, lift, parts[0])
            parts = (full, *parts[1:])
        elif lift is not None:
            parts = (lift @ parts[0], *parts[1:])
        incident = []
        for i in range(self.metals, len(parts)):
            field = rhs[i]
            # The exterior field coming back from the ground illuminates
            # this boundary too. Its contribution lives on the diagonal.
            # Only the direct self radiation is subtracted in local heat.
            if self.reflected_self:
                field = field - self.reflected_self[i - self.metals] @ parts[i]
            for j, current in enumerate(parts):
                if i != j:
                    field = field - self.block(i, j) @ current
            incident.append(field)
        return parts, torch.cat(incident) if incident else None, float(residual)
