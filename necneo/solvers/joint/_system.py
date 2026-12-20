"""Join tested electric and magnetic equations in one reciprocal solve."""

from dataclasses import dataclass

import torch


def reverse(block: torch.Tensor, *, dielectric: bool) -> torch.Tensor:
    """Reverse an interaction without conjugating its propagation phase.

    Both ends of a metal pair carry only electric current. At a dielectric
    target the tested magnetic field contributes -K. A magnetic source in
    the reversed problem contributes +K. This is why the sign changes on
    that half of the block.
    """
    if dielectric:
        electric, magnetic = block.chunk(2)
        return torch.cat((electric.T, -magnetic.T), dim=1)
    return block.T


@dataclass(frozen=True, eq=False)
class Operators:
    """A lower triangle of body interactions. The solid, if any, is last."""

    diagonal: tuple[torch.Tensor, ...]
    lower: dict[tuple[int, int], torch.Tensor]
    dielectric: bool

    def matrix(self):
        rows = []
        for i, self_block in enumerate(self.diagonal):
            row = [self.lower[i, j] for j in range(i)]
            row.append(self_block)
            for j in range(i + 1, len(self.diagonal)):
                solid = self.dielectric and j == len(self.diagonal) - 1
                row.append(reverse(self.lower[j, i], dielectric=solid))
            rows.append(torch.cat(row, dim=1) if len(row) > 1 else row[0])
        return torch.cat(rows) if len(rows) > 1 else rows[0]

    def project(self, lift):
        """Restrict the driven tube in every interaction using one real map."""
        diagonal = (lift.T @ self.diagonal[0] @ lift, *self.diagonal[1:])
        lower = {(i, j): block @ lift if j == 0 else block for (i, j), block in self.lower.items()}
        return Operators(diagonal, lower, self.dielectric)

    def solve(self, rhs, lift=None):
        """Solve and return currents in the full edge space, even after reduction."""
        ops = self if lift is None else self.project(lift)
        tests = rhs if lift is None else (lift.T @ rhs[0], *rhs[1:])
        matrix = ops.matrix()
        excitation = torch.cat(tests)
        if not bool(torch.isfinite(excitation).all()) or not bool(excitation.abs().max() > 0):
            raise ValueError("the excitation has no finite, nonzero projection on these currents")
        solution = torch.linalg.solve(matrix, excitation)
        with torch.no_grad():
            norm = torch.linalg.vector_norm
            residual = norm(matrix @ solution - excitation) / norm(excitation)
            if not bool(torch.isfinite(residual)):
                raise ArithmeticError("nonfinite residual in the surface solve")
        parts = solution.split([len(b) for b in tests])
        if lift is not None:
            parts = (lift @ parts[0], *parts[1:])
        # The solid sees any external illumination and the total metal field.
        # The latter is the negative of its contribution to the left side.
        incident = None
        if self.dielectric:
            last = len(parts) - 1
            incident = rhs[-1]
            for j, current in enumerate(parts[:-1]):
                incident = incident - self.lower[last, j] @ current
        return parts, incident, float(residual)
