"""Ordered impedance and receiving summaries from physical, unrounded solutions."""

from dataclasses import dataclass

from .kernels.incident import PlaneWave


@dataclass(frozen=True)
class ImpedanceSweep:
    """Input impedance in ohms at one absolute segment, in frequency order."""

    segment: int
    reference_ohm: float
    frequencies_mhz: tuple[float, ...]
    impedances: tuple[complex, ...]

    @property
    def normalized(self):
        return tuple(z / self.reference_ohm for z in self.impedances)


@dataclass(frozen=True)
class ReceivingPattern:
    """Complex segment-center currents in A in incident order, theta fastest."""

    segment: int
    reference_a: float
    waves: tuple[PlaneWave, ...]
    currents: tuple[complex, ...]

    @property
    def normalized(self):
        return tuple(abs(i) / self.reference_a for i in self.currents)


class Summaries:
    """Accumulate only scalars for one trigger, never retain matrix or field data."""

    def __init__(self):
        self._samples = []

    def add(self, event, solution):
        receiving = event.receiving_segment
        if receiving:
            self._samples.append((event.incident, complex(solution.currents[receiving - 1])))
        elif event.impedance_reference is not None:
            self._samples.append((event.model.f, solution.ports[0].impedance))
        if len(self._samples) < event.group_size:
            return None, None
        axis, values = zip(*self._samples, strict=True)
        self._samples.clear()
        maximum = max(map(abs, values))
        if receiving:
            if maximum == 0:
                raise ArithmeticError("undefined receiving pattern with zero current")
            return None, ReceivingPattern(receiving, maximum, axis, values)
        factor = event.impedance_reference or maximum
        if factor <= 0:
            raise ArithmeticError("undefined impedance normalization")
        return ImpedanceSweep(solution.ports[0].segment, factor, axis, values), None
