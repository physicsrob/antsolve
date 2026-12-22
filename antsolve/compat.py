"""NEC-2 compatibility mode for existing decks, designs and saved files.

These functions are the corresponding methods of NEC2(). The default
cutoff, listing header and native WG/GF conventions follow NEC-2 on the
supplied segmentation. Requesting extra subdivisions changes the problem.
"""

from .solvers import NEC2
from .system import wire_plan

_method = NEC2()
simulate = _method.simulate
execute = _method.execute
read_green = _method.read_green
solve = _method.solve

__all__ = ["simulate", "execute", "read_green", "solve", "wire_plan"]
