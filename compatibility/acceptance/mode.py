"""Select NEC-2 explicitly at the entry points used by the frozen dev6 tests.

The published runner predates solver selection. Keep its inputs, comparison
rules and subprocess isolation intact. Import the package only after the
caller has installed the candidate wheel on sys.path.
"""

import unittest
from unittest.mock import patch


def launcher(script):
    """The frozen launcher receives the wheel first and the CLI arguments next."""
    return "import sys\nsys.argv.insert(2, '--compat')\n" + script


def controls():
    from necneo import compat
    from tests import test_backend_replay

    # The archived tests use a module-local 'from necneo import simulate'.
    # Bind only that reference to the candidate's public compatibility API.
    with patch.object(test_backend_replay, "simulate", compat.simulate):
        tests = unittest.defaultTestLoader.loadTestsFromModule(test_backend_replay)
        result = unittest.TextTestRunner().run(tests)
    if not result.wasSuccessful() or result.skipped or result.testsRun != 2:
        raise ValueError("sequence or guarded-input control failed or was skipped")


if __name__ == "__main__":
    controls()
