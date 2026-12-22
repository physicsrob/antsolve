"""Select NEC-2 explicitly at the entry points used by the frozen dev6 tests.

The published runner predates solver selection. Keep its inputs, comparison
rules and subprocess isolation intact. Import the package only after the
caller has installed the candidate wheel on sys.path.
"""

import os
import sys
import unittest
from unittest.mock import patch


def launcher(script):
    """The frozen launcher receives the wheel first and the CLI arguments next."""
    # Preserve the wheel-origin check and the frozen subprocess protocol.
    return "import sys\nsys.argv.insert(2, '--compat')\n" + script.replace("necneo", "antsolve")


def controls():
    import antsolve

    # Only the frozen script needs the old import and environment variable.
    study = {"NECNEO_STUDY": os.environ["ANTSOLVE_STUDY"]}
    with patch.dict(os.environ, study):
        with patch.dict(sys.modules, necneo=antsolve):
            from .evidence.phase3.dev6 import backend_replay

        tests = unittest.defaultTestLoader.loadTestsFromModule(backend_replay)
        with patch.object(backend_replay, "simulate", antsolve.compat.simulate):
            result = unittest.TextTestRunner().run(tests)
    if not result.wasSuccessful() or result.skipped or result.testsRun != 2:
        raise ValueError("sequence or guarded-input control failed or was skipped")


if __name__ == "__main__":
    controls()
