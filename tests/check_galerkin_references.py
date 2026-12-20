"""Require the independent wire checks in the scientific interpreter."""

import unittest


def main():
    modules = (
        "tests.test_galerkin_reference",
        "tests.test_galerkin_pair_reference",
        "tests.test_galerkin_edge_reference",
    )
    suite = unittest.defaultTestLoader.loadTestsFromNames(modules)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    if not result.wasSuccessful():
        raise SystemExit(1)
    if result.skipped:
        raise SystemExit(
            "Incomplete wire references. Set SCI to a Python with SciPy "
            "and NumPy supporting extended-precision longdouble."
        )
    if result.testsRun < 12:
        raise SystemExit("Incomplete wire references. Expected at least 12 checks.")


if __name__ == "__main__":
    main()
