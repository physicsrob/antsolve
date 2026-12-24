"""Feed the pre-attribution inputs to the frozen Fortran pilot."""

from experiments.deck_credits import historical_benchmark

from .pilot import fixtures as distributed_fixtures


def fixtures(profile):
    """Verify the distributed inputs first, then recover the archived CM records."""
    for group, name, data, checks in distributed_fixtures(profile):
        yield group, name, historical_benchmark(group, name, data), checks


if __name__ == "__main__":
    # The pinned pilot reads its fixtures from a module global. Select the
    # historical inputs only in this CLI process, leaving ordinary imports alone.
    from . import pilot

    pilot.fixtures = fixtures
    pilot.main()
