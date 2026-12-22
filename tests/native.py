"""Optional replay of pinned, bounded test controls that produce only a listing."""

from functools import partial
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from compatibility.acceptance.reserve import build_hashes
from compatibility.fortran import driver


def _listing(executable, fixed, data):
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        if not fixed:
            (work / "case.nec").write_bytes(data)
        driver.invoke(executable, data if fixed else driver.INPUT, work, timeout=5)
        stderr = (work / f"{executable.name}.stderr").read_bytes()
        if stderr:
            raise ValueError(f"{executable.name} wrote stderr: {stderr!r}")
        text = (work / ("nec.stdout" if fixed else "case.out")).read_text("ascii")
        if " RUN TIME =" not in text:
            raise ValueError(f"{executable.name} produced an incomplete listing")
        return text


def readers():
    """Authenticate both programs. Each caller pins its test inputs separately."""
    build = Path(os.environ["ANTSOLVE_NATIVE"]).resolve()
    build_hashes(build)
    yield "free", partial(_listing, build / "reference/nec2dx", False)
    yield "fixed-bz", partial(_listing, build / "printed/nec", True)
