"""Stage file-adapter output without retaining full sweeps in memory."""

from contextlib import ExitStack, suppress
import os
from pathlib import Path
from shutil import copyfileobj
from tempfile import NamedTemporaryFile, SpooledTemporaryFile

from .products import with_artifacts
from .writer import records


def _publish(staged):
    """Never replace an existing destination, even on a late collision."""
    published = []
    try:
        for source, path in staged:
            os.link(source, path)
            published.append((source, path))
    except OSError:
        # Only remove links to the exact files we just staged.
        for source, path in reversed(published):
            with suppress(OSError):
                if os.path.samestat(os.stat(source), path.lstat()):
                    path.unlink()
        raise


def write_outputs(
    program, actions, layout, *, output, artifact_dir, stdout, elapsed, calculation=None
):
    """Consume the action stream once. Publish only after a complete render."""
    base = artifact_dir or (output.parent if output else Path.cwd())
    with ExitStack() as stack:
        staged = []

        def stage(path):
            stream = stack.enter_context(NamedTemporaryFile(dir=path.parent))
            staged.append((stream, path))
            return stream

        report = (
            stage(output)
            if output is not None
            else stack.enter_context(SpooledTemporaryFile(max_size=1 << 20))
        )
        stream = with_artifacts(program, actions, lambda name: stage(base / name))
        for block in records(program, stream, layout, elapsed, calculation=calculation):
            report.write((block + "\n").encode("ascii"))
        for file, _ in staged:
            file.flush()
        # For files, the report name is the last to appear. For a pipe,
        # nothing is visible to the reader until all side files are ready.
        if output is None:
            report.seek(0)
        _publish((file.name, path) for file, path in reversed(staged))
        if output is None:
            copyfileobj(report, stdout)
