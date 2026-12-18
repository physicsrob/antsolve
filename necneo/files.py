"""Stage file-adapter output without retaining full sweeps in memory."""

from contextlib import ExitStack, contextmanager, suppress
from io import BufferedWriter
import os
from pathlib import Path
from tempfile import NamedTemporaryFile, SpooledTemporaryFile

from .products import with_artifacts
from .writer import records


def _write_stdout(report, stdout):
    # A buffered write can succeed here and fail only at interpreter shutdown.
    # Send the report directly so failures still reach the publication guard.
    if isinstance(stdout, BufferedWriter):
        stdout.flush()
        stdout = stdout.raw
    while block := report.read(65536):
        remaining = memoryview(block)
        while remaining:
            count = stdout.write(remaining)
            if not count:
                raise OSError("cannot write the report to standard output")
            remaining = remaining[count:]
    stdout.flush()


@contextmanager
def _publish(staged):
    """Roll back our links on a collision or a failed stdout transfer."""
    published = []
    try:
        for stream, path in staged:
            os.link(stream.name, path)
            published.append((stream, path))
        yield
    except BaseException:
        # Only remove links to the exact files we just staged.
        for stream, path in reversed(published):
            with suppress(OSError):
                if os.path.samestat(os.fstat(stream.fileno()), path.lstat()):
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
        with _publish(reversed(staged)):
            if output is None:
                _write_stdout(report, stdout)
