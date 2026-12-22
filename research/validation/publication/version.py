"""Use one short checkout revision for both editions and all cross-checks."""

from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[3]


def checkout_for(root):
    """Resolve ordinary checkouts, linked worktrees and the workspace snapshot."""
    for path in (root, root / ".worktrees" / "main"):
        git = path / ".git"
        # The workspace can have an empty .git directory reserved by the host.
        if git.is_file() or (git / "HEAD").is_file():
            return path
    return None


checkout = checkout_for(ROOT)
rev = (
    subprocess.check_output(
        ["git", "-C", str(checkout), "rev-parse", "--short", "HEAD"], text=True
    ).strip()
    if checkout is not None
    else "unversioned"
)
