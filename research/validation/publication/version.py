"""Use one short checkout revision for both editions and all cross-checks."""

from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[3]
checkout = ROOT if (ROOT / ".git").exists() else ROOT / ".worktrees" / "main"
rev = subprocess.check_output(
    ["git", "-C", str(checkout), "rev-parse", "--short", "HEAD"], text=True
).strip()
