"""Expected distribution terms, checked independently of setuptools.

When the owner chooses terms, record the exact SPDX expression and paths
here alongside the declarations in pyproject.toml. Private evidence of
permission stays outside the distribution.
"""

from pathlib import PurePosixPath
import re


EXPRESSION = None
FILES = ()


def notice_paths(root):
    """Include approved files only. Report conventional notices left out of review."""
    names = set(FILES)
    for name in names:
        path = PurePosixPath(name)
        if path.is_absolute() or ".." in path.parts or "\\" in name or str(path) != name:
            raise ValueError(f"invalid notice path {name!r}")
        if not (root / name).is_file() or not (root / name).read_text("utf-8").strip():
            raise ValueError(f"missing or empty notice {name!r}")
    candidates = {
        path.name
        for path in root.iterdir()
        if re.match(
            r"^(licen[cs]e|copying|copyright|notice|authors|credits|third[-_]?party)",
            path.name,
            re.I,
        )
        and path.is_file()
    }
    candidates.update(
        path.relative_to(root).as_posix()
        for path in (root / "licenses").rglob("*")
        if path.is_file()
    )
    if missing := candidates - names:
        raise ValueError(f"unreviewed notice files {sorted(missing)}")
    return names


def verify_headers(headers):
    """Every artifact must carry the same explicit terms as the release plan."""
    for key, values in (
        ("License", []),
        ("License-Expression", [EXPRESSION] if EXPRESSION else []),
        ("License-File", list(FILES)),
    ):
        if sorted(headers.get_all(key, [])) != sorted(values):
            raise ValueError(f"expected {key} {values!r}, got {headers.get_all(key)!r}")
    if any(value.startswith("License ::") for value in headers.get_all("Classifier", [])):
        raise ValueError("unexpected license classifier")
    if EXPRESSION or FILES:
        version = headers.get_all("Metadata-Version", [])
        if len(version) != 1 or tuple(map(int, version[0].split("."))) < (2, 4):
            raise ValueError("license metadata requires Metadata-Version 2.4 or later")
