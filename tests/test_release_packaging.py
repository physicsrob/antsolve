"""Metadata drift can survive unchanged package sources and a valid RECORD."""

from base64 import urlsafe_b64encode
from hashlib import sha256
from io import BytesIO
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZipFile

from experiments.lab.release import check
from tests import build_wheel, check_release, check_wheel


INFO = b"""Metadata-Version: 2.4
Name: nec-neo
Version: 1.0
Requires-Python: >=3.10
Description-Content-Type: text/markdown
Requires-Dist: numpy>=2.2, <3
Requires-Dist: torch<3,>=2.6

Guide
"""
ENTRY = b"[console_scripts]\nnec-neo = necneo.__main__:main\n"
PREFIX = "nec_neo-1.0"


class ReleaseGuides(unittest.TestCase):
    def test_overview_links_ship_in_the_source_archive(self):
        files = check_release.sources()
        for name in ("README.md", "CHANGELOG.md", "docs/accuracy.md"):
            overview = (check_release.ROOT / name).read_text(encoding="utf-8")
            for link in re.findall(r'(?:\]\(|src(?:set)?=")([^\s)"]+)', overview):
                path = link.split("#", 1)[0]
                if path and "://" not in path:
                    target = (Path(name).parent / path).as_posix()
                    self.assertIn(target, files, f"{name} links outside the source archive")


class ReleaseMetadata(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        (self.root / "docs").mkdir()
        (self.root / "docs/package.md").write_bytes(b"Guide\n")
        (self.root / "necneo").mkdir()
        self.version = self.root / "necneo/_version.py"
        self.version.write_bytes(b'__version__ = "1.0"\n')
        for target in (
            patch.object(check_wheel, "ROOT", self.root),
            patch.object(check_wheel, "SURFACE_SOURCES", ()),
            patch.object(check_release, "sources", return_value=set()),
        ):
            target.start()
            self.addCleanup(target.stop)

    def wheel(self, changes):
        files = {
            "METADATA": INFO,
            "WHEEL": b"Wheel-Version: 1.0\nRoot-Is-Purelib: true\nTag: py3-none-any\n",
            "entry_points.txt": ENTRY,
            "top_level.txt": b"necneo\n",
            **changes,
        }
        info = PREFIX + ".dist-info/"
        members = {info + name: data for name, data in files.items()}
        members["necneo/_version.py"] = self.version.read_bytes()
        path = self.root / (PREFIX + "-py3-none-any.whl")
        with ZipFile(path, "w") as archive:
            record = []
            for name, data in members.items():
                archive.writestr(name, data)
                digest = urlsafe_b64encode(sha256(data).digest()).rstrip(b"=").decode()
                record.append(f"{name},sha256={digest},{len(data)}\n")
            archive.writestr(info + "RECORD", "".join(record) + info + "RECORD,,\n")
        return check_wheel.verify_contents(path)

    def test_wheel_requires_the_supported_installation_contract(self):
        self.assertEqual(self.wheel({}), (1, "Guide\n"))
        for change, error in (
            ({"METADATA": INFO.replace(b">=3.10", b">=3.11")}, "Requires-Python"),
            ({"METADATA": INFO.replace(b">=2.6", b">=2.7")}, "dependency"),
            ({"METADATA": INFO.replace(b"numpy>=2.2, <3", b"numpy>=2.2")}, "dependency"),
            ({"WHEEL": b"Root-Is-Purelib: true\nTag: cp310-none-any\n"}, "py3-none-any"),
            ({"entry_points.txt": ENTRY + b"extra = other:run\n"}, "entry points"),
            ({"unexpected.txt": b"stray"}, "metadata files"),
        ):
            with self.subTest(change=change), self.assertRaisesRegex(ValueError, error):
                self.wheel(change)

    def test_version_matches_source_even_when_filename_and_metadata_agree(self):
        self.version.write_bytes(b'__version__ = "1.1"\n')
        with self.assertRaisesRegex(ValueError, "Version"):
            self.wheel({})

    def test_checkout_rejects_an_untracked_package_file(self):
        (self.root / ".git").mkdir()
        with patch.object(check_wheel.subprocess, "check_output", return_value=b""):
            with self.assertRaisesRegex(ValueError, "untracked.*_version.py"):
                self.wheel({})

    @unittest.skipUnless(os.name == "posix", "POSIX file modes")
    def test_clean_build_is_independent_of_checkout_modes_and_umask(self):
        (self.root / "pyproject.toml").write_text(
            '[build-system]\nrequires=["setuptools>=68"]\nbuild-backend="setuptools.build_meta"\n'
            '[project]\nname="nec-neo"\nversion="1.0"\n'
            '[tool.setuptools.package-data]\nnecneo=["*.cpp"]\n'
        )
        (self.root / "README.md").touch()
        (self.root / "MANIFEST.in").touch()
        (self.root / "necneo/__init__.py").touch()
        kernel = self.root / "necneo/kernel.cpp"
        kernel.write_text("// package data\n")
        stale = self.root / "build/lib/necneo/stale.py"
        stale.parent.mkdir(parents=True)
        stale.touch()

        def build(mask):
            kernel.chmod(0o666 & ~mask)
            previous = os.umask(mask)
            try:
                with (self.root / "log").open("wb") as log:
                    path = build_wheel.from_checkout(self.root / "dist", root=self.root, log=log)
            finally:
                os.umask(previous)
            self.assertEqual(kernel.stat().st_mode & 0o777, 0o666 & ~mask)
            with ZipFile(path) as wheel:
                self.assertNotIn("necneo/stale.py", wheel.namelist())
                self.assertEqual(wheel.getinfo("necneo/kernel.cpp").external_attr >> 16, 0o100644)
            return path.read_bytes()

        self.assertEqual(build(0o002), build(0o077))

    def source_files(self):
        egg = "nec_neo.egg-info/"
        files = {
            "PKG-INFO": INFO,
            "setup.cfg": b"",
            egg + "PKG-INFO": INFO,
            egg + "requires.txt": b"torch>=2.6,<3\nnumpy<3,>=2.2\n",
            egg + "top_level.txt": b"necneo\n",
            egg + "entry_points.txt": ENTRY,
            egg + "dependency_links.txt": b"\n",
            egg + "SOURCES.txt": b"",
        }
        files[egg + "SOURCES.txt"] = "\n".join(key for key in files if key.startswith(egg)).encode()

        return files

    def test_generated_source_metadata_must_agree(self):
        files = self.source_files()
        egg = "nec_neo.egg-info/"

        def verify(changes):
            data = check_release.normalized_archive(files | changes, PREFIX, 0)
            return check_release.verified_files(BytesIO(data), PREFIX)

        self.assertEqual(verify({}), files)
        for name, value, error in (
            ("PKG-INFO", INFO.replace(b"1.0", b"2.0"), "Version"),
            (egg + "PKG-INFO", INFO.replace(b"Guide", b"Outdated"), "description"),
            (egg + "requires.txt", b"numpy\ntorch\n", "dependency"),
            (egg + "entry_points.txt", ENTRY.replace(b"main\n", b"main2\n"), "entry points"),
            (egg + "SOURCES.txt", b"missing.py\n", "manifest"),
        ):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, error):
                verify({name: value})

    def test_replay_covers_this_wheel_and_checksums_cover_both_files(self):
        self.wheel({})
        wheel = self.root / (PREFIX + "-py3-none-any.whl")
        source = self.root / (PREFIX + ".tar.gz")
        source.write_bytes(check_release.normalized_archive(self.source_files(), PREFIX, 0))
        sidecar = self.root / (PREFIX + ".sha256")
        sidecar.write_text(
            "".join(f"{sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in (wheel, source))
        )
        suites = {
            name: dict(models=n, passed=n, regressions=[]) for name, n in check.MODELS.items()
        }
        report = dict(
            wheel=wheel.name,
            wheel_sha256=sha256(wheel.read_bytes()).hexdigest(),
            solver="nec2",
            baseline="compatibility-dev6",
            regressions=0,
            suites=suites,
        )
        self.assertEqual(check.verify(wheel, report)["package"], 1)
        for changes, error in (
            ({"wheel_sha256": "0" * 64}, "did not test"),
            ({"regressions": 1}, "successful NEC-2"),
            ({"suites": {}}, "missing replay"),
            (
                {"suites": suites | {"first": dict(models=104, passed=104, regressions=[])}},
                "suite first",
            ),
            (
                {"suites": suites | {"spot": dict(models=5, passed=5, regressions=["changed"])}},
                "suite spot",
            ),
        ):
            with self.subTest(changes=changes), self.assertRaisesRegex(ValueError, error):
                check.verify(wheel, report | changes)
        source.write_bytes(source.read_bytes() + b"changed")
        with self.assertRaisesRegex(ValueError, "both artifacts"):
            check.verify(wheel, report)
