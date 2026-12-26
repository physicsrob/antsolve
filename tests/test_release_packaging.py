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

from tests import check_replay as check, release_inventory as inventory
from tests import build_wheel, check_release, check_wheel, release_terms


INFO = b"""Metadata-Version: 2.4
Name: antsolve
Version: 1.0
Requires-Python: >=3.10
Description-Content-Type: text/markdown
Requires-Dist: numpy>=2.2, <3
Requires-Dist: numba>=0.61.2,<1
Requires-Dist: torch<3,>=2.6

Guide
"""
ENTRY = b"[console_scripts]\nantsolve = antsolve.__main__:main\n"
PREFIX = "antsolve-1.0"


def with_header(header):
    return INFO.replace(b"\n\nGuide", b"\n" + header + b"\n\nGuide")


class ReleaseGuides(unittest.TestCase):
    def test_yagi_source_and_redesigns_credit_the_designer(self):
        files = check_release.sources()
        for name in ("dk7zb", "default", "redesign", "robust", "margin"):
            path = f"examples/yagi-{name}.nec"
            with self.subTest(path=path):
                self.assertIn(path, files)
                lines = (check_release.ROOT / path).read_text("ascii").splitlines()
                self.assertTrue(lines[0].startswith("CM "))
                self.assertIn("Martin Steyer, DK7ZB", lines[0])
                self.assertEqual(lines[1], "CM https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm")
                action = (
                    "published 4 mm" if name == "dk7zb" else "optimized by the Antsolve project"
                )
                self.assertIn(action, lines[2])
                self.assertTrue(all(s.startswith("CM ") and len(s) <= 78 for s in lines[:3]))

    def test_inventory_rejects_tracked_inputs_deleted_before_staging(self):
        tracked = {
            "antsolve/kernels/wire.py",
            "docs/guide.md",
            "examples/feed.py",
            "examples/data/yagi_default.json",
            "examples/half.nec",
            "docs/figures/dipole.svg",
            "CITATION.cff",
            "NOTICE",
            "licenses/origin.txt",
        }
        files = dict.fromkeys(tracked, b"test")
        inventory.verify_revision_inputs(tracked | {"research/notes.md"}, files)
        for name in sorted(tracked):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, re.escape(name)):
                inventory.verify_revision_inputs(tracked, {p: b"test" for p in tracked - {name}})

    def test_release_inventory_rejects_files_changed_or_added_since_revision(self):
        verified = dict(wheel_sha256="a", sdist_sha256="b")
        source = dict(different_bytes=[], untracked_members=list(check_release.GENERATED))
        result = dict(
            wheel=dict(sha256="a", metadata={}),
            sdist=dict(sha256="b", metadata={}),
            source_comparison=source,
        )
        with patch.object(check_release, "verify_pair", return_value=verified):
            inventory.check_pair("wheel", result)
            with self.assertRaisesRegex(ValueError, "differ from Git"):
                inventory.check_pair(
                    "wheel",
                    result | {"source_comparison": source | {"different_bytes": ["NOTICE"]}},
                )
            with self.assertRaisesRegex(ValueError, "generated"):
                inventory.check_pair(
                    "wheel",
                    result | {"source_comparison": source | {"untracked_members": ["README.md"]}},
                )

    def test_citation_tracks_the_package_version_and_license(self):
        root = check_release.ROOT
        citation = (root / "CITATION.cff").read_text(encoding="utf-8").splitlines()
        version_file = (root / "antsolve/_version.py").read_text(encoding="utf-8")
        (version,) = re.findall(r'^__version__ = "([^"]+)"$', version_file, re.MULTILINE)
        self.assertIn(f'version: "{version}"', citation)
        self.assertIn(f"license: {release_terms.EXPRESSION}", citation)

    def test_all_guide_links_ship_in_the_source_archive(self):
        check_release.verify_links(
            {name: (check_release.ROOT / name).read_bytes() for name in check_release.sources()}
        )

    def test_archive_links_resolve_from_each_page(self):
        files = {
            "docs/guide.md": b"""[Top](#top) [Package](../antsolve/) [Start](../README.md#start)
[External](https://example.com/outside) ![Sketch](./figures/a.svg)
<source srcset="figures/b.svg 1x, figures/c.svg 2x">
<img src='figures/d.svg'>""",
            "README.md": b"# Start",
            "antsolve/__init__.py": b"",
            **{f"docs/figures/{letter}.svg": b"<svg/>" for letter in "abcd"},
        }
        check_release.verify_links(files)
        for name in files.keys() - {"docs/guide.md"}:
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "docs/guide.md"):
                check_release.verify_links({k: v for k, v in files.items() if k != name})


class ReleaseMetadata(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        (self.root / "docs").mkdir()
        (self.root / "docs/package.md").write_bytes(b"Guide\n")
        (self.root / "antsolve").mkdir()
        self.version = self.root / "antsolve/_version.py"
        self.version.write_bytes(b'__version__ = "1.0"\n')
        for target in (
            patch.object(check_wheel, "ROOT", self.root),
            patch.object(release_terms, "EXPRESSION", None),
            patch.object(release_terms, "FILES", ()),
            patch.object(check_release, "sources", return_value=set()),
        ):
            target.start()
            self.addCleanup(target.stop)

    def wheel(self, changes, *, package_files=None):
        files = {
            "METADATA": INFO,
            "WHEEL": b"Wheel-Version: 1.0\nRoot-Is-Purelib: true\nTag: py3-none-any\n",
            "entry_points.txt": ENTRY,
            "top_level.txt": b"antsolve\n",
            **changes,
        }
        info = PREFIX + ".dist-info/"
        members = {info + name: data for name, data in files.items()}
        members["antsolve/_version.py"] = self.version.read_bytes()
        if package_files is not None:
            members.update(package_files)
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
            ({"METADATA": INFO.replace(b">=0.61.2", b">=0.61")}, "dependency"),
            ({"METADATA": INFO.replace(b"Requires-Dist: numba>=0.61.2,<1\n", b"")}, "dependency"),
            ({"METADATA": with_header(b"Requires-Dist: scipy")}, "dependency"),
            ({"WHEEL": b"Root-Is-Purelib: true\nTag: cp310-none-any\n"}, "py3-none-any"),
            ({"entry_points.txt": ENTRY + b"extra = other:run\n"}, "entry points"),
            (
                {"METADATA": with_header(b"License-Expression: LicenseRef-Fixture")},
                "License-Expression",
            ),
            ({"METADATA": with_header(b"License-File: NOTICE")}, "License-File"),
            ({"METADATA": with_header(b"License: unrestricted")}, "License"),
            ({"METADATA": with_header(b"Classifier: License :: Example")}, "classifier"),
            ({"unexpected.txt": b"stray"}, "metadata files"),
        ):
            with self.subTest(change=change), self.assertRaisesRegex(ValueError, error):
                self.wheel(change)

    def test_wheel_rejects_cpp_sources_and_headers(self):
        for name in ("antsolve/kernel.cpp", "antsolve/kernel.hpp"):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "package source"):
                self.wheel({}, package_files={name: b"// unexpected wheel member\n"})

    def test_project_notice_cannot_disappear_when_staging(self):
        (self.root / "NOTICE.txt").write_text("Local notice pending review\n")
        with self.assertRaisesRegex(ValueError, "NOTICE.txt"):
            self.wheel({})

    def test_wheel_staging_preserves_a_nested_notice(self):
        notice = "licenses/third-party/origin.txt"
        (self.root / notice).parent.mkdir(parents=True)
        data = b"only a test fixture\n"
        (self.root / notice).write_bytes(data)
        for name in ("README.md", "pyproject.toml", "MANIFEST.in"):
            (self.root / name).touch()

        def inspect(source, **kwargs):
            self.assertEqual((source / notice).read_bytes(), data)
            path = source / "staged.whl"
            path.touch()
            return path

        with patch.object(build_wheel, "from_source", side_effect=inspect):
            with patch.object(release_terms, "FILES", (notice,)):
                build_wheel.from_checkout(self.root / "dist", root=self.root)

    def test_reviewed_notice_bytes_and_identity_are_checked_in_both_archives(self):
        notice = "licenses/author.txt"
        data = b"Only a test fixture\n"
        (self.root / notice).parent.mkdir()
        (self.root / notice).write_bytes(data)
        headers = with_header(
            b"License-Expression: LicenseRef-Fixture\nLicense-File: licenses/author.txt"
        )
        changes = {"METADATA": headers, "licenses/" + notice: data}
        with patch.multiple(release_terms, EXPRESSION="LicenseRef-Fixture", FILES=(notice,)):
            self.assertEqual(self.wheel(changes), (1, "Guide\n"))
            with self.assertRaisesRegex(ValueError, "wheel notice"):
                self.wheel(changes | {"licenses/" + notice: b"stale"})
            with self.assertRaisesRegex(ValueError, "metadata files"):
                self.wheel({"METADATA": headers})
            with self.assertRaisesRegex(ValueError, "License-Expression"):
                self.wheel(changes | {"METADATA": INFO})
            with self.assertRaisesRegex(ValueError, "Metadata-Version"):
                self.wheel(changes | {"METADATA": headers.replace(b"2.4", b"2.3")})
            files = self.source_files()
            files[notice] = data
            egg = "antsolve.egg-info/"
            files["PKG-INFO"] = files[egg + "PKG-INFO"] = headers
            files[egg + "SOURCES.txt"] += ("\n" + notice).encode()

            def verify():
                archive = check_release.normalized_archive(files, PREFIX, 0)
                return check_release.verified_files(BytesIO(archive), PREFIX)

            with patch.multiple(check_release, ROOT=self.root, sources=lambda: {notice}):
                self.assertEqual(verify(), files)
                files[notice] = b"stale"
                with self.assertRaisesRegex(ValueError, "differs from checkout"):
                    verify()
                del files[notice]
                with self.assertRaisesRegex(ValueError, "missing archive"):
                    verify()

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
            '[project]\nname="antsolve"\nversion="1.0"\n'
            '[tool.setuptools.package-data]\nantsolve=["*.txt"]\n'
        )
        (self.root / "README.md").touch()
        (self.root / "MANIFEST.in").touch()
        (self.root / "antsolve/__init__.py").touch()
        sample = self.root / "antsolve/sample.txt"
        sample.write_text("package data\n")
        stale = self.root / "build/lib/antsolve/stale.py"
        stale.parent.mkdir(parents=True)
        stale.touch()

        def build(mask):
            sample.chmod(0o666 & ~mask)
            previous = os.umask(mask)
            try:
                with (self.root / "log").open("wb") as log:
                    path = build_wheel.from_checkout(self.root / "dist", root=self.root, log=log)
            finally:
                os.umask(previous)
            self.assertEqual(sample.stat().st_mode & 0o777, 0o666 & ~mask)
            with ZipFile(path) as wheel:
                self.assertNotIn("antsolve/stale.py", wheel.namelist())
                self.assertEqual(wheel.getinfo("antsolve/sample.txt").external_attr >> 16, 0o100644)
            return path.read_bytes()

        self.assertEqual(build(0o002), build(0o077))

    def source_files(self):
        egg = "antsolve.egg-info/"
        files = {
            "PKG-INFO": INFO,
            "setup.cfg": b"",
            egg + "PKG-INFO": INFO,
            egg + "requires.txt": b"torch>=2.6,<3\nnumpy<3,>=2.2\nnumba<1,>=0.61.2\n",
            egg + "top_level.txt": b"antsolve\n",
            egg + "entry_points.txt": ENTRY,
            egg + "dependency_links.txt": b"\n",
            egg + "SOURCES.txt": b"",
        }
        files[egg + "SOURCES.txt"] = "\n".join(key for key in files if key.startswith(egg)).encode()

        return files

    def test_generated_source_metadata_must_agree(self):
        files = self.source_files()
        egg = "antsolve.egg-info/"

        def verify(changes):
            data = check_release.normalized_archive(files | changes, PREFIX, 0)
            return check_release.verified_files(BytesIO(data), PREFIX)

        self.assertEqual(verify({}), files)
        for name, value, error in (
            ("PKG-INFO", INFO.replace(b"1.0", b"2.0"), "Version"),
            (egg + "PKG-INFO", INFO.replace(b"Guide", b"Outdated"), "description"),
            (egg + "requires.txt", b"numpy\ntorch\nnumba\n", "dependency"),
            (egg + "requires.txt", b"torch>=2.6,<3\nnumpy<3,>=2.2\n", "dependency"),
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
            "smoke": dict(models=12, passed=12, regressions=[]),
            "inventory": dict(models=150, passed=138, regressions=[]),
            "variants": dict(models=192, passed=192, regressions=[]),
            "first": dict(models=105, passed=104, regressions=[]),
            "second": dict(models=82, passed=80, regressions=[]),
            "spot": dict(models=5, passed=5, regressions=[]),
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
        improved = suites | {"second": suites["second"] | {"passed": 81}}
        self.assertEqual(check.verify(wheel, report | {"suites": improved})["package"], 1)
        for name, row in suites.items():
            for count in (row["passed"] - 1, row["models"] + 1):
                changed = suites | {name: row | {"passed": count}}
                with (
                    self.subTest(name=name, count=count),
                    self.assertRaisesRegex(ValueError, f"suite {name}"),
                ):
                    check.verify(wheel, report | {"suites": changed})
        for changes, error in (
            ({"wheel_sha256": "0" * 64}, "did not test"),
            ({"regressions": 1}, "successful NEC-2"),
            ({"regressions": False}, "successful NEC-2"),
            ({"suites": {}}, "missing replay"),
            (
                {"suites": suites | {"variants": dict(models=192, passed=1, regressions=[])}},
                "suite variants",
            ),
            (
                {"suites": suites | {"spot": dict(models=5.0, passed=5, regressions=[])}},
                "suite spot",
            ),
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
