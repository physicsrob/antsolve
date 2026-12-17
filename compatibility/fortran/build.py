"""Build three archived Fortran reference profiles without installing them system-wide.

    python3 -m compatibility.fortran.build --fetch

Subsequent builds can use an offline cache. See README.md for provenance,
compiler controls and known limits. No NEC algorithm is replaced here.
"""

import argparse
import hashlib
import io
import json
import platform
import re
import shutil
import subprocess
import tarfile
import zipfile
from pathlib import Path
from urllib.request import urlopen

FUNET = "https://www.nic.funet.fi/pub/ham/antenna/NEC/"
UBUNTU = "https://archive.ubuntu.com/ubuntu/pool/main/g/gcc-13/"
ARCHIVES = {
    "nec2_src.tar.Z": "4ebf127a4493f65403cb0c23bb55dd5d224346e35eb774d6ee900e41f74a5213",
    "nec2dx_src.zip": "8663b1f3abd1200f259bd635dfcef5d27f16a47c9e628eb9daff6ac975d71b38",
    "nec81.tar.Z": "537790f2e280eff3b9c395a764b2271da84727f204f7c059192fd2f9e6dcb423",
    "somnec.tar.Z": "8ef70ba83cf0404ba42fae76b7f0641f89b94fe7a16b68bdec09f12990e1c71d",
}
# Optional no-root GNU Fortran toolchain, only for matching Ubuntu 24.04 amd64 GCC.
PACKAGES = {
    "gfortran-13-x86-64-linux-gnu": "4392b033760d81d36b3fe632ddaf024cebd261d0c9567e8aa9d3d573ae06db17",
    "libgfortran-13-dev": "938547082a2f7f018ae31f0f7449efac2d32c5de7023119629b65fd783bf77a3",
}
DEB_VERSION = "13.3.0-6ubuntu2~24.04.2"
NEC81 = (
    "cmset datagn datagn2 eksc etmns factr factrs fbngf hintg intrp main2 mainsa netwk nfpat rdpat"
).split()
FLAGS = [
    "-std=legacy",
    "-O0",
    "-fno-align-commons",
    "-fno-automatic",
    "-ffp-contract=off",
    "-ffixed-line-length-72",
]
DOUBLE = ["-fdefault-real-8", "-fdefault-double-8"]
# A separate capacity control. Keep the original Sun-4 profile byte-stable.
CAPACITY = {
    "mainsa.f": ("LOADMX,NSMAX,NETMX/100,50,100/", "LOADMX,NSMAX,NETMX/30,30,30/"),
    "netwk.f": ("NDIMN,NDIMNP/100,101/", "NDIMN,NDIMNP/30,31/"),
}


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def digest(path):
    return sha(path.read_bytes())


def obtain(path, url, expected, fetch):
    if path.exists():
        data = path.read_bytes()
    elif fetch:
        with urlopen(url, timeout=60) as response:
            if not response.geturl().startswith("https://"):
                raise ValueError("Expected HTTPS")
            data = response.read(16 * 1024 * 1024)
    else:
        raise FileNotFoundError(f"Provide {path} from {url} or add --fetch")
    if sha(data) != expected:
        raise ValueError(f"SHA-256 mismatch for {path.name}. Expected {expected}, got {sha(data)}")
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as output:
            output.write(data)
    return data


def unpack(name, data):
    # Use a member allowlist. Never extract paths, examples, binaries or scripts.
    if name == "nec2dx_src.zip":
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            return {
                member: archive.read(member)
                for member in ("somnec2d.for", "nec2dx.f", "nec2dpar.inc")
            }
    names = {
        "nec2_src.tar.Z": ["nec2d.f", "NEC2DPAR.INC"],
        "nec81.tar.Z": [f"{stem}.f" for stem in NEC81],
        "somnec.tar.Z": ["somnec.for"],
    }[name]
    tar = subprocess.run(["gzip", "-cd"], input=data, stdout=subprocess.PIPE, check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(tar)) as archive:
        return {k: archive.extractfile(k).read() for k in names}


def portable(name, original):
    """Adapt obsolete host interfaces, preserving the physics and both card readers."""
    s = original.decode("ascii").replace("\r\n", "\n")
    if name == "nec2d.f":
        # VAX file opening, error reporting and clock. Use the no-op ERROR
        # alternative described in this source. Its VAX calls are commented out.
        s = s.replace(",READONLY,", ",ACTION='READ',")
        i = s.index("      SUBROUTINE ERROR\n")
        j = s.index("      SUBROUTINE ETMNS", i)
        s = s[:i] + "      SUBROUTINE ERROR\n      RETURN\n      END\n" + s[j:]
        i = s.index("      SUBROUTINE SECOND (CPUSECS)")
        s = s[:i] + s[s.index("      SUBROUTINE SFLDS", i) :]
        s = s.replace("CALL SECOND", "CALL CPU_TIME")
    elif name == "nec2dx.f":
        # The published g77 stopwatch calls ETIME with a nonportable real kind.
        # Keep the original FACTR/SOLVE and the active patch EQUIVALENCE aliases.
        i = s.index("      SUBROUTINE SECOND (CPUSECD)")
        s = s[:i] + s[s.index("      SUBROUTINE SFLDS", i) :]
        s = s.replace("CALL SECOND", "CALL CPU_TIME")
    elif name == "somnec2d.for":
        s = s[: s.index("      SUBROUTINE SECOND (CPUSECD)")]
        s = s.replace("CALL SECOND", "CALL CPU_TIME")
    elif name == "somnec.for":
        s = s.replace("      ACCEPT ", "      READ ")
    elif name.endswith(".f"):
        # NEC-81 Sun-4. Remove legacy debug directives and no-op writes,
        # some of which store into compiler constants at -O0.
        s = re.sub(r"(?m)^\$DEBUG\n", "", s)
        s = re.sub(r"(?m)^ *(IRESRV|LD|LD2|NUNIT|NBLKS|NEOF) *= *\1 *\n", "", s)
        s = s.replace("IFIX(XW1)", "INT(XW1)")
        s = s.replace("INTT(1)=HALL", "INTT(1)=TRANSFER(HALL,0)")
    return s.encode("ascii")


def control_source(name, source):
    if name not in CAPACITY:
        return source
    before, after = (b"\n      DATA " + s.encode("ascii") for s in CAPACITY[name])
    if source.count(before) != 1:
        raise ValueError(f"Expected one Sun-4 capacity declaration in {name}")
    return source.replace(before, after)


def output(*cmd):
    return subprocess.check_output(cmd, text=True, timeout=30).strip()


def noble_compiler(cache, directory, fetch):
    """Unpack two digest-checked packages, with no maintainer scripts or root access."""
    gcc = output("dpkg-query", "-W", "-f=${Version}", "gcc-13")
    if gcc != DEB_VERSION or output("gcc-13", "-dumpmachine") != "x86_64-linux-gnu":
        raise ValueError("The optional Ubuntu compiler requires matching x86_64 GCC " + DEB_VERSION)
    for name, expected in PACKAGES.items():
        path = cache / (name + ".deb")
        url = f"{UBUNTU}{name}_{DEB_VERSION}_amd64.deb"
        obtain(path, url, expected, fetch)
    directory.mkdir(parents=True)
    for name in PACKAGES:
        path = cache / (name + ".deb")
        subprocess.run(["dpkg-deb", "--extract", path, directory], check=True)
    runtime = Path(output("gcc-13", "-print-file-name=libgfortran.so.5")).resolve(strict=True)
    lib = directory / "usr/lib/x86_64-linux-gnu"
    lib.mkdir(parents=True, exist_ok=True)
    (lib / "libgfortran.so.5").symlink_to(runtime)
    return directory / "usr/bin/x86_64-linux-gnu-gfortran-13", [
        "-B/usr/lib/gcc/x86_64-linux-gnu/13/",
        "-B/usr/libexec/gcc/x86_64-linux-gnu/13/",
    ]


def build(directory, cache, fetch=False, fc=None, noble=False):
    directory = Path(directory).resolve()
    cache = Path(cache).resolve()
    if directory.exists():
        raise FileExistsError(f"Choose a new build directory. Already exists: {directory}")
    if not noble:
        name = fc or "gfortran"
        path = shutil.which(name)
        if not path:
            raise FileNotFoundError(f"GNU Fortran compiler not found: {name}")
        compiler, host_flags = Path(path).resolve(), []
    archives = {
        name: obtain(cache / name, FUNET + name, expected, fetch)
        for name, expected in ARCHIVES.items()
    }
    if noble:
        compiler, host_flags = noble_compiler(cache, directory / "toolchain", fetch)
    source = directory / "sources"
    source.mkdir(parents=True)
    # Both double-precision ports use the same include filename but different limits.
    dx_files = {"nec2dx.f": "dx/nec2dx.f", "nec2dpar.inc": "dx/NEC2DPAR.INC"}
    (source / "dx").mkdir()
    manifest = {
        "archive_base": FUNET,
        "archives": ARCHIVES,
        "packages": PACKAGES if noble else {},
        "package_urls": (
            {name: f"{UBUNTU}{name}_{DEB_VERSION}_amd64.deb" for name in PACKAGES} if noble else {}
        ),
        "compiler": output(compiler, "--version").splitlines()[0],
        "compiler_sha256": digest(compiler),
        "target": output(compiler, "-dumpmachine"),
        "platform": platform.system(),
        "sources": {},
        "executables": {},
    }
    for component in ["f951", "libgfortran.so.5", "libgfortran.a", "libquadmath.so"]:
        key = "-print-prog-name=" if component == "f951" else "-print-file-name="
        path = Path(output(compiler, *host_flags, key + component))
        if path.is_file():
            manifest[component + "_sha256"] = digest(path)
    for name, data in archives.items():
        for filename, original in unpack(name, data).items():
            adapted = portable(filename, original)
            destination = dx_files.get(filename, filename)
            (source / destination).write_bytes(adapted)
            manifest["sources"][destination] = {
                "member": filename,
                "archive": name,
                "original_sha256": sha(original),
                "build_sha256": sha(adapted),
            }
    control = directory / "control"
    control.mkdir()
    for stem in NEC81:
        name = stem + ".f"
        (control / name).write_bytes(control_source(name, (source / name).read_bytes()))
    targets = {
        "nec2d": (["nec2d.f"], DOUBLE),
        "nec2dx": (["nec2dx.f"], DOUBLE),
        "somnec2d": (["somnec2d.for"], DOUBLE),
        "nec81": ([f"{stem}.f" for stem in NEC81], ["-fdec-char-conversions"]),
        "somnec": (["somnec.for"], []),
    }
    targets["nec81_30"] = targets["nec81"]
    for target, (files, extra) in targets.items():
        working = {"nec81_30": control, "nec2dx": source / "dx"}.get(target, source)
        flags = FLAGS + extra + host_flags
        log = directory / f"{target}.log"
        cmd = [compiler, *flags, *files, "-o", directory / target]
        with log.open("wb") as f:
            result = subprocess.run(
                cmd, cwd=working, stdout=f, stderr=subprocess.STDOUT, timeout=180
            )
        if result.returncode:
            raise RuntimeError(f"Compiler failed. See {log}")
        manifest["executables"][target] = {
            "sha256": digest(directory / target),
            "flags": flags,
            "sources": [dx_files[f] for f in files] if target == "nec2dx" else files,
            "log_sha256": digest(log),
        }
    manifest["executables"]["nec2d"]["include"] = "NEC2DPAR.INC"
    manifest["executables"]["nec2dx"]["include"] = "dx/NEC2DPAR.INC"
    manifest["executables"]["nec81_30"]["overrides"] = {
        name: digest(control / name) for name in CAPACITY
    }
    (directory / "build.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path(".build/acquisition"))
    parser.add_argument("--output", type=Path, default=Path(".build/reference"))
    parser.add_argument("--fetch", action="store_true", help="Download missing pinned files")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--fc", help="GNU Fortran compiler path or command")
    group.add_argument("--noble", action="store_true", help="Use private Ubuntu 24.04 compiler")
    opts = parser.parse_args()
    record = build(opts.output, opts.cache, opts.fetch, opts.fc, opts.noble)
    for target, entry in record["executables"].items():
        print(entry["sha256"], opts.output / target)


if __name__ == "__main__":
    main()
