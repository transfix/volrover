"""bundle.py: copy what arirov's server runs out of a Linux cvcpkg prefix (bundle.sh's) into a
bundle folder, on any machine (no ldd: it reads the ELF files' own dependency lists).

    python3 bundle.py PREFIX SERVER OUT BUILT-FROM

* ``bin/arisrvx`` and ``bin/curl`` (cvcpkg's, for install.sh's checks: paladin has none),
  Python's standard library and site-packages (no tests, pip or caches), and
  ``share/libcvc`` (the relay's world files), each where the prefix has it, so the binaries'
  RUNPATHs (``$ORIGIN/../lib`` and the like) still find their libraries.
* ``lib/``: every shared library the binary and Python's extension modules need, directly or not
  (their DT_NEEDED, followed through ``PREFIX/lib``), under its soname. Libraries the system
  provides (glibc's, libstdc++, libgcc_s) are left out; any other one that isn't in the prefix is
  an error.
* ``share/arirov/server`` from SERVER, without caches or tests, and BUILT-FROM (a text file).

Then it writes OUT.tar.gz with the modes paladin needs, whatever the machine's own (Windows has no
executable bit): owner root, directories and ``bin/`` 0755, everything else 0644.
"""

from __future__ import annotations

import shutil
import struct
import sys
import tarfile
from pathlib import Path

# What Ubuntu 22.04 (and any glibc system) provides itself.
SYSTEM = {
    "libc.so.6", "libm.so.6", "libpthread.so.0", "libdl.so.2", "librt.so.1", "libutil.so.1",
    "ld-linux-x86-64.so.2", "libgcc_s.so.1", "libstdc++.so.6", "libcrypt.so.1",
    "libresolv.so.2", "libanl.so.1",
    # Ubuntu's base too, for Python's nis and _uuid modules.
    "libnsl.so.2", "libtirpc.so.3", "libuuid.so.1",
}
SKIP_PY = {"test", "tests", "idlelib", "tkinter", "turtledemo", "ensurepip", "pip", "setuptools",
           "wheel", "__pycache__", "lib2to3", "pydoc_data"}


def elf_needed(path: Path) -> list[str] | None:
    """The DT_NEEDED names of a 64-bit little-endian ELF file, or None if it isn't one."""
    data = path.read_bytes()
    if data[:4] != b"\x7fELF" or data[4] != 2 or data[5] != 1:
        return None
    phoff, = struct.unpack_from("<Q", data, 0x20)
    phentsize, phnum = struct.unpack_from("<HH", data, 0x36)
    loads, dynamic = [], None
    for i in range(phnum):
        p_type, _, p_offset, p_vaddr, _, p_filesz, _, _ = struct.unpack_from(
            "<IIQQQQQQ", data, phoff + i * phentsize)
        if p_type == 1:
            loads.append((p_vaddr, p_offset, p_filesz))
        elif p_type == 2:
            dynamic = (p_offset, p_filesz)
    if dynamic is None:
        return []

    def offset(vaddr: int) -> int:
        for v, o, n in loads:
            if v <= vaddr < v + n:
                return o + vaddr - v
        raise ValueError(f"{path}: address {vaddr:#x} is in no segment")

    needed, strtab = [], None
    for at in range(dynamic[0], dynamic[0] + dynamic[1], 16):
        tag, val = struct.unpack_from("<qQ", data, at)
        if tag == 0:
            break
        if tag == 1:
            needed.append(val)
        elif tag == 5:
            strtab = offset(val)
    if strtab is None:
        return []
    out = []
    for n in needed:
        end = data.index(b"\0", strtab + n)
        out.append(data[strtab + n:end].decode())
    return out


def copytree(src: Path, dst: Path) -> list[Path]:
    """Copy src to dst, without SKIP_PY's folders or .pyc files; return the ELF files copied."""
    elves = []
    for p in sorted(src.rglob("*")):
        rel = p.relative_to(src)
        if any(part in SKIP_PY for part in rel.parts) or p.suffix in (".pyc", ".pyo", ".a"):
            continue
        q = dst / rel
        if p.is_dir():
            q.mkdir(parents=True, exist_ok=True)
            continue
        q.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(p, q)
        if p.name.endswith(".so") or ".so." in p.name:
            elves.append(q)
    return elves


def tar(out: Path) -> Path:
    """OUT.tar.gz of OUT, with paladin's modes."""
    def mode(info: tarfile.TarInfo) -> tarfile.TarInfo:
        info.uid = info.gid = 0
        info.uname = info.gname = "root"
        top_bin = info.name.split("/")[1:2] == ["bin"]
        info.mode = 0o755 if info.isdir() or top_bin else 0o644
        return info

    path = out.with_name(out.name + ".tar.gz")
    with tarfile.open(path, "w:gz") as tf:
        tf.add(out, arcname=out.name, filter=mode)
    return path


def main(prefix: Path, server: Path, out: Path, built_from: Path) -> int:
    if out.exists():
        print(f"bundle.py: {out} exists", file=sys.stderr)
        return 2
    lib = prefix / "lib"
    py = next(iter(sorted(lib.glob("python3.*"))), None)
    tools = ("arisrvx", "curl")
    if py is None or not all((prefix / "bin" / t).is_file() for t in tools):
        print(f"bundle.py: {prefix} has no bin/arisrvx, bin/curl or lib/python3.*",
              file=sys.stderr)
        return 2
    (out / "bin").mkdir(parents=True)
    for t in tools:
        shutil.copyfile(prefix / "bin" / t, out / "bin" / t)
    roots = [out / "bin" / t for t in tools]
    roots += copytree(py, out / "lib" / py.name)
    if (prefix / "share" / "libcvc").is_dir():
        copytree(prefix / "share" / "libcvc", out / "share" / "libcvc")
    for name in ("server.ari", "main.py", "README.md"):
        (out / "share/arirov/server").mkdir(parents=True, exist_ok=True)
        shutil.copyfile(server / name, out / "share/arirov/server" / name)
    copytree(server / "arirov_server", out / "share/arirov/server/arirov_server")

    # The libraries, by soname, followed through PREFIX/lib.
    todo, seen, missing = list(roots), set(), set()
    while todo:
        f = todo.pop()
        for name in elf_needed(f) or []:
            if name in seen or name in SYSTEM:
                continue
            seen.add(name)
            src = lib / name
            if not src.is_file():
                missing.add(f"{name} (for {f.name})")
                continue
            dst = out / "lib" / name
            shutil.copyfile(src, dst)
            todo.append(dst)
    if missing:
        print("bundle.py: not in the prefix and not the system's:\n  " +
              "\n  ".join(sorted(missing)), file=sys.stderr)
        return 1
    shutil.copyfile(built_from, out / "BUILT-FROM")
    size = sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
    path = tar(out)
    print(f"bundle.py: {out.name}: {len(seen)} libraries, {size / 2**20:.0f} MiB; "
          f"{path} {path.stat().st_size / 2**20:.0f} MiB")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 5:
        print("usage: bundle.py PREFIX SERVER OUT BUILT-FROM", file=sys.stderr)
        sys.exit(2)
    sys.exit(main(*(Path(a) for a in sys.argv[1:])))
