#!/usr/bin/env bash
# ci/arirov/bundle.sh: arirov as a release archive for this machine's platform. The archive is a
# hermetic cvcpkg prefix: ariglx from cvcpkg.org with its whole runtime closure (libcvc and its
# component library, cvcGL, vtk, ImGui, SDL3, CPython 3.12 with numpy and pycvc), as
# `cvcpkg install ariglx` lays it out, and arirov installed into it by its recipe's build.sh
# (recipes/arirov), as `cvcpkg install arirov` will. The machine it is unpacked on needs nothing
# else but what a desktop has: a display and an OpenGL driver (3.2 or newer). What only building
# against the prefix needs is left out: headers, static and import libraries, CMake and pkg-config
# files, debug symbols (on Windows they are most of its 2.6 GB: grpc's import libraries alone are
# 0.8 GB), and cvcpkg's activation scripts, which name the directory the prefix was installed in.
#
#   ci/arirov/bundle.sh ROOT [VERSION]       VERSION: a release tag (v2.1.0 names it 2.1.0); dev
#
#   ROOT/dist/arirov-VERSION-PLATFORM-ARCH.tar.gz   Linux; a .zip on macOS and Windows
#   ROOT/unpacked/arirov-VERSION-PLATFORM-ARCH       the archive, unpacked, where the checks run
#
# The prefix is built in ROOT/stage, archived and deleted, and the archive is unpacked in
# ROOT/unpacked: the checks run where nothing can reach the directory it was built in, as on a
# user's machine. Here, ariglx starts there with the archive's Python, and the launcher runs the
# archive's ariglx on the archive's main.ari. tests/arirov/run.sh, with ARIGL set to the `host`
# output, runs the rest; on a CI runner, which has no GPU, ci/arirov/software-gl.sh gives the
# `prefix` output a software OpenGL first.
#
# Outputs (arirov_output): stem, archive, prefix (the unpacked copy), host (its ariglx), libcvc,
# and releasable: true when the prefix's libcvc is at least share/arirov/main.ari's
# meta.min_libcvc. When it is not, the archive is still built and checked, with a warning, and
# ARIROV_SKIP_HOST_TESTS is set for run.sh (as ci/arirov/install-hosts.sh sets it); a release
# leaves such an archive out.
set -euo pipefail

[[ $# -ge 1 && $# -le 2 ]] || { echo "usage: $0 ROOT [VERSION]" >&2; exit 2; }
mkdir -p "$1"
root=$(cd "$1" && pwd)
version=${2:-dev}
version=${version#v}
# shellcheck source=common.sh
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"

case "$(uname -s)" in
  Linux) platform=linux ;;
  Darwin) platform=macos ;;
  MINGW* | MSYS* | CYGWIN*) platform=windows ;;
  *) echo "::error::arirov bundle: no archive for $(uname -s)" >&2; exit 1 ;;
esac
case "$(uname -m)" in
  x86_64 | amd64) arch=x86_64 ;;
  aarch64 | arm64) arch=arm64 ;;
  *) echo "::error::arirov bundle: no archive for $(uname -m)" >&2; exit 1 ;;
esac
stem=arirov-$version-$platform-$arch
stage=$root/stage/$stem
exe=
wtar=
if [ $platform = windows ]; then
  exe=.exe
  # Windows' own bsdtar writes and reads zip archives; Git Bash's GNU tar does neither.
  wtar=$(cygpath -u "$SYSTEMROOT")/System32/tar.exe
fi
rm -rf "$root/stage" "$root/dist" "$root/unpacked"
mkdir -p "$root/dist" "$root/unpacked"

# --- the prefix ---------------------------------------------------------------------------------
cvcpkg install ariglx --prefix "$stage" --config release --link shared --no-fallback-to-source
lock=$stage/share/libcvc-deps/lockfile.yaml
ariglx_v=$(arirov_lock_version "$lock" ariglx)
libcvc_v=$(arirov_lock_version "$lock" libcvc)
# Windows' ariglx links libcvc's CUDA build, which the lockfile names libcvc-cuda.
[ -n "$libcvc_v" ] || libcvc_v=$(arirov_lock_version "$lock" libcvc-cuda)
python_v=$(arirov_lock_version "$lock" python312)
want=$(arirov_min_libcvc)
[ -n "$ariglx_v" ] && [ -n "$libcvc_v" ] && [ -n "$want" ] || {
  echo "::error::could not read ariglx's ('$ariglx_v') or libcvc's ('$libcvc_v') version, or" \
    "arirov's min_libcvc ('$want')" >&2
  exit 1
}
echo "ariglx $ariglx_v, libcvc $libcvc_v, python312 $python_v; arirov needs libcvc $want"

CVC_SOURCE_DIR=$arirov_repo CVC_INSTALL_DIR=$stage bash "$arirov_repo/recipes/arirov/build.sh"

# What only building against the prefix needs, and cvcpkg's activation scripts.
before=$(du -sk "$stage" | cut -f1)
rm -rf "$stage/include" "$stage/cmake" "$stage/lib/cmake" "$stage/share/cmake" \
  "$stage/lib/pkgconfig" "$stage/share/pkgconfig" "$stage/libs"
find "$stage" -type f \( -name '*.a' -o -name '*.la' -o -name '*.lib' -o -name '*.pdb' \) -delete
rm -f "$stage"/bin/activate* "$stage/Scripts/activate.bat" "$stage/Scripts/Activate.ps1" \
  "$stage/Scripts/cvcpkg_deactivate.bat"
echo "the prefix: $((before / 1024)) MiB, $(($(du -sk "$stage" | cut -f1) / 1024)) MiB without them"
# Anything else that names this directory would be wrong once the archive is unpacked elsewhere.
named=$(grep -rlI -F -e "$stage" -e "$(cd "$stage" && pwd -W 2>/dev/null || echo "$stage")" \
  "$stage" 2>/dev/null | head -20 || true)
[ -z "$named" ] || echo "::warning::these files name the directory the prefix was built in:" $named

cat >"$stage/README-arirov.txt" <<EOF
arirov $version, $platform $arch

arirov is VolumeRover as an Ariadne application (https://github.com/transfix/volrover,
share/arirov): open volumes, surfaces and contours, browse them as datasets, and run VolumeRover's
tools on them.

This directory is a cvcpkg prefix: ariglx $ariglx_v (libcvc $libcvc_v, Python $python_v) and
everything it needs to run, from cvcpkg.org, with arirov installed into it. Nothing else needs to
be installed but what a desktop has: a display and an OpenGL driver, 3.2 or newer (on Linux, the
one libglvnd finds). The directory can be moved anywhere. What only building against it needs
(headers, static and import libraries, CMake files, debug symbols) is left out:
"cvcpkg install ariglx" makes the whole prefix.

  bin/arirov                     run it (Linux, macOS)
  bin\\arirov.cmd                 run it (Windows)
  bin/arirov -- vh4.rawiv        with datasets open
  bin/arirov --help              the rest

share/doc/arirov/README.md describes arirov, and share/libcvc-deps/lockfile.yaml lists every
package in this prefix with its version. On macOS, a downloaded archive is quarantined: run
xattr -dr com.apple.quarantine on this directory before the first run.
EOF

# --- the archive --------------------------------------------------------------------------------
cd "$root/stage"
case $platform in
  linux)
    archive=$root/dist/$stem.tar.gz
    tar czf "$archive" "$stem"
    ;;
  macos)
    archive=$root/dist/$stem.zip
    zip -qry "$archive" "$stem" # -y: the dylibs' symlinks stay symlinks
    ;;
  windows)
    archive=$root/dist/$stem.zip
    "$wtar" -a -c -f "$(cygpath -w "$archive")" "$stem"
    ;;
esac
cd "$root"
bytes=$(wc -c <"$archive" | tr -d ' ')
echo "$(basename "$archive"): $((bytes / 1048576)) MiB"
# A GitHub release asset is at most 2 GiB.
if [ "$bytes" -ge 2000000000 ]; then
  echo "::error::$(basename "$archive") is $bytes bytes, over a release asset's 2 GiB" >&2
  exit 1
fi
rm -rf "$root/stage"

# --- unpacked elsewhere -------------------------------------------------------------------------
case $platform in
  linux) tar xzf "$archive" -C "$root/unpacked" ;;
  macos) (cd "$root/unpacked" && unzip -q "$archive") ;;
  windows) (cd "$root/unpacked" && "$wtar" -x -f "$(cygpath -w "$archive")") ;;
esac
u=$root/unpacked/$stem
host=$u/bin/ariglx$exe
[ -x "$host" ] || { echo "::error::the archive has no bin/ariglx$exe" >&2; exit 1; }
[ -f "$u/share/arirov/main.ari" ] || { echo "::error::the archive has no arirov" >&2; exit 1; }

# ariglx starts there, and its Python is the archive's, numpy with it.
if ! py=$("$host" python -c 'import sys, numpy; print(sys.prefix)' 2>&1); then
  echo "::error::the unpacked ariglx's Python did not start:" >&2
  printf '%s\n' "$py" >&2
  exit 1
fi
py=$(printf '%s\n' "$py" | tail -1 | tr -d '\r')
# A directory's one name: Windows' (Git Bash mounts the temp directory as /tmp too, so a POSIX
# path has two), resolved.
where() {
  if [ $platform = windows ]; then
    cygpath -m "$1" | tr '[:upper:]' '[:lower:]'
  else
    (cd "$1" && pwd -P)
  fi
}
inside=false
if [ -d "$(if [ $platform = windows ]; then cygpath -u "$py"; else echo "$py"; fi)" ]; then
  case "$(where "$py")/" in "$(where "$u")/"*) inside=true ;; esac
fi
if [ $inside != true ]; then
  echo "::error::the unpacked ariglx's Python runs from '$py', not from the archive ($u)" >&2
  exit 1
fi
echo "ariglx's Python: $py"

# The launcher runs the archive's ariglx on the archive's main.ari.
if [ $platform = windows ]; then
  dry=$(cmd //c "$(cygpath -w "$u/bin/arirov.cmd")" --dry-run 2>&1 | tr -d '\r')
  want_host=$(cygpath -w "$host")
  want_main=$(cygpath -w "$u/share/arirov/main.ari")
else
  dry=$("$u/bin/arirov" --dry-run 2>&1)
  want_host=$host
  want_main=$u/share/arirov/main.ari
fi
case "$dry" in
  *"$want_host"*"$want_main"*) echo "launcher: $dry" ;;
  *)
    echo "::error::the unpacked launcher does not run the archive's ariglx on its main.ari:" >&2
    printf '%s\n' "$dry" >&2
    exit 1
    ;;
esac

arirov_output "stem=$stem"
# On Windows as D:/a/..., which actions/upload-artifact finds and Git Bash's /d/a/... it does not.
if [ $platform = windows ]; then
  arirov_output "archive=$(cygpath -m "$archive")"
else
  arirov_output "archive=$archive"
fi
arirov_output "prefix=$u"
arirov_output "host=$host"
arirov_output "libcvc=$libcvc_v"
if arirov_at_least "$libcvc_v" "$want"; then
  arirov_output "releasable=true"
else
  msg="$stem is built and checked, but not released: arirov needs libcvc $want or newer"
  msg="$msg (share/arirov/main.ari, meta.min_libcvc), and the newest ariglx on cvcpkg.org has"
  msg="$msg libcvc $libcvc_v. Its host tests are skipped."
  echo "::warning::$msg"
  if [[ -n "${GITHUB_STEP_SUMMARY:-}" ]]; then
    printf '### arirov archive: not released\n\n%s\n' "$msg" >>"$GITHUB_STEP_SUMMARY"
  fi
  arirov_setenv "ARIROV_SKIP_HOST_TESTS=libcvc $libcvc_v, arirov needs $want"
  arirov_output "releasable=false"
fi
