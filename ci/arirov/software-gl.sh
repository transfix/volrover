#!/usr/bin/env bash
# ci/arirov/software-gl.sh: a software OpenGL (Mesa's llvmpipe) for the ariglx in PREFIX, on a CI
# runner with no GPU. ariglx draws with VTK, which needs OpenGL 3.2 or newer: without it, check
# warns and snapshot --terminal crashes (ariglx 4.0.16).
#
#   ci/arirov/software-gl.sh PREFIX [LOG]
#
#   Linux    Xvfb and Mesa from cvcpkg.org, installed into PREFIX beside vtk's libglvnd (which finds
#            libGLX_mesa.so.0 there through its $ORIGIN RUNPATH), and Xvfb started on :99, logging
#            to LOG (default: beside PREFIX). DISPLAY and Mesa's settings go to $GITHUB_ENV, or are
#            printed as exports when there is none.
#   Windows  mesa-dist-win's opengl32.dll and libgallium_wgl.dll in PREFIX/bin, beside ariglx.exe.
#            Windows looks there first, so they stand in for the runner's GDI OpenGL 1.1, which VTK
#            can't use, for that ariglx alone. A pinned release, checked against its SHA-256, as in
#            libcvc's CI (there is no Windows Mesa on cvcpkg.org).
#   macOS    nothing: Apple's software renderer draws.
#
# This sets up a test machine. A desktop has a display and a GL driver; the archives bundle.sh makes
# carry neither and draw with the machine's own.
set -euo pipefail

[[ $# -ge 1 && $# -le 2 ]] || { echo "usage: $0 PREFIX [LOG]" >&2; exit 2; }
prefix=$(cd "$1" && pwd)
log=${2:-$(dirname "$prefix")/xvfb.log}
# shellcheck source=common.sh
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"

case $(uname -s) in
  Linux)
    cvcpkg install xvfb mesa --prefix "$prefix" --config release --link shared
    "$prefix/bin/Xvfb" :99 -screen 0 1280x1024x24 >"$log" 2>&1 &
    for _ in $(seq 1 50); do
      [ -e /tmp/.X11-unix/X99 ] && break
      sleep 0.2
    done
    [ -e /tmp/.X11-unix/X99 ] ||
      { echo "::error::Xvfb did not come up on :99" >&2; cat "$log" >&2; exit 1; }
    arirov_setenv "DISPLAY=:99" "LIBGL_ALWAYS_SOFTWARE=1" "GALLIUM_DRIVER=llvmpipe"
    ;;
  MINGW* | MSYS* | CYGWIN*)
    tag=26.1.7
    want=c6e90c3117233b66f7816df05026a5fb0f88eaf7829bd07a1724b981487ec0bb
    url=https://github.com/pal1000/mesa-dist-win/releases/download/$tag/mesa3d-$tag-release-msvc.7z
    tmp=$(mktemp -d)
    curl -fsSL --retry 5 --retry-delay 15 -o "$tmp/mesa.7z" "$url"
    got=$(sha256sum "$tmp/mesa.7z" | cut -d' ' -f1)
    [ "$got" = "$want" ] ||
      { echo "::error::mesa3d $tag: SHA-256 $got, not the pinned $want" >&2; exit 1; }
    # e: without the archive's x64/ folder, so both land in bin.
    7z e -y "-o$(cygpath -w "$prefix/bin")" "$(cygpath -w "$tmp/mesa.7z")" \
      x64/opengl32.dll x64/libgallium_wgl.dll >/dev/null
    rm -rf "$tmp"
    for f in opengl32.dll libgallium_wgl.dll; do
      [ -s "$prefix/bin/$f" ] || { echo "::error::$f did not land in $prefix/bin" >&2; exit 1; }
    done
    echo "mesa3d $tag (llvmpipe) in $prefix/bin"
    arirov_setenv "GALLIUM_DRIVER=llvmpipe"
    ;;
  Darwin)
    echo "macOS: Apple's software renderer draws; nothing to install"
    ;;
  *)
    echo "::error::$(uname -s): no software OpenGL for this platform" >&2
    exit 1
    ;;
esac
