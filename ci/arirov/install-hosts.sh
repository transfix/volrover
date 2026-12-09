#!/usr/bin/env bash
# ci/arirov/install-hosts.sh: install the stock arigl from cvcpkg.org, as a person installs it
# (`cvcpkg install arigl`), and Xvfb with Mesa's software GL so it can draw on a runner with no
# desktop. arirov targets the released hosts, never a libcvc build (cy-pca/nicotina's CI does the
# same): a libcvc feature arirov needs ships in a libcvc release first.
#
#   ci/arirov/install-hosts.sh ROOT
#
#   ROOT/deps   a cvcpkg prefix with arigl and its runtime closure (libcvc and its component
#               library, cvcGL, vtk, ImGui, SDL3), and Xvfb and Mesa beside vtk's libglvnd
#
# When the newest arigl's libcvc is older than share/arirov/main.ari's meta.min_libcvc, that host
# can't load arirov. Then it says so (a warning and the job summary), sets ARIROV_SKIP_HOST_TESTS
# to the reason, so tests/arirov/run.sh runs only the tests that need no host (the launcher, the
# recipe) and marks the others skipped, and stops there. Otherwise it starts Xvfb on :99. Settings
# go to $GITHUB_ENV, or are printed as exports when there is none.
set -euo pipefail

[[ $# -eq 1 ]] || { echo "usage: $0 ROOT" >&2; exit 2; }
mkdir -p "$1"
root=$(cd "$1" && pwd)
deps=$root/deps
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
repo=$(cd "$here/../.." && pwd -P)

# setenv NAME=VALUE...: for the job's later steps ($GITHUB_ENV), else printed as exports.
setenv() {
  if [[ -n "${GITHUB_ENV:-}" ]]; then
    printf '%s\n' "$@" >>"$GITHUB_ENV"
  else
    printf 'export %q\n' "$@"
  fi
}

cvcpkg install arigl --prefix "$deps" --config release --link shared --no-fallback-to-source
lock=$deps/share/libcvc-deps/lockfile.yaml
sed -n '/^- name: \(arigl\|libcvc\)$/{p;n;p;}' "$lock"

# The libcvc it brought, as 4.0.16 (the lockfile's "version: 4.0.16+cvc.1"), against the one
# arirov needs (meta.min_libcvc).
have=$(sed -n '/^- name: libcvc$/{n;s/^[[:space:]]*version:[[:space:]]*//p;}' "$lock" | tr -d "\"'")
have=${have%%+*}
want=$(sed -n 's/^[[:space:]]*min_libcvc:[[:space:]]*\([0-9.]*\).*/\1/p' "$repo/share/arirov/main.ari")
[ -n "$have" ] && [ -n "$want" ] ||
  { echo "::error::could not read libcvc's version ('$have') or arirov's min_libcvc ('$want')" >&2; exit 1; }
if [ "$(printf '%s\n%s\n' "$want" "$have" | sort -V | head -1)" != "$want" ]; then
  msg="arirov needs libcvc $want or newer (share/arirov/main.ari, meta.min_libcvc); the newest"
  msg="$msg arigl on cvcpkg.org has libcvc $have. The host tests (arigl check, the snapshots) are"
  msg="$msg skipped until libcvc $want is released; the launcher and recipe tests still run."
  echo "::warning::$msg"
  if [[ -n "${GITHUB_STEP_SUMMARY:-}" ]]; then
    printf '### arirov: host tests skipped\n\n%s\n' "$msg" >>"$GITHUB_STEP_SUMMARY"
  fi
  setenv "ARIROV_SKIP_HOST_TESTS=libcvc $have, arirov needs $want"
  exit 0
fi
echo "libcvc $have (arirov needs $want or newer)"

cvcpkg install xvfb mesa --prefix "$deps" --config release --link shared

log=$root/xvfb.log
"$deps/bin/Xvfb" :99 -screen 0 1280x1024x24 >"$log" 2>&1 &
for _ in $(seq 1 50); do
  [ -e /tmp/.X11-unix/X99 ] && break
  sleep 0.2
done
[ -e /tmp/.X11-unix/X99 ] || { echo "::error::Xvfb did not come up on :99" >&2; cat "$log" >&2; exit 1; }

setenv "DISPLAY=:99" "LIBGL_ALWAYS_SOFTWARE=1" "GALLIUM_DRIVER=llvmpipe"
