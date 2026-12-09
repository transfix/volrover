#!/usr/bin/env bash
# tests/arirov/run.sh: arirov's tests, on a stock arigl.
#
#   tests/arirov/run.sh                      # arigl from PATH
#   ARIGL=/path/to/arigl tests/arirov/run.sh
#   ARIROV_SKIP_HOST_TESTS=REASON tests/arirov/run.sh   # only 1; 2-4 are skipped, saying REASON
#                                            # (ci/arirov/install-hosts.sh sets it when the newest
#                                            # arigl's libcvc is older than meta.min_libcvc)
#
#  1. The launcher: bin/arirov --dry-run, from the checkout and from a prefix the recipe's
#     build.sh installed into (recipes/arirov), with each of its options.
#  2. arigl check: share/arirov/main.ari loads with no warning (its imports resolve against the
#     host's component library, every unit it includes is there, every function its programs call
#     exists in this host).
#  3. arigl snapshot --terminal: the main window as text, its menu bar and its data browser.
#  4. arigl snapshot --png: the main window against tests/arirov/golden/arirov.png
#     (png_compare.py, libcvc's tolerance), where there is a display (Xvfb in CI).
#
# Not here yet (libcvc's apps roadmap §5.3, AR1 part 2): the scripted run of each tool on a
# fixture. The stock hosts can't run one: `ari test` has no GL scene and arigl has no test command.
# libcvc ran it as a C++ test before arirov moved here (cvcgl_arirov, in transfix/libcvc#1755's
# history), and it comes back as test documents once arigl has one.
#
# Outputs (snapshots, logs) go to $ARIROV_TEST_OUT, else a temporary directory, and are kept.
set -uo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
root=$(cd "$here/../.." && pwd -P)
main=$root/share/arirov/main.ari

skip_host=${ARIROV_SKIP_HOST_TESTS:-}
ARIGL=${ARIGL:-$(command -v arigl || true)}
if [ -z "$skip_host" ] && { [ -z "$ARIGL" ] || [ ! -x "$ARIGL" ]; }; then
  echo "tests: no arigl (put it on PATH, or set ARIGL=/path/to/arigl)" >&2
  exit 2
fi
case $ARIGL in /* | '') ;; *) ARIGL=$PWD/$ARIGL ;; esac
PYTHON=${PYTHON:-$(command -v python3 || command -v python || true)}

out=${ARIROV_TEST_OUT:-$(mktemp -d "${TMPDIR:-/tmp}/arirov-test.XXXXXX")}
mkdir -p "$out" && out=$(cd "$out" && pwd -P)
work=$(mktemp -d "${TMPDIR:-/tmp}/arirov-work.XXXXXX")
trap 'rm -rf "$work"' EXIT

passed=0 failed=0 skipped=0
pass() { passed=$((passed + 1)); printf 'ok    %s\n' "$1"; }
fail() { failed=$((failed + 1)); printf 'FAIL  %s\n' "$1"; [ -n "${2:-}" ] && sed 's/^/      | /' "$2"; }
skip() { skipped=$((skipped + 1)); printf 'skip  %s\n' "$1"; }

# check NAME FILE TEXT...: FILE contains every TEXT, as fixed strings.
check() {
  local name=$1 file=$2 missing='' t
  shift 2
  for t in "$@"; do
    grep -qF -- "$t" "$file" || missing="$missing [$t]"
  done
  if [ -z "$missing" ]; then pass "$name"; else fail "$name: missing$missing" "$file"; fi
}
# check_not NAME FILE TEXT...: FILE contains none of them.
check_not() {
  local name=$1 file=$2 found='' t
  shift 2
  for t in "$@"; do
    grep -qiF -- "$t" "$file" && found="$found [$t]"
  done
  if [ -z "$found" ]; then pass "$name"; else fail "$name: found$found" "$file"; fi
}

echo "arigl: $ARIGL"
echo "outputs: $out"

# --- 1. the launcher ----------------------------------------------------------------------------
# A stand-in arigl in a prefix of its own, so the launcher's choice is what is checked, not the
# host's behaviour.
fake=$work/fake/bin
mkdir -p "$fake"
printf '#!/bin/sh\nexit 0\n' >"$fake/arigl"
printf '#!/bin/sh\nexit 0\n' >"$fake/ariglx"
chmod +x "$fake/arigl" "$fake/ariglx"

launch() { # launch NAME [ENV=VALUE...] -- [arirov args...]: bin/arirov's output and exit status
  local name=$1
  shift
  local envs=()
  while [ $# -gt 0 ] && [ "$1" != -- ]; do envs+=("$1"); shift; done
  shift
  env "${envs[@]}" sh "$root/bin/arirov" "$@" >"$out/$name.txt" 2>&1
  echo "exit $?" >>"$out/$name.txt"
}

launch launcher-default ARIROV_ARIGL="$fake/arigl" -- --dry-run
check "launcher: arigl run on share/arirov/main.ari" "$out/launcher-default.txt" \
  "$fake/arigl 'run' '$main'" "exit 0"
launch launcher-path PATH="$fake:/usr/bin:/bin" -- --dry-run
check "launcher: arigl from PATH" "$out/launcher-path.txt" "$fake/arigl 'run' '$main'" "exit 0"
launch launcher-python PATH="$fake:/usr/bin:/bin" -- --dry-run --python
check "launcher: --python runs ariglx" "$out/launcher-python.txt" "$fake/ariglx 'run' '$main'"
launch launcher-terminal ARIROV_ARIGL="$fake/arigl" -- --dry-run --terminal --fps 30 -- --x 1
check "launcher: --terminal, host flags before the document, its own after" \
  "$out/launcher-terminal.txt" "$fake/arigl 'run' '--terminal' '--fps' '30' '$main' '--x' '1'"
launch launcher-none PATH=/usr/bin:/bin -- --dry-run
check "launcher: no arigl says how to get one" "$out/launcher-none.txt" \
  "arigl is not installed" "cvcpkg install arigl" "exit 2"
launch launcher-help -- --help
check "launcher: --help" "$out/launcher-help.txt" "usage: arirov" "--python" "exit 0"

# The recipe's build.sh into a prefix, and the installed launcher finding its documents there.
prefix=$work/prefix
if CVC_SOURCE_DIR=$root CVC_INSTALL_DIR=$prefix bash "$root/recipes/arirov/build.sh" \
  >"$out/recipe-build.txt" 2>&1; then
  missing=''
  while read -r f; do
    case $f in */) [ -d "$prefix/$f" ] || missing="$missing $f" ;; *) [ -f "$prefix/$f" ] || missing="$missing $f" ;; esac
  done < <(sed -n '/^package:/,$s/^    - //p' "$root/recipes/arirov/recipe.yaml")
  for icon in "$root"/share/arirov/icons/*.png; do
    [ -f "$prefix/share/arirov/icons/$(basename "$icon")" ] || missing="$missing $(basename "$icon")"
  done
  if [ -z "$missing" ]; then pass "recipe: build.sh installs every file the package lists"; else
    fail "recipe: build.sh did not install:$missing" "$out/recipe-build.txt"
  fi
  ARIROV_ARIGL="$fake/arigl" sh "$prefix/bin/arirov" --dry-run >"$out/launcher-installed.txt" 2>&1
  check "launcher, installed: the prefix's documents" "$out/launcher-installed.txt" \
    "'run' '$prefix/share/arirov/main.ari'"
else
  fail "recipe: build.sh failed" "$out/recipe-build.txt"
fi

summary() {
  echo
  echo "$passed passed, $failed failed, $skipped skipped"
  [ "$failed" -eq 0 ]
}

# A host too old to load arirov: 2-4 can't run on it.
if [ -n "$skip_host" ]; then
  skip "arigl check: $skip_host"
  skip "arigl snapshot --terminal: $skip_host"
  skip "arigl snapshot --png: $skip_host"
  summary
  exit
fi

# --- 2. arigl check -----------------------------------------------------------------------------
"$ARIGL" check "$main" >"$out/check.txt" 2>&1
echo "exit $?" >>"$out/check.txt"
check "arigl check: it loads" "$out/check.txt" "exit 0"
check_not "arigl check: with no warning" "$out/check.txt" "warning"

# --- 3. arigl snapshot --terminal ---------------------------------------------------------------
"$ARIGL" snapshot --terminal --frames 60 --width 120 --height 40 "$main" >"$out/terminal.txt" 2>&1
echo "exit $?" >>"$out/terminal.txt"
check "arigl snapshot --terminal: the menu bar" "$out/terminal.txt" \
  File View Tools Segmentation Meshing Help "exit 0"
check "arigl snapshot --terminal: the data browser, empty" "$out/terminal.txt" \
  Data Open... Outputs
check_not "arigl snapshot --terminal: with no warning" "$out/terminal.txt" "warning"

# --- 4. arigl snapshot --png against the golden -------------------------------------------------
if [ -n "${DISPLAY:-}${WAYLAND_DISPLAY:-}" ] || [ "${ARIROV_TEST_PNG:-}" = 1 ]; then
  "$ARIGL" snapshot --frames 60 --width 960 --height 720 --png "$out/arirov.png" "$main" \
    >"$out/png.txt" 2>&1
  echo "exit $?" >>"$out/png.txt"
  if [ -s "$out/arirov.png" ] && grep -q "exit 0" "$out/png.txt"; then
    if [ -z "$PYTHON" ]; then
      skip "arigl snapshot --png: no python to compare it with its golden ($out/arirov.png)"
    elif "$PYTHON" "$here/png_compare.py" "$out/arirov.png" "$here/golden/arirov.png" \
      >"$out/png-compare.txt" 2>&1; then
      pass "arigl snapshot --png: $(cat "$out/png-compare.txt")"
    else
      fail "arigl snapshot --png: against tests/arirov/golden/arirov.png" "$out/png-compare.txt"
    fi
  else
    fail "arigl snapshot --png: no picture" "$out/png.txt"
  fi
else
  skip "arigl snapshot --png: no display (ARIROV_TEST_PNG=1 tries offscreen anyway)"
fi

summary
