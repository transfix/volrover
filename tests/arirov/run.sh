#!/usr/bin/env bash
# tests/arirov/run.sh: arirov's tests, on a released Ariadne host (ariglx, arirov's own).
#
#   tests/arirov/run.sh                       # ariglx from PATH (else arigl: no Python tests)
#   ARIGL=/path/to/ariglx tests/arirov/run.sh
#   ARIROV_SKIP_HOST_TESTS=REASON tests/arirov/run.sh   # only 1 and 2; the rest are skipped,
#                                             # saying REASON (ci/arirov/install-hosts.sh sets it
#                                             # when the newest host's libcvc is older than
#                                             # meta.min_libcvc)
#
#  1. The launcher: bin/arirov --dry-run, from the checkout and from a prefix the recipe's
#     build.sh installed into (recipes/arirov), with each of its options.
#  2. The arirov Python package (share/arirov/python/arirov), with a stand-in host: no Ariadne
#     host needed (test_arirov_package.py).
#  3. check: share/arirov/main.ari loads with no warning (its imports resolve against the host's
#     component library, every unit it includes is there, every function its programs call
#     exists in this host).
#  4. snapshot --terminal: the main window as text, its menu bar and its data browser, empty and
#     with two datasets named on the command line (tests/arirov/data), and the volume renderer:
#     VTK by default, volren or volslice when picked.
#  5. Python in the host (a scripting host only): an extension ($ARIROV_EXTENSIONS) loads and runs
#     in arirov's context, and, where there is a display, a program does (bin/arirov --app's
#     command line, as a snapshot --png: a Python program runs in a window, not --terminal).
#  6. snapshot --png: the main window against tests/arirov/golden/arirov.png, or the machine's own
#     arirov-$(uname -m).png where there is one (png_compare.py, libcvc's tolerance), where there is
#     a display (Xvfb in CI).
#  7. test: main.ari's tests: block (arigl test, libcvc's docs/ARIADNE.md §13), where there is a
#     display: each a tool's scripted run on data the test makes (Tools > HLS Surface on the
#     built-in bunny).
#
#  8. The shared-scene server (share/arirov/server, libcvc's docs/roadmap/ARIROV_SHARED_SCENE.md),
#     with arisrvx ($ARISRVX; ci/arirov/install-hosts.sh installs it): its tests under arisrvx's
#     Python, arisrvx check, and, where there is a display, end to end: the server on loopback
#     ports and the host's test runner in its room as a client, with a fixed device key.
#
# Not here yet (libcvc's apps roadmap §5.3, AR1 part 2): the scripted run of the other tools.
#
# Outputs (snapshots, logs) go to $ARIROV_TEST_OUT, else a temporary directory, and are kept.
set -uo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
root=$(cd "$here/../.." && pwd -P)
share=$root/share/arirov
main=$share/main.ari

skip_host=${ARIROV_SKIP_HOST_TESTS:-}
ARIGL=${ARIGL:-$(command -v ariglx || command -v arigl || true)}
if [ -z "$skip_host" ] && { [ -z "$ARIGL" ] || [ ! -x "$ARIGL" ]; }; then
  echo "tests: no host (put ariglx on PATH, or set ARIGL=/path/to/ariglx)" >&2
  exit 2
fi
case $ARIGL in /* | '') ;; *) ARIGL=$PWD/$ARIGL ;; esac
PYTHON=${PYTHON:-$(command -v python3 || command -v python || true)}

out=${ARIROV_TEST_OUT:-$(mktemp -d "${TMPDIR:-/tmp}/arirov-test.XXXXXX")}
mkdir -p "$out" && out=$(cd "$out" && pwd -P)
work=$(mktemp -d "${TMPDIR:-/tmp}/arirov-work.XXXXXX")
work=$(cd "$work" && pwd -P)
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
# CMD, stopped after SECS seconds if it still runs (a hang would otherwise last until the job's
# limit), saying so in its output. With no timeout(1) it runs unbounded.
bounded() {
  local secs=$1 rc
  shift
  command -v timeout >/dev/null 2>&1 || { "$@"; return; }
  timeout -k 10 "$secs" "$@"
  rc=$?
  if [ "$rc" = 124 ] || [ "$rc" = 137 ]; then echo "stopped: still running after $secs s"; fi
  return "$rc"
}
summary() {
  echo
  echo "$passed passed, $failed failed, $skipped skipped"
  [ "$failed" -eq 0 ]
}

echo "host: ${ARIGL:-none}"
echo "outputs: $out"

# --- 1. the launcher ----------------------------------------------------------------------------
# Stand-in hosts in a prefix of their own, so the launcher's choice is what is checked, not the
# host's behaviour.
fake=$work/fake/bin
mkdir -p "$fake" "$work/data"
printf '#!/bin/sh\nexit 0\n' >"$fake/arigl"
printf '#!/bin/sh\nexit 0\n' >"$fake/ariglx"
chmod +x "$fake/arigl" "$fake/ariglx"
: >"$work/data/vol.rawiv"
printf 'import arirov\n' >"$work/data/prog.py"

launch() { # launch NAME [ENV=VALUE...] -- [arirov args...]: bin/arirov's output and exit status
  local name=$1
  shift
  local envs=()
  while [ $# -gt 0 ] && [ "$1" != -- ]; do envs+=("$1"); shift; done
  shift
  # ${envs[@]+...}: macOS's bash 3.2 calls an empty array unbound under set -u.
  (cd "$work/data" && env ${envs[@]+"${envs[@]}"} sh "$root/bin/arirov" "$@") \
    >"$out/$name.txt" 2>&1
  echo "exit $?" >>"$out/$name.txt"
}

# The launcher lets main.ari reach arirov's server: its origin, as --dry-run prints it.
net="'--net-allow' 'https://paladin.sublevels.net'"
launch launcher-default ARIROV_ARIGL="$fake/ariglx" -- --dry-run
check "launcher: ariglx run on share/arirov/main.ari, with arirov's server's network" \
  "$out/launcher-default.txt" "$fake/ariglx 'run' $net '$main'" "exit 0"
launch launcher-server ARIROV_ARIGL="$fake/ariglx" ARIROV_SERVER_ORIGIN=https://example.org \
  -- --dry-run
check "launcher: ARIROV_SERVER_ORIGIN names another server" "$out/launcher-server.txt" \
  "$fake/ariglx 'run' '--net-allow' 'https://example.org' '$main'" "exit 0"
launch launcher-no-server ARIROV_ARIGL="$fake/ariglx" ARIROV_SERVER_ORIGIN=none -- --dry-run
check "launcher: ARIROV_SERVER_ORIGIN=none grants none" "$out/launcher-no-server.txt" \
  "$fake/ariglx 'run' '$main'" "exit 0"
launch launcher-path PATH="$fake:/usr/bin:/bin" -- --dry-run
check "launcher: ariglx from PATH" "$out/launcher-path.txt" "$fake/ariglx 'run' $net '$main'" \
  "exit 0"
launch launcher-no-python PATH="$fake:/usr/bin:/bin" -- --dry-run --no-python
check "launcher: --no-python runs the stock arigl" "$out/launcher-no-python.txt" \
  "$fake/arigl 'run' $net '$main'" "exit 0"
launch launcher-terminal ARIROV_ARIGL="$fake/ariglx" -- --dry-run --terminal --fps 30
check "launcher: --terminal, host flags before the document" "$out/launcher-terminal.txt" \
  "$fake/ariglx 'run' '--terminal' $net '--fps' '30' '$main'" "exit 0"
launch launcher-datasets ARIROV_ARIGL="$fake/ariglx" -- --dry-run -- vol.rawiv \
  https://example.org/a.rawiv missing.rawiv
check "launcher: datasets after --, an existing relative path made absolute" \
  "$out/launcher-datasets.txt" \
  "'$main' '$work/data/vol.rawiv' 'https://example.org/a.rawiv' 'missing.rawiv'" "exit 0"
launch launcher-app ARIROV_ARIGL="$fake/ariglx" -- --dry-run --app prog.py -- --x 1
check "launcher: --app runs the program with arirov's package on sys.path" \
  "$out/launcher-app.txt" \
  "$fake/ariglx 'run' $net '--python-path' '$share/python' '$work/data/prog.py' '--x' '1'" \
  "exit 0"
launch launcher-app-no-python PATH="$fake:/usr/bin:/bin" -- --dry-run --no-python --app prog.py
check "launcher: --app with --no-python is refused" "$out/launcher-app-no-python.txt" \
  "needs ariglx" "exit 2"
launch launcher-app-missing ARIROV_ARIGL="$fake/ariglx" -- --dry-run --app nope.py
check "launcher: --app with no such program is refused" "$out/launcher-app-missing.txt" \
  "no program nope.py" "exit 2"
launch launcher-none PATH=/usr/bin:/bin -- --dry-run
check "launcher: no ariglx says how to get one" "$out/launcher-none.txt" \
  "ariglx is not installed" "cvcpkg install ariglx" "--no-python" "exit 2"
launch launcher-help -- --help
check "launcher: --help" "$out/launcher-help.txt" "usage: arirov" "--no-python" "--app" "exit 0"

# The recipe's build.sh into a prefix, and the installed launcher finding its documents there.
prefix=$work/prefix
if CVC_SOURCE_DIR=$root CVC_INSTALL_DIR=$prefix bash "$root/recipes/arirov/build.sh" \
  >"$out/recipe-build.txt" 2>&1; then
  missing=''
  while read -r f; do
    case $f in */) [ -d "$prefix/$f" ] || missing="$missing $f" ;; *) [ -f "$prefix/$f" ] || missing="$missing $f" ;; esac
  done < <(sed -n '/^package:/,$s/^    - //p' "$root/recipes/arirov/recipe.yaml")
  while read -r f; do
    rel=${f#"$root"/}
    [ -f "$prefix/$rel" ] || missing="$missing $rel"
  done < <(find "$share/icons" "$share/python" -type f \( -name '*.png' -o -name '*.py' \))
  if [ -z "$missing" ]; then pass "recipe: build.sh installs every file the package lists"; else
    fail "recipe: build.sh did not install:$missing" "$out/recipe-build.txt"
  fi
  ARIROV_ARIGL="$fake/ariglx" sh "$prefix/bin/arirov" --dry-run >"$out/launcher-installed.txt" 2>&1
  check "launcher, installed: the prefix's documents" "$out/launcher-installed.txt" \
    "'run' $net '$prefix/share/arirov/main.ari'"
else
  fail "recipe: build.sh failed" "$out/recipe-build.txt"
fi

# --- 2. the arirov Python package, with a stand-in host -----------------------------------------
if [ -z "$PYTHON" ]; then
  skip "arirov package: no python"
elif "$PYTHON" "$here/test_arirov_package.py" >"$out/package-test.txt" 2>&1; then
  pass "arirov package: $(grep -m1 '^Ran ' "$out/package-test.txt")"
else
  fail "arirov package: test_arirov_package.py" "$out/package-test.txt"
fi

# A host too old to load arirov: 3-6 can't run on it.
if [ -n "$skip_host" ]; then
  for t in "check" "snapshot --terminal" "Python in the host" "snapshot --png" "test"; do
    skip "$t: $skip_host"
  done
  summary
  exit
fi

host=$(basename "$ARIGL")
# A display for the window snapshots (5's program, 6), or ARIROV_TEST_PNG=1 to try offscreen.
display=''
if [ -n "${DISPLAY:-}${WAYLAND_DISPLAY:-}" ] || [ "${ARIROV_TEST_PNG:-}" = 1 ]; then display=1; fi
# --- 3. check ------------------------------------------------------------------------------------
"$ARIGL" check "$main" >"$out/check.txt" 2>&1
echo "exit $?" >>"$out/check.txt"
check "$host check: it loads" "$out/check.txt" "exit 0"
# check attaches no relay session and no network, as run and test do, so it says the Shared session
# window's verbs (optional in requires:) are missing; a terminal has no network either. Any other
# warning fails.
optional_net="optional requirement (relay-open|relay-close|room-call|room-call-async|"
optional_net+="room-call-opts|http-upload|http-request) is not available"
grep -v -E "$optional_net" "$out/check.txt" >"$out/check-warnings.txt"
check_not "$host check: with no warning" "$out/check-warnings.txt" "warning"

# --- 4. snapshot --terminal ---------------------------------------------------------------------
"$ARIGL" snapshot --terminal --frames 60 --width 120 --height 40 "$main" >"$out/terminal.txt" 2>&1
echo "exit $?" >>"$out/terminal.txt"
check "$host snapshot --terminal: the menu bar" "$out/terminal.txt" \
  File View Tools Segmentation Meshing Help "exit 0"
check "$host snapshot --terminal: the data browser, empty" "$out/terminal.txt" \
  Data Open... Outputs
# A viewport (volume_grid's views) is an ImGui widget: a terminal draws a placeholder and says so.
grep -v "widget type 'viewport' has no registered handler" "$out/terminal.txt" |
  grep -v -E "$optional_net" >"$out/terminal-other.txt"
check_not "$host snapshot --terminal: no warning but the viewport placeholders" \
  "$out/terminal-other.txt" "warning"

# The datasets on the command line open at start, each in a slot of its own, and the volume is
# made current.
fixtures=$here/data
"$ARIGL" snapshot --terminal --frames 120 --width 140 --height 45 "$main" \
  "$fixtures/tiny.rawiv" "$fixtures/tet.off" >"$out/terminal-datasets.txt" 2>&1
echo "exit $?" >>"$out/terminal-datasets.txt"
check "$host snapshot --terminal: datasets named on the command line open" \
  "$out/terminal-datasets.txt" "tiny" "tet" "volume" "geometry" "Current volume: < tiny >" "exit 0"
grep -v "widget type 'viewport' has no registered handler" "$out/terminal-datasets.txt" |
  grep -v -E "$optional_net" >"$out/terminal-datasets-other.txt"
check_not "$host snapshot --terminal, with datasets: no warning but the viewport placeholders" \
  "$out/terminal-datasets-other.txt" "warning"

# The current volume is drawn by VTK's GPU ray caster unless the user picks another renderer in
# View > Volume rendering (render.renderer, a volume_render node's key); its window says which
# draws. --set writes the renderer before the node seeds it, so the node starts on the one it
# names. The window starts closed, and main.ari's state: block seeds that after any --set, so these
# runs read a copy of share/arirov whose main.ari seeds it open.
opened=$out/share-open
rm -rf "$opened"
cp -R "$share" "$opened"
sed 's/volume_rendering: { open: 0 }/volume_rendering: { open: 1 }/' "$share/main.ari" \
  >"$opened/main.ari"
for r in vtk volren volslice; do
  sets=()
  [ "$r" = vtk ] || sets=(--set "graphics.root.children.render.renderer=$r")
  "$ARIGL" snapshot --terminal --frames 120 --width 140 --height 45 ${sets[@]+"${sets[@]}"} \
    "$opened/main.ari" "$fixtures/tiny.rawiv" >"$out/terminal-render-$r.txt" 2>&1
  echo "exit $?" >>"$out/terminal-render-$r.txt"
  what="picked, $r draws it"
  [ "$r" = vtk ] && what="the volume is drawn by VTK by default"
  check "$host snapshot --terminal: $what" "$out/terminal-render-$r.txt" \
    "Volume rendering" "drawn by $r" "exit 0"
done

# --- 5. Python in the host ----------------------------------------------------------------------
# A scripting host runs `HOST python -c ...` as a plain python3; a stock one has no python command.
if "$ARIGL" python -c 'import sys' >/dev/null 2>&1; then
  ARIROV_EXTENSIONS=ext_probe "$ARIGL" snapshot --terminal --frames 60 --width 120 --height 40 \
    --python-path "$here" "$main" >"$out/extension.txt" 2>&1
  echo "exit $?" >>"$out/extension.txt"
  check "$host: an extension loads and runs in arirov's context" "$out/extension.txt" \
    "ext_probe: 1 frame, 0 datasets" "exit 0"
  # A Python program runs in a window (or snapshot --png); --terminal takes only a document.
  if [ -n "$display" ]; then
    "$ARIGL" snapshot --frames 60 --width 480 --height 360 --png "$out/app.png" \
      --python-path "$share/python" "$here/app_probe.py" >"$out/app.txt" 2>&1
    echo "exit $?" >>"$out/app.txt"
    # libcvc 4.0.16's GL runtime binding has no set_document_args, which Host.load(path, args)
    # (arirov.start) calls: the program can't load arirov on that host. A host with the fix runs it.
    if grep -q "has no attribute 'set_document_args'" "$out/app.txt"; then
      skip "$host: a program in arirov's context (--app): this ariglx's AriRuntime has no \
set_document_args (a libcvc bug; $out/app.txt)"
    elif [ -s "$out/app.png" ]; then
      check "$host: a program runs in arirov's context (--app)" "$out/app.txt" \
        "status: app_probe: twice 21 = 42" "exit 0"
    else
      fail "$host: a program runs in arirov's context (--app): no picture" "$out/app.txt"
    fi
  else
    skip "$host: a program in arirov's context (--app): no display (ARIROV_TEST_PNG=1: offscreen)"
  fi
else
  skip "Python in the host: $host is not a scripting host (ariglx)"
fi

# --- 6. snapshot --png against the golden -------------------------------------------------------
if [ -n "$display" ]; then
  "$ARIGL" snapshot --frames 60 --width 960 --height 720 --png "$out/arirov.png" "$main" \
    >"$out/png.txt" 2>&1
  echo "exit $?" >>"$out/png.txt"
  # A machine's own golden where it has one: llvmpipe draws the viewport's one-pixel grid lines a
  # little differently on aarch64 (arirov-aarch64.png) than on x86_64 (arirov.png).
  golden=golden/arirov.png
  [ -f "$here/golden/arirov-$(uname -m).png" ] && golden=golden/arirov-$(uname -m).png
  if [ -s "$out/arirov.png" ] && grep -q "exit 0" "$out/png.txt"; then
    if [ -z "$PYTHON" ]; then
      skip "$host snapshot --png: no python to compare it with its golden ($out/arirov.png)"
    elif "$PYTHON" "$here/png_compare.py" "$out/arirov.png" "$here/$golden" \
      >"$out/png-compare.txt" 2>&1; then
      pass "$host snapshot --png: $(cat "$out/png-compare.txt") ($golden)"
    else
      fail "$host snapshot --png: against tests/arirov/$golden" "$out/png-compare.txt"
    fi
  else
    fail "$host snapshot --png: no picture" "$out/png.txt"
  fi
else
  skip "snapshot --png: no display (ARIROV_TEST_PNG=1 tries offscreen anyway)"
fi

# --- 7. test: the tools' scripted runs ------------------------------------------------------------
# arigl test runs main.ari offscreen with its scene realized, so it needs a GL context, as
# snapshot --png does.
if [ -n "$display" ]; then
  "$ARIGL" test --timeout 300 "$main" >"$out/test.txt" 2>&1
  echo "exit $?" >>"$out/test.txt"
  check "$host test: main.ari's tests (Tools > HLS Surface)" "$out/test.txt" \
    "1 document, 0 failed" "exit 0"
else
  skip "test: no display (ARIROV_TEST_PNG=1 tries offscreen anyway)"
fi

# --- 8. the shared-scene server ------------------------------------------------------------------
srv=$share/server
ARISRVX=${ARISRVX:-$(command -v arisrvx || true)}
if [ -z "$ARISRVX" ] || [ ! -x "$ARISRVX" ]; then
  skip "server: no arisrvx (ci/arirov/install-hosts.sh installs it; or set ARISRVX)"
else
  # Its tests: the service under pycvc's ServerHarness, its HTTP app, the S3 store against a fake
  # bucket, and SigV4 against AWS's published examples.
  (cd "$srv" && "$ARISRVX" python -m pytest -q -p no:cacheprovider tests) \
    >"$out/server-pytest.txt" 2>&1
  echo "exit $?" >>"$out/server-pytest.txt"
  check "server: its tests under arisrvx's Python" "$out/server-pytest.txt" " passed" "exit 0"
  check_not "server: none of its tests failed or was skipped" "$out/server-pytest.txt" \
    " failed" " skipped" " error"

  port=${ARIROV_TEST_PORT:-17710}
  http=127.0.0.1:$((port + 3))
  relay=(--bind-writes on --room arirov --state-listen "127.0.0.1:$port"
    --media-listen "127.0.0.1:$((port + 1))" --ws-listen "127.0.0.1:$((port + 2))")
  mkdir -p "$work/srv"
  (cd "$srv" && ARIROV_DATA_DIR="$work/srv-check" ARIROV_HTTP_LISTEN=$http \
    "$ARISRVX" check main.py --doc server.ari "${relay[@]}") >"$out/server-check.txt" 2>&1
  echo "exit $?" >>"$out/server-check.txt"
  check "server: arisrvx check main.py with server.ari" "$out/server-check.txt" "main.py: ok" \
    "rov_upload_begin" "exit 0"

  # The client is the host's own test runner, which needs a GL context, as 6 and 7 do.
  if [ -z "$display" ]; then
    skip "server: end to end: no display (ARIROV_TEST_PNG=1 tries offscreen anyway)"
  else
    (cd "$srv" && ARIROV_DATA_DIR="$work/srv/data" ARIROV_HTTP_LISTEN=$http \
      ARIROV_PUBLIC_URL=http://$http exec "$ARISRVX" --python main.py --doc server.ari \
      "${relay[@]}" --device-pins "$work/srv/pins") >"$out/server.log" 2>&1 &
    served=$!
    for _ in $(seq 1 150); do
      grep -q 'relay up' "$out/server.log" 2>/dev/null && break
      sleep 0.2
    done
    # A test key, so the relay verifies this client's device: it is a guest, g and its tag.
    CVC_DEVICE_KEY=0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef \
      bounded 240 "$ARIGL" test --timeout 120 --relay "grpc://127.0.0.1:$port" --relay-room arirov \
      --net-allow "http://$http" "$srv/tests/e2e_client.ari" >"$out/server-e2e.txt" 2>&1
    echo "exit $?" >>"$out/server-e2e.txt"
    check "$host test: end to end, a guest pushes and pulls a dataset and sets the shared view" \
      "$out/server-e2e.txt" "1 document, 0 failed" "exit 0"
    # main.ari's Shared session window against the same server (its share_* tests, which run only
    # with share.test set; hls_surface runs again too): connect, the people and dataset tables,
    # a dataset loaded from the room and removed, the planes and transfer function both ways.
    CVC_DEVICE_KEY=0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef \
      bounded 420 "$ARIGL" test --timeout 300 --set share.test=1 \
      --set "share.url=grpc://127.0.0.1:$port" \
      --net-allow "http://$http" "$main" >"$out/server-window.txt" 2>&1
    echo "exit $?" >>"$out/server-window.txt"
    kill "$served" 2>/dev/null
    wait "$served" 2>/dev/null
    check "$host test: the Shared session window against the server" \
      "$out/server-window.txt" "1 document, 0 failed" "exit 0"
  fi
fi

summary
