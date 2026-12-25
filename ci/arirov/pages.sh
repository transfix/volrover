#!/usr/bin/env bash
# ci/arirov/pages.sh: arirov's browser page, for GitHub Pages: ariglx-web (ariglx built to wasm,
# with its embedded CPython) from cvcpkg.org, running share/arirov/main.ari, with the datasets
# libcvc's demos use (its examples/data/fem: VolRover's vh4.rawiv CT and TexMol's head.off) opened
# at start.
#
#   ci/arirov/pages.sh ROOT SITE
#
#   ROOT/web   a cvcpkg prefix with ariglx-web (platform wasm)
#   SITE       the site, for actions/upload-pages-artifact:
#                index.html            a redirect to arirov/
#                arirov/               ariglx-web's page and module (share/ariglx-web)
#                arirov/main.ari       arirov, with its icons and python/ (the arirov package)
#                arirov/data/          the demo datasets, fetched from transfix/libcvc at
#                                      $ARIROV_DEMO_REF (or copied from $ARIROV_DEMO_DIR, a libcvc
#                                      checkout's examples/data) and checked against their SHA-256
#                arirov/ariadne.config.json   the page's config: the datasets as arirov's
#                                      arguments, every file the document reads preloaded, and
#                                      arirov's server: its origin (--net-allow) and relay
#                                      (share.url), and a device key of the page's own
#
# The datasets are copies on the page's own origin, so opening them needs no network flag and no
# other origin's CORS. The Shared session window reaches arirov's server:
# ARIROV_SERVER_ORIGIN (https://paladin.sublevels.net) for its datasets, ARIROV_SERVER_WS
# (wss://paladin.sublevels.net/arirov-ws) for its relay; its ARIROV_ORIGINS lets the page's origin
# in. When the newest ariglx-web's libcvc is older than main.ari's
# meta.min_libcvc, the page could not load arirov: the site is still built and checked, the step
# warns, and its output is deploy=false. Otherwise deploy=true ($GITHUB_OUTPUT, else printed).
set -euo pipefail

[[ $# -eq 2 ]] || { echo "usage: $0 ROOT SITE" >&2; exit 2; }
mkdir -p "$1"
root=$(cd "$1" && pwd)
web=$root/web
site=$2
# shellcheck source=common.sh
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
share=$arirov_repo/share/arirov
PYTHON=${PYTHON:-$(command -v python3 || command -v python)}

# libcvc's demo data: a tag of transfix/libcvc, and each file's path under examples/data and hash.
ARIROV_DEMO_REF=${ARIROV_DEMO_REF:-v4.0.15}
demo_data=(
  "fem/vh4.rawiv 32b41a278d6bc6d7ae475d68bbba728afbe9dfe029a5fc1de1408d09b7acbc51"
  "fem/head.off 8ba25b2a3dca43a80815c333648baeb757c30615a6cd63b3a6a80c7cbffd4f34"
)

# --- ariglx-web, and whether its libcvc can load arirov -----------------------------------------
if [[ ! -f "$web/share/ariglx-web/index.html" ]]; then
  cvcpkg install ariglx-web --prefix "$web" --platform wasm --arch wasm32 --config release \
    --link static --no-fallback-to-source
fi
lock=$web/share/libcvc-deps/lockfile.yaml
have=
if [[ -f "$lock" ]]; then
  sed -n '/^- name: \(ariglx-web\|libcvc\|python312\)$/{p;n;p;}' "$lock"
  have=$(arirov_lock_version "$lock" libcvc)
  [[ -n "$have" ]] || have=$(arirov_lock_version "$lock" ariglx-web)
fi
want=$(arirov_min_libcvc)
[[ -n "$have" && -n "$want" ]] ||
  { echo "::error::could not read ariglx-web's libcvc ('$have') or arirov's min_libcvc ('$want')" >&2; exit 1; }
deploy=true
if ! arirov_at_least "$have" "$want"; then
  deploy=false
  msg="arirov needs libcvc $want or newer (share/arirov/main.ari, meta.min_libcvc); the newest"
  msg="$msg ariglx-web on cvcpkg.org has libcvc $have, which would refuse to load it. The page is"
  msg="$msg built and checked but not deployed until libcvc $want is released."
  echo "::warning::$msg"
  if [[ -n "${GITHUB_STEP_SUMMARY:-}" ]]; then
    printf '### arirov page: not deployed\n\n%s\n' "$msg" >>"$GITHUB_STEP_SUMMARY"
  fi
else
  echo "libcvc $have (arirov needs $want or newer)"
fi

# --- the site -----------------------------------------------------------------------------------
rm -rf "$site"
app=$site/arirov
mkdir -p "$app/icons" "$app/python/arirov" "$app/data"
site=$(cd "$site" && pwd)
cp -R "$web/share/ariglx-web/." "$app/"
cp "$share/main.ari" "$app/"
cp "$share"/icons/*.png "$app/icons/"
cp "$share"/python/arirov/*.py "$app/python/arirov/"

data_args=()
for entry in "${demo_data[@]}"; do
  read -r path sum <<<"$entry"
  name=$(basename "$path")
  if [[ -n "${ARIROV_DEMO_DIR:-}" ]]; then
    url=$ARIROV_DEMO_DIR/$path
    cp "$url" "$app/data/$name"
  else
    url=https://raw.githubusercontent.com/transfix/libcvc/$ARIROV_DEMO_REF/examples/data/$path
    curl -fsSL --retry 3 --retry-delay 2 -o "$app/data/$name" "$url"
  fi
  got=$(sha256sum <"$app/data/$name" | cut -d" " -f1)
  [[ $got == "$sum" ]] ||
    { echo "::error::$url: sha256 $got, expected $sum" >&2; exit 1; }
  data_args+=("data/$name")
done
cat >"$app/data/README.md" <<EOF
# arirov's demo datasets

The datasets libcvc's demos use, from transfix/libcvc's \`examples/data\` at $ARIROV_DEMO_REF
(its \`examples/data/fem/README.md\` says where each comes from):

- \`vh4.rawiv\`: a CT of a Visible Human torso, 128³ unsigned bytes (VolRover's
  \`src/SimpleExample/vh4.rawiv\`, also in this repository).
- \`head.off\`: a scanned human head, a closed triangle surface (TexMol's \`src/LBIE_lib/head.off\`).
EOF

# Every file the document reads that the page can't find by itself (doc_fetch fetches import:,
# load: and vinay: references, not a python: block's modules, the icons or a dataset).
preload=()
while IFS= read -r f; do preload+=("${f#"$app"/}"); done < <(
  find "$app/python" "$app/icons" "$app/data" -type f ! -name README.md | LC_ALL=C sort)

ARIROV_SERVER_ORIGIN=${ARIROV_SERVER_ORIGIN:-https://paladin.sublevels.net} \
  ARIROV_SERVER_WS=${ARIROV_SERVER_WS:-wss://paladin.sublevels.net/arirov-ws} \
  ARIROV_TITLE="arirov: VolumeRover in the browser" "$PYTHON" - "$app/ariadne.config.json" \
  "${#preload[@]}" "${preload[@]}" "${data_args[@]}" <<'PY'
import json, os, sys
out, n = sys.argv[1], int(sys.argv[2])
preload, args = sys.argv[3:3 + n], sys.argv[3 + n:]
config = {
    "title": os.environ["ARIROV_TITLE"],
    "src": "main.ari",
    # arirov's page runs arirov: a link can't swap in another document.
    "src_param": False,
    "args": args,
    "preload": preload,
    "fullscreen_button": True,
    # arirov's shared-scene server (File > Shared session...): its relay over the page's
    # WebSocket, and its datasets over https. A device key of the page's own (in localStorage)
    # lets the relay verify this browser, so the server knows it as the same guest each visit.
    "flags": ["--net-allow", os.environ["ARIROV_SERVER_ORIGIN"],
              "--set", "share.url=" + os.environ["ARIROV_SERVER_WS"]],
    "device_identity": True,
}
with open(out, "w", encoding="utf-8") as f:
    json.dump(config, f, indent=2)
    f.write("\n")
PY

cat >"$site/index.html" <<'EOF'
<!doctype html>
<meta charset="utf-8">
<title>arirov</title>
<meta http-equiv="refresh" content="0; url=arirov/">
<link rel="canonical" href="arirov/">
<p><a href="arirov/">arirov</a>: VolumeRover as an Ariadne application, in the browser.</p>
EOF
touch "$site/.nojekyll"

# --- check it -----------------------------------------------------------------------------------
"$PYTHON" - "$app" <<'PY'
import json, os, sys
app = sys.argv[1]
config = json.load(open(os.path.join(app, "ariadne.config.json"), encoding="utf-8"))
problems = []
for f in ["index.html", "arigl-web.js", "ariglx.js", "ariglx.wasm", "python312.zip", config["src"]]:
    if not os.path.isfile(os.path.join(app, f)):
        problems.append("missing " + f)
for f in config["preload"] + config["args"]:
    if not os.path.isfile(os.path.join(app, f)):
        problems.append("config names " + f + ", which is not there")
if not any(p.startswith("python/arirov/") for p in config["preload"]):
    problems.append("the arirov package is not preloaded")
flags = config.get("flags", [])
if "--net-allow" not in flags or not any(f.startswith(("share.url=wss://", "share.url=ws://")) for f in flags):
    problems.append("the server's origin and relay are not in its flags: %s" % flags)
if config.get("device_identity") is not True:
    problems.append("no device identity, so the relay can't verify the page")
if problems:
    sys.exit("arirov page: " + "; ".join(problems))
print("arirov page: %d preloaded files, datasets %s, flags %s"
      % (len(config["preload"]), config["args"], " ".join(config["flags"])))
PY
du -sh "$site" | sed 's/^/site: /'
arirov_output "deploy=$deploy"
