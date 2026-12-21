#!/usr/bin/env bash
# bundle.sh: make an arirov server bundle for paladin (Linux x86_64) from cvcpkg.org's packages, on
# any machine with cvcpkg and Python 3 (Windows' Git Bash included): nothing is built or run here.
#
#   deploy/arisrvx/bundle.sh RELEASE OUT
#
# RELEASE is a libcvc release, 4.0.21, or 4.0.21+cvc.1 for one arisrvx revision, or latest (the
# newest Linux x86_64 arisrvx on cvcpkg.org; arirov.yml's rehearsal uses it). cvcpkg installs
# that arisrvx, the libcvc and pycvc-cp312 of the same release (pinned: their packages leave each
# other unpinned, and arisrvx with another release's libcvc would not match its ABI), FastAPI,
# uvicorn and httpx into OUT/arirov-RELEASE.prefix (curl comes with libcvc: install.sh checks with
# it, since paladin has none). bundle.py then copies what the server runs, and
# share/arirov/server from this checkout, into OUT/arirov-<arisrvx's version> and writes its
# .tar.gz, which deploy.sh takes to paladin. BUILT-FROM in it names the packages and the commit.
set -euo pipefail
[[ $# -eq 2 ]] || { echo "usage: $0 RELEASE OUT" >&2; exit 2; }
rel=$1
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
root=$(cd "$here/../.." && pwd)
mkdir -p "$2"
out=$(cd "$2" && pwd)
PYTHON=${PYTHON:-$(command -v python3 || command -v python || true)}
CVCPKG=${CVCPKG:-cvcpkg}
[[ -n $PYTHON ]] || { echo "bundle.sh: no python3 (set PYTHON)" >&2; exit 2; }
if [[ $rel == latest ]]; then
  found=$("$CVCPKG" search arisrvx --platform linux --arch x86_64 --link shared \
    --build-type release --json) ||
    { echo "bundle.sh: cvcpkg search failed (it needs cvcpkg[remote])" >&2; exit 1; }
  rel=$(printf '%s' "$found" | "$PYTHON" -I -c '
import json, re, sys
def key(v):
    m = re.fullmatch(r"(\d+)\.(\d+)\.(\d+)(?:\+cvc\.(\d+))?", v)
    return tuple(int(x or 0) for x in m.groups()) if m else (-1,)
vs = [p["version"] for p in json.load(sys.stdin)["packages"] if p["name"] == "arisrvx"]
print(max(vs, key=key) if vs else "")')
  [[ -n $rel ]] || { echo "bundle.sh: no Linux arisrvx on cvcpkg.org" >&2; exit 1; }
  echo "bundle.sh: latest is arisrvx $rel"
fi

P=$out/arirov-$rel.prefix
echo "=== cvcpkg install arisrvx==$rel libcvc==${rel%%+*} pycvc-cp312==${rel%%+*} ... ==="
rm -rf "$P"
"$CVCPKG" install "arisrvx==$rel" "libcvc==${rel%%+*}" "pycvc-cp312==${rel%%+*}" fastapi-cp312 \
  uvicorn-cp312 httpx-cp312 --prefix "$P" --platform linux --arch x86_64 --config release \
  --link shared --no-fallback-to-source >"$P.install.log" 2>&1 ||
  { tail -20 "$P.install.log"; exit 1; }
installed() { "$CVCPKG" list --installed --prefix "$P" | awk -v n="$1" '$1 == n {print $2}'; }
# On Linux x86_64 cvcpkg resolves libcvc to libcvc-cuda, whose libcvc links no CUDA library.
ARISRVX=$(installed arisrvx) PYCVC=$(installed pycvc-cp312)
LIBCVC=$(installed libcvc) libcvc=libcvc
[[ -n $LIBCVC ]] || LIBCVC=$(installed libcvc-cuda) libcvc=libcvc-cuda
[[ -n $ARISRVX && -n $LIBCVC && -n $PYCVC ]] ||
  { echo "bundle.sh: no arisrvx, libcvc or pycvc-cp312 in $P" >&2; exit 1; }
[[ ${ARISRVX%%+*} == "${LIBCVC%%+*}" && ${PYCVC%%+*} == "${LIBCVC%%+*}" ]] ||
  { echo "bundle.sh: arisrvx $ARISRVX, libcvc $LIBCVC, pycvc $PYCVC: not one release" >&2; exit 1; }

name=arirov-$ARISRVX
rm -rf "${out:?}/$name" "$out/$name.tar.gz"
commit=$(git -C "$root" rev-parse HEAD)
git -C "$root" diff --quiet HEAD -- share/arirov/server || commit="$commit with local changes"
{
  echo "arirov's server: volrover $commit"
  echo "built $(date -u +%Y-%m-%dT%H:%M:%SZ) by deploy/arisrvx/bundle.sh $rel"
  for pkg in arisrvx "$libcvc" pycvc-cp312 python312 fastapi-cp312 uvicorn-cp312 httpx-cp312 \
    curl; do
    echo "$pkg $(installed "$pkg")"
  done
} >"$out/$name.BUILT-FROM"
"$PYTHON" -I "$here/bundle.py" "$P" "$root/share/arirov/server" "$out/$name" \
  "$out/$name.BUILT-FROM"
rm -f "$out/$name.BUILT-FROM"
echo "$out/$name.tar.gz"
