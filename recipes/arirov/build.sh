#!/usr/bin/env bash
# arirov: the app's documents, its icons, its Python package and the launcher. Nothing to compile.
set -euo pipefail

: "${CVC_SOURCE_DIR:?CVC_SOURCE_DIR must be set}"   # the volrover repo root (vendored)
: "${CVC_INSTALL_DIR:?CVC_INSTALL_DIR must be set}"

SRC="${CVC_SOURCE_DIR}/share/arirov"
SHARE="${CVC_INSTALL_DIR}/share/arirov"
DOC="${CVC_INSTALL_DIR}/share/doc/arirov"
install -d "${CVC_INSTALL_DIR}/bin" "${SHARE}/icons" "${SHARE}/python/arirov" "${DOC}"
install -m 0644 "${SRC}/main.ari" "${SHARE}/"
install -m 0644 "${SRC}"/icons/*.png "${SHARE}/icons/"
install -m 0644 "${SRC}"/python/arirov/*.py "${SHARE}/python/arirov/"
install -m 0755 "${CVC_SOURCE_DIR}/bin/arirov" "${CVC_INSTALL_DIR}/bin/arirov"
install -m 0644 "${CVC_SOURCE_DIR}/bin/arirov.cmd" "${CVC_INSTALL_DIR}/bin/arirov.cmd"
install -m 0644 "${CVC_SOURCE_DIR}/LICENSE" "${DOC}/"
install -m 0644 "${CVC_SOURCE_DIR}/share/arirov/README.md" "${DOC}/"
echo "cvcpkg: installed arirov -> ${SHARE}, ${CVC_INSTALL_DIR}/bin/arirov"
