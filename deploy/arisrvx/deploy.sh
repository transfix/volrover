#!/usr/bin/env bash
# deploy.sh: copy an arirov server bundle and this kit to paladin and run install.sh there, from a
# machine with PuTTY (plink, pscp), a saved session for catx-00 (paladin's LXD host) and Pageant
# holding its key.
#
#   deploy/arisrvx/deploy.sh BUNDLE.tar.gz [--setup]
#
# SESSION (default catx-00) names PuTTY's saved session. The files go to a folder of their own in
# catx-00's /tmp, then into paladin (lxc file push, project catx) at /root/arirov-deploy, and
# install.sh runs there as root with the same arguments. The folder on catx-00 is removed after.
set -euo pipefail
[[ $# -ge 1 && $# -le 2 ]] || { echo "usage: $0 BUNDLE.tar.gz [--setup]" >&2; exit 2; }
tgz=$1 setup=${2:-}
[[ -z $setup || $setup == --setup ]] || { echo "usage: $0 BUNDLE.tar.gz [--setup]" >&2; exit 2; }
[[ -f $tgz ]] || { echo "deploy.sh: no $tgz" >&2; exit 2; }
SESSION=${SESSION:-catx-00}
kit=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
stage=/tmp/arirov-deploy-$(date +%Y%m%d%H%M%S)-$$
base=$(basename "$tgz")

plink -batch "$SESSION" "mkdir -m 0700 $stage"
pscp -batch -q "$tgz" "$kit/install.sh" "$kit/arirov.service" "$kit/arirov.env" \
  "$kit/apache-arirov.conf" "$kit/certbot-arirov.sh" "$SESSION:$stage/"
# shellcheck disable=SC2029 # expanded here on purpose: the stage and the names are this run's
plink -batch "$SESSION" "set -e
  lxc exec paladin --project catx -- rm -rf /root/arirov-deploy
  lxc exec paladin --project catx -- install -d -m 0700 /root/arirov-deploy
  for f in $stage/*; do lxc file push \"\$f\" paladin/root/arirov-deploy/ --project catx; done
  rm -rf $stage
  lxc exec paladin --project catx -- bash /root/arirov-deploy/install.sh \
    /root/arirov-deploy/$base $setup"
