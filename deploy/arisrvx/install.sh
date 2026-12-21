#!/usr/bin/env bash
# install.sh: install an arirov server bundle (bundle.sh's) on paladin and switch to it. Run as root
# on paladin; deploy.sh copies it there with the bundle and runs it.
#
#   install.sh BUNDLE.tar.gz [--setup]
#
# 1. Unpacks the bundle to /opt/arirov-NAME (NAME: the archive's top folder), never over one that
#    exists: a bundle in use is never written to.
# 2. Checks it before anything changes: `arisrvx check` on loopback ports nothing else uses, with
#    a scratch data directory.
# 3. With --setup (the first install, or to put the kit's files back): the user arirov, its
#    directories (/var/lib/arirov, /etc/arirov), the env file (only when there is none: an existing
#    one is the deployment's), the certificate copy and its certbot hook, Apache's proxy (/arirov/,
#    /arirov-ws: proxy_wstunnel, the include in the 443 host, a configtest before the reload) and
#    the systemd unit, enabled.
# 4. Points /opt/arirov at the new bundle, restarts arirov.service and waits for its health, on
#    loopback and through Apache. If the new one doesn't come up, it points back at the old one and
#    restarts that.
#
# Never touches cyprty's relay (arisrv on 7700 to 7702) or the other sites' Apache configuration
# beyond the one include line.
set -euo pipefail

[[ $EUID -eq 0 ]] || { echo "install.sh: run as root" >&2; exit 2; }
[[ $# -ge 1 && $# -le 2 ]] || { echo "usage: $0 BUNDLE.tar.gz [--setup]" >&2; exit 2; }
tgz=$1 setup=${2:-}
[[ -z $setup || $setup == --setup ]] || { echo "usage: $0 BUNDLE.tar.gz [--setup]" >&2; exit 2; }
kit=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
site=paladin.sublevels.net
vhost=/etc/apache2/sites-available/000-default-le-ssl.conf

# --- 1. unpack ------------------------------------------------------------------------------------
name=$(tar tzf "$tgz" | awk -F/ 'NR == 1 {print $1}')  # awk reads it all: no SIGPIPE for tar
[[ $name == arirov-* ]] || { echo "install.sh: $tgz is not an arirov bundle ($name)" >&2; exit 1; }
dest=/opt/$name
if [[ -e $dest ]]; then
  echo "install.sh: $dest exists; a bundle is never unpacked over another (remove it if unused)" >&2
  exit 1
fi
tar xzf "$tgz" -C /opt
chown -R root:root "$dest"
echo "unpacked $dest: $(head -1 "$dest/BUILT-FROM")"
missing=$(LD_LIBRARY_PATH='' ldd "$dest/bin/arisrvx" "$dest/bin/curl" \
  "$dest"/lib/python3.*/site-packages/_pycvc*.so 2>&1 | grep 'not found' || true)
if [[ -n $missing ]]; then
  echo "$missing"
  echo "install.sh: $dest needs libraries this machine doesn't have" >&2
  exit 1
fi

# --- 2. check -------------------------------------------------------------------------------------
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
if ! (cd "$scratch" && ARIROV_DATA_DIR=$scratch/data ARIROV_HTTP_LISTEN=127.0.0.1:17793 \
  "$dest/bin/arisrvx" check "$dest/share/arirov/server/main.py" \
  --doc "$dest/share/arirov/server/server.ari" --bind-writes on --room arirov \
  --state-listen 127.0.0.1:17790 --media-listen 127.0.0.1:17791 --ws-listen 127.0.0.1:17792) \
  >"$scratch/check.txt" 2>&1; then
  cat "$scratch/check.txt"
  echo "install.sh: arisrvx check failed; nothing changed but $dest" >&2
  exit 1
fi
grep -a 'main.py: ok' "$scratch/check.txt"

# --- 3. setup -------------------------------------------------------------------------------------
if [[ $setup == --setup ]]; then
  id arirov >/dev/null 2>&1 ||
    useradd --system --home-dir /var/lib/arirov --shell /usr/sbin/nologin arirov
  install -d -m 0750 -o arirov -g arirov /var/lib/arirov
  install -d -m 0750 -o root -g arirov /etc/arirov
  if [[ ! -e /etc/arirov/arirov.env ]]; then
    install -m 0640 -o root -g arirov "$kit/arirov.env" /etc/arirov/arirov.env
  fi
  # The unit first: the certificate hook's try-restart needs it to exist (and does nothing while
  # it isn't running).
  install -m 0644 -o root -g root "$kit/arirov.service" /etc/systemd/system/arirov.service
  systemctl daemon-reload
  systemctl enable arirov.service
  install -m 0755 -o root -g root "$kit/certbot-arirov.sh" \
    /etc/letsencrypt/renewal-hooks/deploy/arirov.sh
  RENEWED_LINEAGE=/etc/letsencrypt/live/$site /etc/letsencrypt/renewal-hooks/deploy/arirov.sh
  install -m 0644 -o root -g root "$kit/apache-arirov.conf" /etc/apache2/arirov-proxy.conf
  a2enmod -q proxy proxy_http proxy_wstunnel
  if ! grep -q 'Include /etc/apache2/arirov-proxy.conf' "$vhost"; then
    cp -p "$vhost" "$vhost.before-arirov"
    sed -i 's|^\(\s*\)SSLCertificateFile |\1Include /etc/apache2/arirov-proxy.conf\n&|' "$vhost"
    grep -q 'Include /etc/apache2/arirov-proxy.conf' "$vhost" ||
      { echo "install.sh: could not add the include to $vhost" >&2; exit 1; }
  fi
  if ! apache2ctl configtest; then
    [[ -e $vhost.before-arirov ]] && cp -p "$vhost.before-arirov" "$vhost"
    echo "install.sh: Apache's configuration fails its test; the vhost is put back" >&2
    exit 1
  fi
  systemctl reload apache2
fi
[[ -e /etc/systemd/system/arirov.service ]] ||
  { echo "install.sh: no arirov.service yet; run with --setup" >&2; exit 1; }

# --- 4. switch ------------------------------------------------------------------------------------
old=$(readlink /opt/arirov || true)
# paladin has no curl of its own: the bundle's (cvcpkg's), with Ubuntu's CA certificates. After a
# switch back it is the old bundle's, which is the one running.
curl=$dest/bin/curl
fetch() {
  "$curl" -fsS -m 5 --cacert /etc/ssl/certs/ca-certificates.crt "$1" 2>/dev/null
}
healthy() {
  for _ in $(seq 1 60); do
    if fetch http://127.0.0.1:7713/health >/dev/null; then return 0; fi
    sleep 1
  done
  return 1
}
ln -sfn "$dest" /opt/arirov.new && mv -T /opt/arirov.new /opt/arirov
systemctl reset-failed arirov.service 2>/dev/null || true
systemctl restart arirov.service
if healthy; then
  echo "arirov is up on $name: $(fetch "https://$site/arirov/health" || echo 'not through Apache')"
  journalctl -u arirov.service -n 12 --no-pager |
    grep -a -E 'relay up|serving|ERROR|Traceback' || true
else
  journalctl -u arirov.service -n 40 --no-pager
  if [[ -n $old ]]; then
    ln -sfn "$old" /opt/arirov.new && mv -T /opt/arirov.new /opt/arirov
    systemctl reset-failed arirov.service 2>/dev/null || true
    systemctl restart arirov.service
    curl=$old/bin/curl
    if healthy; then
      echo "install.sh: $name didn't come up; back on $(basename "$old"), healthy" >&2
    else
      echo "install.sh: $name didn't come up; back on $(basename "$old"), which isn't" \
        "healthy either" >&2
    fi
  fi
  exit 1
fi
