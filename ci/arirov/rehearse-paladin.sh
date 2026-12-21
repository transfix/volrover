#!/usr/bin/env bash
# rehearse-paladin.sh: rehearse deploy/arisrvx/install.sh on a throwaway Ubuntu 22.04 machine set up
# like paladin.sublevels.net, then check what it left. arirov.yml's server-deploy job runs it as
# root on a GitHub runner; never run it on a machine you keep (it edits Apache, /etc/hosts and the
# CA store, and adds a user and a service).
#
#   sudo bash ci/arirov/rehearse-paladin.sh BUNDLE.tar.gz
#
# The machine: Apache with paladin's 443 virtual host (certbot's layout: ServerName, certbot's
# options include, another site's ProxyPass, the certificate lines), a self-signed certificate for
# paladin.sublevels.net at Let's Encrypt's path and trusted by the system, and the name pointing at
# 127.0.0.1. Then:
#
#  1. install.sh BUNDLE --setup: the service comes up, healthy on loopback and through Apache.
#  2. What it left: the service, the include (once), the certificate copy and its modes, TLS on
#     7710, 7711 to 7713 on loopback only, the WebSocket route through Apache, the env file.
#  3. The certbot hook restarts the service, which comes back.
#  4. The same bundle again is refused, and nothing changes.
#  5. A bundle that passes `arisrvx check` but fails under systemd: install.sh switches back to the
#     one before, which serves again.
#  6. install.sh --setup again, on a new bundle: the env file and the vhost are left as they were.
set -euo pipefail
[[ $EUID -eq 0 ]] || { echo "rehearse-paladin.sh: run as root" >&2; exit 2; }
[[ $# -eq 1 ]] || { echo "usage: $0 BUNDLE.tar.gz" >&2; exit 2; }
tgz=$(realpath "$1")
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
kit=$(cd "$here/../../deploy/arisrvx" && pwd)
site=paladin.sublevels.net
le=/etc/letsencrypt/live/$site
vhost=/etc/apache2/sites-available/000-default-le-ssl.conf
fails=0
pass() { echo "PASS: $*"; }
fail() { echo "FAIL: $*"; fails=$((fails + 1)); }
check() { local what=$1; shift; if "$@"; then pass "$what"; else fail "$what"; fi; }
get() { curl -fsS -m 10 "$@"; }
# Restart Apache; if it won't start, say why before failing.
restart_apache() {
  systemctl restart apache2 && return 0
  apache2ctl configtest || true
  journalctl -u apache2 --no-pager -n 40 || true
  ss -ltnp | grep -E ':(80|443)\b' || true
  return 1
}

echo "=== a machine like paladin ==="
export DEBIAN_FRONTEND=noninteractive
apt-get update -qq
apt-get install -y -qq apache2 openssl ca-certificates >/dev/null
systemctl stop nginx 2>/dev/null || true
grep -q " $site\$" /etc/hosts || echo "127.0.0.1 $site" >>/etc/hosts
mkdir -p "$le" /etc/letsencrypt/renewal-hooks/deploy
openssl req -x509 -newkey rsa:2048 -nodes -days 2 -subj "/CN=$site" \
  -addext "subjectAltName=DNS:$site" -keyout "$le/privkey.pem" -out "$le/fullchain.pem" 2>/dev/null
cp "$le/fullchain.pem" /usr/local/share/ca-certificates/rehearse-paladin.crt
update-ca-certificates >/dev/null
cat >/etc/letsencrypt/options-ssl-apache.conf <<'EOF'
SSLEngine on
SSLProtocol all -SSLv2 -SSLv3 -TLSv1 -TLSv1.1
EOF
cat >"$vhost" <<EOF
<IfModule mod_ssl.c>
<VirtualHost *:443>
	ServerAdmin webmaster@localhost
	DocumentRoot /var/www/html
	ErrorLog \${APACHE_LOG_DIR}/error.log
	CustomLog \${APACHE_LOG_DIR}/access.log combined


ServerName $site
Include /etc/letsencrypt/options-ssl-apache.conf

ProxyPass /verlihub-api http://localhost:30000
ProxyPassReverse /verlihub-api http://localhost:30000
SSLCertificateFile $le/fullchain.pem
SSLCertificateKeyFile $le/privkey.pem
</VirtualHost>
</IfModule>
EOF
a2enmod -q ssl proxy proxy_http
a2ensite -q 000-default-le-ssl
restart_apache
get "https://$site/" >/dev/null && echo "Apache serves https://$site/"
before=$(sha256sum "$vhost" | cut -d' ' -f1)

echo "=== 1. install.sh --setup ==="
first=$(tar tzf "$tgz" | awk -F/ 'NR == 1 {print $1}')
out=$(bash "$kit/install.sh" "$tgz" --setup 2>&1) && rc=0 || rc=$?
echo "$out"
check "install.sh --setup exits 0" test "$rc" -eq 0
check "it reports health through Apache" grep -q '"ok":true' <<<"$out"
check "nothing says 'not through Apache'" bash -c '! grep -q "not through Apache" <<<"$1"' _ "$out"

echo "=== 2. what it left ==="
check "arirov.service is active" systemctl is-active --quiet arirov.service
check "arirov.service is enabled" systemctl is-enabled --quiet arirov.service
check "/opt/arirov points at $first" test "$(readlink /opt/arirov)" = "/opt/$first"
check "the service runs as arirov" \
  test "$(systemctl show -p User --value arirov.service)" = arirov
check "the vhost includes arirov's proxy once" \
  test "$(grep -c 'Include /etc/apache2/arirov-proxy.conf' "$vhost")" -eq 1
check "the include sits before the certificate lines" bash -c \
  'awk "/arirov-proxy.conf/ {i = NR} /SSLCertificateFile/ {c = NR} END {exit !(i && i < c)}" "$1"' \
  _ "$vhost"
check "the vhost before is kept" test -f "$vhost.before-arirov"
check "proxy_wstunnel is enabled" test -e /etc/apache2/mods-enabled/proxy_wstunnel.load
check "the env file is root:arirov 0640" \
  test "$(stat -c '%U:%G %a' /etc/arirov/arirov.env)" = "root:arirov 640"
check "the key copy is root:arirov 0640" \
  test "$(stat -c '%U:%G %a' /etc/arirov/tls/privkey.pem)" = "root:arirov 640"
check "the certificate copy matches Let's Encrypt's" cmp -s "$le/fullchain.pem" \
  /etc/arirov/tls/fullchain.pem
check "the data folder is arirov's" test "$(stat -c '%U %a' /var/lib/arirov)" = "arirov 750"
listen=$(ss -ltnH)
echo "$listen" | grep -E ':771[0-3]\b' || true
check "7710 listens on every address" grep -qE '(0\.0\.0\.0|\*|\[::\]):7710\b' <<<"$listen"
for p in 7711 7712 7713; do
  check "$p listens on loopback only" bash -c \
    'grep -qE "127\.0\.0\.1\]?:$1\b" <<<"$2" && ! grep -qE "(0\.0\.0\.0|\*|\[::\]):$1\b" <<<"$2"' \
    _ "$p" "$listen"
done
subject=$(openssl s_client -connect 127.0.0.1:7710 -servername "$site" -alpn h2 </dev/null \
  2>/dev/null | openssl x509 -noout -subject 2>/dev/null || true)
echo "7710's certificate: $subject"
check "7710 serves paladin's certificate over TLS" grep -q "CN *= *$site" <<<"$subject"
check "datasets through Apache" test "$(get "https://$site/arirov/datasets")" = "{}"
ws=$(curl -sS -m 5 -o /dev/null -w '%{http_code}' --http1.1 -H 'Connection: Upgrade' \
  -H 'Upgrade: websocket' -H 'Sec-WebSocket-Version: 13' \
  -H 'Sec-WebSocket-Key: dGhlIHNhbXBsZSBub25jZQ==' "https://$site/arirov-ws" 2>/dev/null || true)
echo "WebSocket upgrade through Apache: $ws"
check "the WebSocket route upgrades (101)" test "$ws" = 101
check "the other site's proxy is still there" grep -q 'ProxyPass /verlihub-api' "$vhost"

echo "=== 3. the certbot hook ==="
pid=$(systemctl show -p MainPID --value arirov.service)
RENEWED_LINEAGE=$le /etc/letsencrypt/renewal-hooks/deploy/arirov.sh
sleep 1
for _ in $(seq 1 60); do get http://127.0.0.1:7713/health >/dev/null 2>&1 && break; sleep 1; done
check "the hook restarted the service" \
  test "$(systemctl show -p MainPID --value arirov.service)" != "$pid"
check "it is healthy after the hook" get -o /dev/null http://127.0.0.1:7713/health
pid=$(systemctl show -p MainPID --value arirov.service)
RENEWED_LINEAGE=/etc/letsencrypt/live/elsewhere.example \
  /etc/letsencrypt/renewal-hooks/deploy/arirov.sh
check "another certificate's renewal leaves it alone" \
  test "$(systemctl show -p MainPID --value arirov.service)" = "$pid"

echo "=== 4. the same bundle again ==="
pid=$(systemctl show -p MainPID --value arirov.service)
if bash "$kit/install.sh" "$tgz" >/dev/null 2>&1; then fail "the same bundle again is refused"
else pass "the same bundle again is refused"; fi
check "the service wasn't restarted" \
  test "$(systemctl show -p MainPID --value arirov.service)" = "$pid"

work=$(mktemp -d)
repack() {  # repack NAME [broken]: the first bundle under another name, optionally broken
  rm -rf "${work:?}/$1"
  mkdir -p "$work/x" && tar xzf "$tgz" -C "$work/x" && mv "$work/x/$first" "$work/$1"
  if [[ ${2:-} == broken ]]; then
    # Passes `arisrvx check`, fails under systemd (which sets INVOCATION_ID).
    local bad='if os.environ.get("INVOCATION_ID"): raise SystemExit("rehearsal: broken")'
    sed -i "1i import os\\n$bad" "$work/$1/share/arirov/server/main.py"
  fi
  tar czf "$work/$1.tar.gz" -C "$work" "$1"
  rm -rf "${work:?}/x"
}

echo "=== 5. a bundle that fails under systemd ==="
repack "$first-broken" broken
out=$(bash "$kit/install.sh" "$work/$first-broken.tar.gz" 2>&1) && rc=0 || rc=$?
echo "$out" | tail -5
check "install.sh exits non-zero" test "$rc" -ne 0
check "it says it switched back, healthy" grep -q "back on $first, healthy" <<<"$out"
check "/opt/arirov points at $first again" test "$(readlink /opt/arirov)" = "/opt/$first"
check "the service is active again" systemctl is-active --quiet arirov.service
check "healthy again, through Apache" get -o /dev/null "https://$site/arirov/health"

echo "=== 6. --setup again, on a new bundle ==="
echo "# kept by the rehearsal" >>/etc/arirov/arirov.env
vh=$(sha256sum "$vhost" | cut -d' ' -f1)
repack "$first-next"
out=$(bash "$kit/install.sh" "$work/$first-next.tar.gz" --setup 2>&1) && rc=0 || rc=$?
echo "$out" | tail -3
check "install.sh --setup on a new bundle exits 0" test "$rc" -eq 0
check "/opt/arirov points at the new one" test "$(readlink /opt/arirov)" = "/opt/$first-next"
check "the env file is kept" grep -q '# kept by the rehearsal' /etc/arirov/arirov.env
check "the vhost is unchanged" test "$(sha256sum "$vhost" | cut -d' ' -f1)" = "$vh"
check "the vhost changed only once in all" test "$vh" != "$before"
check "healthy through Apache" get -o /dev/null "https://$site/arirov/health"

echo "=== the service's log ==="
journalctl -u arirov.service --no-pager -n 40 | cut -c1-200
rm -rf "$work"
echo "rehearse-paladin.sh: $fails failed"
exit $((fails > 0))
