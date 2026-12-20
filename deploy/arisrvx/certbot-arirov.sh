#!/bin/sh
# /etc/letsencrypt/renewal-hooks/deploy/arirov.sh: certbot runs it after it renews a certificate.
# arisrvx (user arirov) can't read certbot's private key, so this copies paladin's certificate to
# /etc/arirov/tls, which it can, and restarts arirov so it serves the new one. Its clients
# reconnect.
set -eu
live=/etc/letsencrypt/live/paladin.sublevels.net
[ "${RENEWED_LINEAGE:-$live}" = "$live" ] || exit 0
install -d -m 0750 -o root -g arirov /etc/arirov/tls
install -m 0644 -o root -g arirov "$live/fullchain.pem" /etc/arirov/tls/fullchain.pem
install -m 0640 -o root -g arirov "$live/privkey.pem" /etc/arirov/tls/privkey.pem
systemctl try-restart arirov.service
