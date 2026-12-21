# arirov's shared-scene server on paladin.sublevels.net

How arirov's server (`share/arirov/server`, an arisrvx relay with a Python program beside its room)
runs on paladin, cy-pca's relay VM on catx-00. The design is libcvc's
[docs/roadmap/ARIROV_SHARED_SCENE.md][design] §2.6.

[design]: https://github.com/transfix/libcvc/blob/master/docs/roadmap/ARIROV_SHARED_SCENE.md
 cy-pca/provisioning's docs/ARIADNE-CONFERENCE-SERVER.md records the VM.

| | |
|---|---|
| native clients (arigl) | `grpcs://paladin.sublevels.net:7710`, TLS with paladin's certificate |
| browsers (the Pages app) | `wss://paladin.sublevels.net/arirov-ws`, Apache to `127.0.0.1:7712` |
| datasets, down and up | `https://paladin.sublevels.net/arirov/`, Apache to `127.0.0.1:7713` |
| media | `127.0.0.1:7711`, unused |
| the bundle in use | `/opt/arirov`, a link to `/opt/arirov-<release>`, never written to |
| settings | `/etc/arirov/arirov.env`; an S3 key in `/etc/arirov/s3.env` (both root:arirov 0640) |
| data | `/var/lib/arirov`: the catalog, the guests, the view, the blobs, the device-key pins |
| service | `arirov.service` (user `arirov`), `journalctl -u arirov` |

cyprty's relay (`arisrv` on 7700 to 7702) shares the VM: nothing here touches it. Every listen
address in `arirov.service` is named, because arisrvx otherwise serves 7700 to 7702.

## The files

- `bundle.sh RELEASE OUT`: installs arisrvx, the libcvc and pycvc of the same release, FastAPI,
  uvicorn and httpx for Linux x86_64 from cvcpkg.org (and cvcpkg's curl, which paladin lacks), and
  makes `OUT/arirov-<release>.tar.gz` of what the server runs (no headers, static libraries or
  tools), with `share/arirov/server` from this checkout and `BUILT-FROM`. It runs anywhere cvcpkg
  does, Windows included.
- `deploy.sh BUNDLE [--setup]`: from a machine with PuTTY, copies the bundle and this kit to
  paladin through catx-00 and runs `install.sh` there.
- `install.sh BUNDLE [--setup]`, on paladin as root: unpacks the bundle beside the others, checks it
  (`ldd`, then `arisrvx check`), with `--setup` makes the user, directories, env file, certificate
  copy, Apache proxy and unit, then switches `/opt/arirov` to it and restarts. If the new one
  doesn't come up, it switches back and waits for the old one's health.
- `arirov.service`, `arirov.env`, `s3.env.example`, `apache-arirov.conf`, `certbot-arirov.sh`:
  what `install.sh --setup` puts in place.

## Deploying a release

Ask Joe first, in the session doing it, and only deploy, restart or change the disk on his typed
word.

```sh
deploy/arisrvx/bundle.sh 4.0.21 /tmp/arirov-bundles      # its tar.gz's name is printed
# --setup the first time:
deploy/arisrvx/deploy.sh /tmp/arirov-bundles/arirov-4.0.21+cvc.1.tar.gz
```

Then check from outside: `curl https://paladin.sublevels.net/arirov/health`, and a client joining
`grpcs://paladin.sublevels.net:7710` (room `arirov`). An old bundle may go once nothing points at
it: `ls -l /opt/arirov`, then `rm -rf /opt/arirov-<old>`.

## Admins

A guest's id is `g` and its device tag. A client's own is in `rov_whoami`'s answer, and in
`rov.guests` once it has called anything. Add admins' ids to `ARIROV_ADMINS` in
`/etc/arirov/arirov.env` and `systemctl restart arirov`.

## Storage

The store starts local (`ARIROV_STORE=local`, blobs in `/var/lib/arirov/blobs`), capped at 10 GiB
with 2 GiB a file (`ARIROV_STORE_MAX`, `ARIROV_FILE_MAX`).

**paladin's disk.** It was 50 GiB with 13 GiB free on 2026-12-20, its root on catx-00's `level1`
pool (about 1.1 TiB free). Grow it on catx-00 before the store fills:

```sh
lxc config device set paladin root size=80GiB --project catx
lxc exec paladin --project catx -- lsblk /dev/sda           # the new size, if LXD grew it live
lxc exec paladin --project catx -- sh -c 'growpart /dev/sda 2 && resize2fs /dev/sda2'
```

If the guest doesn't see the new size (catx-00 runs LXD 5.0.13, which may not grow a running
VM's disk), it needs a restart (`lxc restart paladin --project catx`),
which takes cyprty's relay down too: do that only while cyprty's room is empty, and bring its
relay back after (cyprty's deploy/relay/deploy-relay.sh). arirov's comes back by itself.

**S3 on the catx Garage.** Garage (the `garage` VM, `http://10.10.10.42:3900`, region `garage`)
had 17 GiB free of its 512 GiB disk on 2026-12-20 (97% full), so check `garage status`'s
DataAvail first and grow the VM's disk before putting 10 GiB there. Then, on catx-00, with the
key's secret going from Garage into paladin's `s3.env` without being printed:

```sh
G="lxc exec garage --project catx --"
$G garage bucket create arirov-datasets
$G garage bucket set-quotas arirov-datasets --max-size 11GiB
$G garage key create arirov-paladin |
  awk '/^Key ID:/ {print "ARIROV_S3_ACCESS_KEY_ID=" $3}
       /^Secret key:/ {print "ARIROV_S3_SECRET_ACCESS_KEY=" $3}' |
  lxc exec paladin --project catx -- sh -c 'umask 027; cat > /etc/arirov/s3.env.key'
$G garage bucket allow --read --write arirov-datasets --key arirov-paladin
```

On paladin: put `s3.env.example`'s other lines and the two key lines in `/etc/arirov/s3.env`
(root:arirov 0640), remove `s3.env.key`, check the file has both key lines without printing them
(`grep -c '^ARIROV_S3_.*KEY.*=.' /etc/arirov/s3.env` says 2), set `ARIROV_STORE=s3` in
`arirov.env`, and restart. Datasets stored locally before the switch aren't moved: start the
bucket on an empty store, or move them first.
