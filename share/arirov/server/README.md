# arirov's shared-scene server

arirov's clients share a scene through a room on an arisrvx relay: arigl natively over gRPC, the
browser page over WebSocket. This is the Python program arisrvx runs beside that room. It keeps
the room's datasets, which clients download from it and upload to it, and the shared view. The
design is libcvc's
[docs/roadmap/ARIROV_SHARED_SCENE.md](https://github.com/transfix/libcvc/blob/master/docs/roadmap/ARIROV_SHARED_SCENE.md).

```sh
cvcpkg install arisrvx pycvc-cp312 fastapi-cp312 uvicorn-cp312 --prefix /opt/arirov
ARIROV_DATA_DIR=/var/lib/arirov ARIROV_PUBLIC_URL=https://paladin.sublevels.net/arirov \
  /opt/arirov/bin/arisrvx --python main.py --doc server.ari --bind-writes on --room arirov \
    --device-pins /var/lib/arirov/device-pins \
    --state-listen 0.0.0.0:7710 --media-listen 127.0.0.1:7711 --ws-listen 127.0.0.1:7712
```

Always name the listen addresses: arisrvx serves its defaults (7700 to 7702) otherwise, which
another relay on the machine may hold. Add `--tls-cert PATH --tls-key PATH` for native clients to
dial `grpcs://`; the WebSocket listener stays plain, behind a reverse proxy that ends TLS.

## Guests and roles

Every caller is a guest, named by its device: `g` and the 16 hex digits of the device tag the relay
verified (`ctx.client["device"]`). The tag is the same on every connection and across the relay's
restarts (`--device-pins`), and another device can't claim it. A device that didn't prove its key
may read the room and load its datasets, and nothing more (`unverified`). Logins come later,
through the relay's authenticate hook.

| role | may |
|---|---|
| viewer | load datasets and follow the shared view |
| contributor | also upload datasets, rename and remove its own, change the view, add marks |
| admin | also remove or rename any dataset or mark, set roles (`rov_role_set`) and ban (`rov_ban`) |

A new guest is `ARIROV_DEFAULT_ROLE` (contributor). `ARIROV_ADMINS` names the admins. A ban
closes the guest's connections, drops its uploads and refuses its calls (`forbidden`).

## What the room is sent: `rov`

The server document (`server.ari`) publishes `rov`, which only this program writes:

| key | what |
|---|---|
| `rov.status` | `up` |
| `rov.server.{store, file_max, guest_max, store_max, chunk_size, used, default_role}` | the store and its caps, in bytes |
| `rov.datasets.<id>.{name, kind, size, sha256, url, owner, owner_name, added}` | each dataset; `url` downloads it |
| `rov.guests.<guest>.{name, role, banned}` | the guests seen |
| `rov.view.{dataset, tf, slice_x, slice_y, slice_z, rev}` | the shared view; `rev` counts its changes |
| `rov.view.marks.<id>.{x, y, z, label, owner}` | the view's marks |
| `rov.people.<pid>.{name, guest, role}` | who is in the room (`role` `unverified` for a device that didn't prove its key) |
| `rov.people.<pid>.camera.{azimuth, elevation, distance, cx, cy, cz}` | each one's main camera, as it last sent it |

A document can't write the room's participant tree, so a client is in `rov.people` by calling: every
call notes its caller, `rov_bye` takes it out, and so does its connection closing (where the relay
lists its connections) or 15 s with no call. arirov's window calls `rov_here` every 5 s. While the
relay lists its connection open, 150 s with no call: a page in a background tab may be held for
longer than 15 s, and a relay from libcvc 4.0.24 keeps a hidden page's link (`--idle-quiet-max-s`,
120 s by default).

A guest picks the name it goes by: the `name` it gives `rov_whoami` or `rov_here` (at most 64
characters), else the relay's username for it. That name is its row in `rov.people`, its name in
`rov.guests`, and the `owner_name` of what it uploads.

## Functions clients call

`(room-call "fn" (dict ...))`: one dict argument is the function's keyword arguments. A refusal
raises with its `code`: `forbidden` as a `PermissionError`, the others as a `RuntimeError`.

| function | arguments | needs | returns |
|---|---|---|---|
| `rov_whoami` | `name` (optional) | | `{guest, verified, name, role, used, pid}` |
| `rov_here` | `name` (optional) | | `#t` |
| `rov_bye` | | | `#t`, or `#f` when it wasn't in the room |
| `rov_camera_set` | any of `azimuth`, `elevation`, `distance`, `cx`, `cy`, `cz` | | `#t`; `#f` within 50 ms of the last |
| `rov_upload_begin` | `name`, `size` | contributor | `{upload, url, ticket, chunk_size, size}` |
| `rov_upload_cancel` | `upload` | its owner | `#t` |
| `rov_dataset_remove` | `id` | its owner or an admin | `#t` |
| `rov_dataset_rename` | `id`, `name` | its owner or an admin | `#t` |
| `rov_view_set` | `field` (`dataset`, `tf`, `slice_x`, `slice_y`, `slice_z`), `value` | contributor | the view's new `rev` |
| `rov_mark_add` | `x`, `y`, `z`, `label` | contributor | the mark's id |
| `rov_mark_remove` | `id` | its owner or an admin | `#t` |
| `rov_role_set` | `guest`, `role` | admin | `#t` |
| `rov_ban` | `guest`, `banned` (`#t`) | admin | `#t` |

The codes: `unverified`, `forbidden`, `bad_request` (a name arirov doesn't open, a size that isn't
a whole number, ...), `not_found`, `too_large` (past the file cap), `quota` (past the guest's or the
store's), `busy` (too many uploads under way), `conflict`.

## HTTP

The program serves these at `ARIROV_HTTP_LISTEN`, which a reverse proxy puts at
`ARIROV_PUBLIC_URL`:

- `GET /data/<sha256>/<name>`: a dataset's bytes, with `ETag`, ranges and immutable caching.
- `PATCH /upload/<upload>`: one chunk of an upload, as libcvc's `http-upload` sends it with
  `as: chunks`: the header `X-Arirov-Ticket` (from `rov_upload_begin`) and `Upload-Offset` (or
  `Content-Range`), which must be where the upload is. Each answer's `Upload-Offset` says where
  that is; the last one's body is `{done, id, sha256}`. A ticket lasts an hour.
- `GET /datasets`, `GET /health`.

A file is stored once under its SHA-256, however many datasets name it, and goes when the last
one does. Browsers may fetch and upload from the origins `ARIROV_ORIGINS` lists (CORS).

## Settings

From the environment:

| variable | default | what |
|---|---|---|
| `ARIROV_DATA_DIR` | `arirov-data` | the catalog, the guests, the view, the blobs (or the S3 store's local copies), uploads under way |
| `ARIROV_HTTP_LISTEN` | `127.0.0.1:7713` | where the HTTP service listens |
| `ARIROV_PUBLIC_URL` | `http://` and the listen address | the HTTP service's URL as clients reach it |
| `ARIROV_ORIGINS` | none | the page origins allowed to fetch and upload (CORS) |
| `ARIROV_DEFAULT_ROLE` | `contributor` | a new guest's role |
| `ARIROV_ADMINS` | none | admins' guest ids |
| `ARIROV_STORE_MAX`, `ARIROV_FILE_MAX`, `ARIROV_GUEST_MAX` | `10G`, `2G`, `4G` | the caps: all the blobs, one file, one guest's datasets |
| `ARIROV_UPLOADS_MAX` | `4` | uploads under way at once, per guest |
| `ARIROV_CHUNK_SIZE`, `ARIROV_CHUNK_MAX` | `8M`, `64M` | the chunk clients are told to send, and the most one may carry |
| `ARIROV_STORE` | `local` | `local`, or `s3` for a bucket (the catx Garage) |
| `ARIROV_S3_ENDPOINT`, `ARIROV_S3_BUCKET`, `ARIROV_S3_REGION`, `ARIROV_S3_PREFIX` | `garage` region | the bucket, path-style |
| `ARIROV_S3_ACCESS_KEY_ID`, `ARIROV_S3_SECRET_ACCESS_KEY` | | its key: keep them in a file only the service's user reads |
| `ARIROV_CACHE_MAX` | `4G` | with `s3`, the local copies of blobs it serves |

With `s3`, an upload is served from its local copy at once and sent to the bucket behind it (again
each minute until the bucket takes it, and after a restart). A copy the bucket has may be evicted;
the next download fetches it again. A copy of the catalog goes to `catalog/datasets.json`.

## Tests

```sh
arisrvx python -m pytest share/arirov/server/tests
```

They run the service under pycvc's `ServerHarness` (room-call and the published tree, with no relay)
and its HTTP app through httpx, the S3 store against a fake bucket, and SigV4 against AWS's
published examples. `tests/arirov/run.sh` runs them too, then `arisrvx check`, and, where there is
a display, the server end to end: arisrvx on loopback ports and `ariglx test` joining its room as a
client (`tests/e2e_client.ari`).
