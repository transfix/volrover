"""arirov's shared-scene service: what an arisrvx relay runs beside its room for arirov's clients
(libcvc's docs/roadmap/ARIROV_SHARED_SCENE.md).

* **Guests.** A caller is its verified device tag, ``g<hex>`` (``ctx.client["device"]``): unique,
  stable across reconnects and the relay's restarts (``--device-pins``), and not borrowable. A
  caller whose device didn't prove its key may load and follow, and nothing more.
* **Roles.** viewer < contributor < admin. A new guest gets ``default_role``; ``admins`` are
  admins; an admin sets the rest (``rov_role_set``) and bans (``rov_ban``).
* **Datasets.** Each is its bytes in the store, under their SHA-256, and an entry in the catalog,
  published at ``rov.datasets.<id>``. A client downloads ``GET /data/<sha256>/<name>`` and uploads
  with a ticket from ``rov_upload_begin``: ``PATCH /upload/<id>`` chunks, each at the
  ``Upload-Offset`` the server answered last, as libcvc's ``http-upload`` sends them.
* **The shared view** is ``rov.view``: the dataset, the transfer function's model, the slices and
  the marks, changed through ``rov_view_set``, ``rov_mark_add`` and ``rov_mark_remove``.
* **The people** are ``rov.people.<pid>``: each participant that has called (its name, guest id,
  role and camera). A document can't write the room's participant tree, so a client is present by
  calling: ``rov_whoami`` as it joins, ``rov_here`` every few seconds, ``rov_camera_set`` as its
  camera moves, and ``rov_bye`` as it leaves. One the relay reports gone has left, and so has one
  not heard from in ``PEOPLE_STALE_S`` (``PEOPLE_QUIET_MAX_S`` while the relay lists its connection
  open: a page in a background tab).

Everything runs on the program's loop (arisrvx's script thread). The relay applies what the
service writes under ``rov`` on its next room step, and every client is sent it.
"""

from __future__ import annotations

import asyncio
import hashlib
import hmac
import logging
import math
import os
import re
import secrets
import shutil
import time
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import quote

from fastapi import FastAPI, Request
from fastapi.responses import FileResponse, JSONResponse
from pycvc.ariadne import CallError, export
from starlette.requests import ClientDisconnect

from .catalog import Catalog, Guests, read_json, write_json
from .config import GUEST_ID, KINDS, ROLES, Config
from .store import make_store

log = logging.getLogger("arirov")

NS = "rov"  # the namespace the server document publishes
VIEW_FIELDS = ("dataset", "tf", "slice_x", "slice_y", "slice_z")
TF_MAX = 64 << 10
MARKS_MAX = 256
TEXT_MAX = 128
NAME_MAX = 64  # the name a client goes by in the room
SHA256 = re.compile(r"^[0-9a-f]{64}$")
RETRY_S = 60.0  # between tries at making a blob durable
PEOPLE_STALE_S = 15.0  # a participant not heard from in this long has left (it calls every 5 s)
# ... unless the relay lists its connection open. A page in a background tab can go longer without a
# call (its browser holds it for seconds at a time), and the relay keeps its link: libcvc 4.0.24's
# pages ask for quiet while hidden, which arisrv grants up to --idle-quiet-max-s (120 s by default).
# Silent past this, it has left all the same.
PEOPLE_QUIET_MAX_S = 150.0
SWEEP_S = 1.0  # at most this often, the relay's connections are read for who has left
CAMERA_FIELDS = ("azimuth", "elevation", "distance", "cx", "cy", "cz")
CAMERA_MIN_S = 0.05  # a participant's camera is taken at most twenty times a second
PID = re.compile(r"^[A-Za-z0-9_]{1,64}$")


def _rank(role: str) -> int:
    return ROLES.index(role)


def _size(n: int) -> str:
    for unit, scale in (("GiB", 1 << 30), ("MiB", 1 << 20), ("KiB", 1 << 10)):
        if n >= scale:
            return f"{n / scale:.3g} {unit}"
    return f"{n} bytes"


def _hash(ticket: str) -> str:
    return hashlib.sha256(ticket.encode("utf-8")).hexdigest()


def guest_of(ctx) -> tuple[str, str]:
    """A call's caller: its guest id (``g`` and its verified device tag, or "" when its device
    didn't prove its key) and its name in the room."""
    c = getattr(ctx, "client", None) or {}
    device = str(c.get("device") or "").lower()
    gid = f"g{device}" if c.get("verified") and device else ""
    return (gid if GUEST_ID.match(gid) else ""), str(c.get("username") or "")


def pid_of(ctx) -> str:
    """A call's participant: without an authenticate hook (arirov has none), arisrv makes the
    caller's pid its principal's id."""
    pid = str((getattr(ctx, "principal", None) or {}).get("id") or "")
    return pid if PID.match(pid) else ""


def clean_text(value, what: str, limit: int = TEXT_MAX) -> str:
    if not isinstance(value, str) or not value.strip():
        raise CallError("bad_request", f"{what} is empty")
    if len(value) > limit or any(ord(ch) < 32 or ord(ch) == 127 for ch in value):
        raise CallError("bad_request", f"{what} is longer than {limit} characters, or has a "
                                       "control character")
    return value.strip()


def clean_name(name) -> tuple[str, str]:
    """A dataset's file name, checked, and its kind: no folder, one of arirov's extensions."""
    name = clean_text(name, "the name")
    if "/" in name or "\\" in name or name in (".", ".."):
        raise CallError("bad_request", "the name is a file's name, without its folder")
    ext = os.path.splitext(name)[1].lower()
    if ext not in KINDS:
        raise CallError("bad_request", f"arirov doesn't open {ext or 'files without an extension'}"
                                       f" (it opens {', '.join(sorted(KINDS))})")
    return name, KINDS[ext]


def _number(value, what: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise CallError("bad_request", f"{what} is a number")
    return value


@dataclass
class Upload:
    id: str
    ticket_hash: str
    guest: str
    owner_name: str
    name: str
    kind: str
    size: int
    part: Path
    expires: float
    offset: int = 0
    hasher: object = field(default_factory=hashlib.sha256)
    busy: bool = False  # a PATCH is writing it


class Server:
    """The service over ``host`` (a ``pycvc.ariadne.Host``). Making one registers its functions
    for clients (``rov_*``), and publishes ``rov``; ``app`` is its HTTP service, for
    ``serve_asgi``."""

    def __init__(self, host, cfg: Config, *, s3_transport=None, clock=time.time):
        self.host = host
        self.cfg = cfg
        self.clock = clock
        cfg.data_dir.mkdir(parents=True, exist_ok=True)
        self.staging = cfg.data_dir / "uploads"
        shutil.rmtree(self.staging, ignore_errors=True)  # uploads don't outlive a restart
        self.staging.mkdir()
        self.store = make_store(cfg, transport=s3_transport)
        self.catalog = Catalog(cfg.data_dir)
        self.guests = Guests(cfg.data_dir)
        self.view_path = cfg.data_dir / "view.json"
        self.view = {"dataset": "", "tf": "", "slice_x": 0.5, "slice_y": 0.5, "slice_z": 0.5,
                     "marks": {}, "next_mark": 1, "rev": 0}
        self.view.update(read_json(self.view_path, {}))
        self.uploads: dict[str, Upload] = {}
        self.principals: dict[str, set[str]] = {}  # each guest's principals seen, for a ban
        # Who is in the room, by pid: {"name", "guest", "seen", "camera_at", "camera": {...}}.
        self.people: dict[str, dict] = {}
        # The names clients said they go by (rov_whoami, rov_here), by pid; the relay's username
        # until one says.
        self.names: dict[str, str] = {}
        self.swept_at = 0.0
        self.tasks: set[asyncio.Task] = set()
        self.app = self._make_app()
        self._export()
        for d in self.catalog.datasets.values():
            if not d.get("stored", True):  # a blob the bucket didn't get before a restart
                self._spawn_persist(d["sha256"])
        self.publish()

    # -- the room's view of it ---------------------------------------------------------------------

    def role_of(self, gid: str) -> str:
        if not gid:
            return "viewer"
        if gid in self.cfg.admins:
            return "admin"
        return self.guests.guests.get(gid, {}).get("role") or self.cfg.default_role

    def url_of(self, d: dict) -> str:
        return f"{self.cfg.public_url}/data/{d['sha256']}/{quote(d['name'])}"

    def tree(self) -> dict:
        c = self.cfg
        return {
            "status": "up",
            "server": {"store": self.store.kind, "file_max": c.file_max, "guest_max": c.guest_max,
                       "store_max": c.store_max, "chunk_size": c.chunk_size,
                       "used": self.catalog.used(), "default_role": c.default_role},
            "datasets": {i: {"name": d["name"], "kind": d["kind"], "size": d["size"],
                             "sha256": d["sha256"], "url": self.url_of(d), "owner": d["owner"],
                             "owner_name": d.get("owner_name", ""), "added": d["added"]}
                         for i, d in self.catalog.datasets.items()},
            "guests": {g: {"name": v.get("name", ""), "role": self.role_of(g),
                           "banned": 1 if v.get("banned") else 0}
                       for g, v in self.guests.guests.items()},
            "view": {**{k: self.view[k] for k in VIEW_FIELDS}, "rev": self.view["rev"],
                     "marks": dict(self.view["marks"])},
            "people": {pid: {"name": p["name"], "guest": p["guest"],
                             "role": self.role_of(p["guest"]) if p["guest"] else "unverified",
                             "camera": dict(p["camera"])}
                       for pid, p in self.people.items()},
        }

    def publish(self) -> None:
        self.host.set_tree(NS, self.tree())

    # -- callers -----------------------------------------------------------------------------------

    def caller(self, ctx, need: str = "viewer") -> str:
        """The caller's guest id, once it may do what needs ``need``; raises CallError otherwise.
        A guest is remembered (its name, its participants) at its first call."""
        gid, _ = guest_of(ctx)
        name = self.name_of(ctx)
        if gid:
            g = self.guests.guests.get(gid)
            if g is None or (name and g.get("name") != name):
                self.guests.get(gid)["name"] = name
                self.guests.save()
                self.publish()
            principal = (getattr(ctx, "principal", None) or {}).get("id")
            if principal:
                self.principals.setdefault(gid, set()).add(str(principal))
            if self.guests.guests[gid].get("banned"):
                raise CallError("forbidden", "this guest is banned from the room")
        self.here(ctx)
        if need != "viewer":
            if not gid:
                raise CallError("unverified", "this device hasn't proved its key to the relay, "
                                              "so it may load and follow, and nothing more")
            if _rank(self.role_of(gid)) < _rank(need):
                raise CallError("forbidden", f"that needs the {need} role; you are "
                                             f"{self.role_of(gid)}")
        return gid

    # -- the people --------------------------------------------------------------------------------

    def declare(self, ctx, name) -> None:
        """The name the caller goes by, as its client says: a guest picks its own. None or ""
        leaves it as it was."""
        if name is None or name == "":
            return
        pid = pid_of(ctx)
        if pid:
            self.names[pid] = clean_text(name, "a name", NAME_MAX)

    def name_of(self, ctx) -> str:
        return self.names.get(pid_of(ctx)) or guest_of(ctx)[1]

    def here(self, ctx) -> str:
        """Note the caller as present (``rov.people.<pid>``), after dropping who has left; its pid.
        """
        pid = pid_of(ctx)
        gid, _ = guest_of(ctx)
        name = self.name_of(ctx)
        changed = self._sweep()
        if pid:
            p = self.people.get(pid)
            if p is None or p["name"] != name or p["guest"] != gid:
                if p is None:
                    log.info("%s is here: %s (%s)", pid, name, gid or "unverified")
                self.people[pid] = {"name": name, "guest": gid, "seen": self.clock(),
                                    "camera_at": 0.0, "camera": p["camera"] if p else {}}
                changed = True
            else:
                p["seen"] = self.clock()
        if changed:
            self.publish()
        return pid

    def _sweep(self) -> bool:
        """Drop who has left: where the relay lists its connections (host.clients; not under the
        test harness), one with none open; and one not heard from in PEOPLE_STALE_S, or in
        PEOPLE_QUIET_MAX_S while its connection is open. Whether any went.
        """
        now = self.clock()
        if now - self.swept_at < SWEEP_S:
            return False
        self.swept_at = now
        try:
            open_ = {c.get("pid") for r in self.host.clients.active()
                     for c in r.get("connections", ()) if c.get("active")}
        except Exception:  # noqa: BLE001 - a relay without the list: the timeout alone
            open_ = set()
        stale = {pid for pid, p in self.people.items()
                 if now - p["seen"] > (PEOPLE_QUIET_MAX_S if pid in open_ else PEOPLE_STALE_S)}
        closed = {pid for pid in self.people if pid not in open_} - stale if open_ else set()
        for pid in stale:
            log.info("%s left: no call in %.0f s", pid, now - self.people[pid]["seen"])
        for pid in closed:
            log.info("%s left: no open connection (open: %s)", pid, ", ".join(sorted(open_)))
        for pid in stale | closed:
            del self.people[pid]
            self.names.pop(pid, None)
        return bool(stale or closed)

    def bye(self, ctx) -> bool:
        self.names.pop(pid_of(ctx), None)
        if self.people.pop(pid_of(ctx), None) is None:
            return False
        log.info("%s left: bye", pid_of(ctx))
        self.publish()
        return True

    def camera_set(self, pid: str, values: dict) -> bool:
        """The caller's camera (its main view's orbit, any of CAMERA_FIELDS), at
        rov.people.<pid>.camera, for others to follow; False when it came sooner than CAMERA_MIN_S
        after the last."""
        cam = {k: float(_number(v, k)) for k, v in values.items() if v is not None}
        if not cam:
            raise CallError("bad_request", f"a camera is one or more of {', '.join(CAMERA_FIELDS)}")
        p = self.people.get(pid)
        if p is None:
            raise CallError("not_found", "the caller is not in the room")
        now = self.clock()
        if now - p["camera_at"] < CAMERA_MIN_S:
            return False
        p["camera_at"] = now
        for k, v in cam.items():
            if p["camera"].get(k) != v:
                self.host.set(f"{NS}.people.{pid}.camera.{k}", v)
        p["camera"] = {**p["camera"], **cam}
        return True

    # -- uploads -----------------------------------------------------------------------------------

    def _expire(self) -> None:
        now = self.clock()
        for u in [u for u in self.uploads.values() if u.expires < now and not u.busy]:
            self._drop(u)

    def _drop(self, u: Upload) -> None:
        self.uploads.pop(u.id, None)
        try:
            u.part.unlink()
        except FileNotFoundError:
            pass

    def begin(self, gid: str, owner_name: str, name, size) -> dict:
        """An upload's ticket, once the caps allow ``size`` more bytes from ``gid``."""
        self._expire()
        name, kind = clean_name(name)
        if isinstance(size, bool) or not isinstance(size, int) or size <= 0:
            raise CallError("bad_request", "the size is a whole number of bytes, above 0")
        c = self.cfg
        if size > c.file_max:
            raise CallError("too_large", f"{name} is {_size(size)}; a file may be at most "
                                         f"{_size(c.file_max)}")
        mine = [u for u in self.uploads.values() if u.guest == gid]
        if len(mine) >= c.uploads_max:
            raise CallError("busy", f"you have {len(mine)} uploads going; finish or cancel one")
        owned = self.catalog.owned_by(gid) + sum(u.size for u in mine)
        if owned + size > c.guest_max:
            raise CallError("quota", f"your datasets would come to {_size(owned + size)}; a "
                                     f"guest may keep {_size(c.guest_max)}")
        used = self.catalog.used() + sum(u.size for u in self.uploads.values())
        if used + size > c.store_max:
            raise CallError("quota", f"the store has {_size(max(0, c.store_max - used))} left")
        uid = f"u{secrets.token_hex(8)}"
        ticket = secrets.token_urlsafe(32)
        part = self.staging / uid
        part.touch()
        self.uploads[uid] = Upload(uid, _hash(ticket), gid, owner_name, name, kind, size, part,
                                   self.clock() + c.ticket_ttl)
        log.info("upload %s begun: %s, %s, %s", uid, gid, name, _size(size))
        return {"upload": uid, "url": f"{c.public_url}/upload/{uid}", "ticket": ticket,
                "chunk_size": c.chunk_size, "size": size}

    async def finish(self, u: Upload) -> dict:
        """The upload's last byte came: its blob into the store, its dataset into the catalog."""
        self._drop_entry_only(u)
        sha = u.hasher.hexdigest()
        known = [d for d in self.catalog.datasets.values() if d["sha256"] == sha]
        await self.store.adopt(sha, u.part)
        for ident, d in self.catalog.datasets.items():  # the same file again, from its owner
            if d["sha256"] == sha and d["owner"] == u.guest and d["name"] == u.name:
                return {"id": ident, "sha256": sha}
        stored = all(d.get("stored", True) for d in known) if known else self.store.kind == "local"
        ident = self.catalog.add({
            "name": u.name, "kind": u.kind, "size": u.size, "sha256": sha, "owner": u.guest,
            "owner_name": u.owner_name, "stored": stored,
            "added": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(self.clock()))})
        self._save_catalog()
        self.publish()
        if not stored and not known:
            self._spawn_persist(sha)
        log.info("upload %s done: %s is %s (%s)", u.id, ident, u.name, sha)
        return {"id": ident, "sha256": sha}

    def _drop_entry_only(self, u: Upload) -> None:
        self.uploads.pop(u.id, None)

    def _save_catalog(self) -> None:
        data = self.catalog.save()
        if self.store.kind != "local":
            self._spawn(self._quiet(self.store.put_catalog(data), "the catalog's copy"))

    async def _quiet(self, coro, what: str) -> None:
        try:
            await coro
        except Exception:
            log.exception("%s failed", what)

    def _spawn_persist(self, sha: str) -> None:
        self.store.pin(sha)  # no await before the task starts: nothing evicts it meanwhile
        self._spawn(self._persist(sha))

    async def _persist(self, sha: str) -> None:
        """Make the blob durable, trying again every RETRY_S until it is (or nothing names it)."""
        while self.catalog.names_blob(sha):
            try:
                await self.store.persist(sha)
            except Exception:
                log.exception("storing %s failed; trying again in %.0f s", sha, RETRY_S)
                await asyncio.sleep(RETRY_S)
                continue
            if not self.catalog.names_blob(sha):  # removed while it was being sent
                await self._quiet(self.store.delete(sha), f"deleting {sha}")
                return
            for d in self.catalog.datasets.values():
                if d["sha256"] == sha:
                    d["stored"] = True
            self._save_catalog()
            return

    def _spawn(self, coro) -> None:
        try:
            loop = asyncio.get_running_loop()
        except RuntimeError:
            loop = self.host.loop
        task = loop.create_task(coro)
        self.tasks.add(task)  # held until done: asyncio keeps tasks only weakly
        task.add_done_callback(self.tasks.discard)

    # -- datasets ----------------------------------------------------------------------------------

    def _dataset(self, ident) -> dict:
        d = self.catalog.datasets.get(ident) if isinstance(ident, str) else None
        if d is None:
            raise CallError("not_found", f"there is no dataset {ident!r}")
        return d

    def _owner_or_admin(self, gid: str, owner: str, what: str) -> None:
        if owner != gid and self.role_of(gid) != "admin":
            raise CallError("forbidden", f"only its owner or an admin may {what}")

    async def remove(self, gid: str, ident) -> None:
        d = self._dataset(ident)
        self._owner_or_admin(gid, d["owner"], "remove it")
        del self.catalog.datasets[ident]
        self._save_catalog()
        if self.view["dataset"] == ident:
            self._set_view("dataset", "")
        if not self.catalog.names_blob(d["sha256"]):
            await self._quiet(self.store.delete(d["sha256"]), f"deleting {d['sha256']}")
        self.publish()
        log.info("%s removed %s (%s)", gid, ident, d["name"])

    def rename(self, gid: str, ident, name) -> None:
        d = self._dataset(ident)
        self._owner_or_admin(gid, d["owner"], "rename it")
        name, kind = clean_name(name)
        if kind != d["kind"]:
            raise CallError("bad_request", f"{name} would make it a {kind}; it is a {d['kind']}")
        d["name"] = name
        self._save_catalog()
        self.publish()

    # -- the shared view ---------------------------------------------------------------------------

    def _set_view(self, field_: str, value) -> int:
        self.view[field_] = value
        self.view["rev"] += 1
        write_json(self.view_path, self.view)
        return self.view["rev"]

    def view_set(self, field_, value) -> int:
        if field_ == "dataset":
            if value != "":
                self._dataset(value)
        elif field_ == "tf":
            if not isinstance(value, str) or len(value) > TF_MAX:
                raise CallError("bad_request", f"the transfer function is a model's text, at most "
                                               f"{TF_MAX} characters")
        elif field_ in ("slice_x", "slice_y", "slice_z"):
            value = _number(value, field_)
        else:
            raise CallError("bad_request", f"{field_!r} isn't one of {', '.join(VIEW_FIELDS)}")
        rev = self._set_view(field_, value)
        self.publish()
        return rev

    def mark_add(self, gid: str, x, y, z, label) -> str:
        marks = self.view["marks"]
        if len(marks) >= MARKS_MAX:
            raise CallError("quota", f"the view has {MARKS_MAX} marks already")
        entry = {"x": _number(x, "x"), "y": _number(y, "y"), "z": _number(z, "z")}
        entry["label"] = clean_text(label or "mark", "the label")
        entry["owner"] = gid
        ident = f"m{self.view['next_mark']}"
        self.view["next_mark"] += 1
        marks[ident] = entry
        self._set_view("marks", marks)
        self.publish()
        return ident

    def mark_remove(self, gid: str, ident) -> None:
        m = self.view["marks"].get(ident) if isinstance(ident, str) else None
        if m is None:
            raise CallError("not_found", f"there is no mark {ident!r}")
        self._owner_or_admin(gid, m["owner"], "remove it")
        del self.view["marks"][ident]
        self._set_view("marks", self.view["marks"])
        self.publish()

    # -- admins ------------------------------------------------------------------------------------

    def _guest_arg(self, guest) -> str:
        if not isinstance(guest, str) or not GUEST_ID.match(guest):
            raise CallError("bad_request", f"{guest!r} is not a guest id")
        if guest in self.cfg.admins:
            raise CallError("conflict", f"{guest} is an admin by the server's settings")
        return guest

    def role_set(self, guest, role) -> None:
        guest = self._guest_arg(guest)
        if role not in ROLES:
            raise CallError("bad_request", f"{role!r} isn't one of {', '.join(ROLES)}")
        self.guests.get(guest)["role"] = role
        self.guests.save()
        self.publish()

    def ban(self, gid: str, guest, banned: bool) -> None:
        guest = self._guest_arg(guest)
        if guest == gid:
            raise CallError("conflict", "you can't ban yourself")
        self.guests.get(guest)["banned"] = bool(banned)
        self.guests.save()
        if banned:
            for u in [u for u in self.uploads.values() if u.guest == guest]:
                self._drop(u)
            for principal in self.principals.pop(guest, set()):
                self.host.disconnect(principal)
        self.publish()
        log.info("%s %s %s", gid, "banned" if banned else "unbanned", guest)

    # -- the functions clients call ----------------------------------------------------------------

    def _export(self) -> None:
        s = self

        @export(name="rov_whoami", clients=True)
        async def whoami(ctx, name=None):
            s.declare(ctx, name)
            gid = s.caller(ctx)
            return {"guest": gid, "verified": bool(gid), "name": s.name_of(ctx),
                    "role": s.role_of(gid),
                    "used": s.catalog.owned_by(gid) if gid else 0, "pid": pid_of(ctx)}

        @export(name="rov_here", clients=True)
        async def here(ctx, name=None):
            s.declare(ctx, name)
            s.caller(ctx)
            return True

        @export(name="rov_bye", clients=True)
        async def bye(ctx):
            return s.bye(ctx)

        @export(name="rov_camera_set", clients=True)
        async def camera_set(ctx, azimuth=None, elevation=None, distance=None, cx=None, cy=None,
                             cz=None):
            s.caller(ctx)
            return s.camera_set(pid_of(ctx), {"azimuth": azimuth, "elevation": elevation,
                                              "distance": distance, "cx": cx, "cy": cy, "cz": cz})

        @export(name="rov_upload_begin", clients=True)
        async def upload_begin(ctx, name="", size=0):
            gid = s.caller(ctx, "contributor")
            return s.begin(gid, s.name_of(ctx), name, size)

        @export(name="rov_upload_cancel", clients=True)
        async def upload_cancel(ctx, upload=""):
            gid = s.caller(ctx, "contributor")
            u = s.uploads.get(upload)
            if u is None or u.guest != gid:
                raise CallError("not_found", f"you have no upload {upload!r}")
            s._drop(u)
            return True

        @export(name="rov_dataset_remove", clients=True)
        async def dataset_remove(ctx, id=""):  # noqa: A002 - the clients' name for it
            await s.remove(s.caller(ctx, "contributor"), id)
            return True

        @export(name="rov_dataset_rename", clients=True)
        async def dataset_rename(ctx, id="", name=""):  # noqa: A002
            s.rename(s.caller(ctx, "contributor"), id, name)
            return True

        @export(name="rov_view_set", clients=True)
        async def view_set(ctx, field="", value=None):
            s.caller(ctx, "contributor")
            return s.view_set(field, value)

        @export(name="rov_mark_add", clients=True)
        async def mark_add(ctx, x=None, y=None, z=None, label="mark"):
            return s.mark_add(s.caller(ctx, "contributor"), x, y, z, label)

        @export(name="rov_mark_remove", clients=True)
        async def mark_remove(ctx, id=""):  # noqa: A002
            s.mark_remove(s.caller(ctx, "contributor"), id)
            return True

        @export(name="rov_role_set", clients=True)
        async def role_set(ctx, guest="", role=""):
            s.caller(ctx, "admin")
            s.role_set(guest, role)
            return True

        @export(name="rov_ban", clients=True)
        async def ban(ctx, guest="", banned=True):
            s.ban(s.caller(ctx, "admin"), guest, banned)
            return True

    # -- HTTP --------------------------------------------------------------------------------------

    def _make_app(self):
        # (Request is imported at the top: FastAPI reads the handlers' annotations, strings here,
        # in this module's globals.)
        s = self
        app = FastAPI(title="arirov", docs_url=None, redoc_url=None, openapi_url=None)
        if self.cfg.origins:
            from fastapi.middleware.cors import CORSMiddleware

            app.add_middleware(
                CORSMiddleware, allow_origins=self.cfg.origins,
                allow_methods=["GET", "HEAD", "PATCH", "OPTIONS"],
                allow_headers=["Upload-Offset", "X-Arirov-Ticket", "Content-Type",
                               "Content-Range", "Range"],
                expose_headers=["Upload-Offset", "ETag", "Content-Range", "Content-Length",
                                "Accept-Ranges"], max_age=600)

        def at(u: Upload, status=200, **body):
            return JSONResponse({"offset": u.offset, **body}, status_code=status,
                                headers={"Upload-Offset": str(u.offset)})

        @app.get("/health")
        async def health():
            return {"ok": True, "datasets": len(s.catalog.datasets), "used": s.catalog.used()}

        @app.get("/datasets")
        async def datasets():
            return s.tree()["datasets"]

        @app.api_route("/data/{sha}/{name}", methods=["GET", "HEAD"])
        async def data(sha: str, name: str):
            if not SHA256.match(sha) or not s.catalog.names_blob(sha):
                return JSONResponse({"error": "no such dataset"}, status_code=404)
            path = await s.store.fetch(sha)
            if path is None:
                log.error("the store has no %s, which the catalog names", sha)
                return JSONResponse({"error": "the dataset's bytes are missing"}, status_code=503)
            return FileResponse(path, media_type="application/octet-stream",
                                headers={"ETag": f'"{sha}"',
                                         "Cache-Control": "public, max-age=31536000, immutable",
                                         "X-Content-Type-Options": "nosniff"})

        @app.patch("/upload/{uid}")
        async def upload(uid: str, request: Request):
            s._expire()
            u = s.uploads.get(uid)
            if u is None:
                return JSONResponse({"error": "no such upload; it may have expired"},
                                    status_code=404)
            ticket = request.headers.get("x-arirov-ticket", "")
            if not hmac.compare_digest(_hash(ticket), u.ticket_hash):
                return JSONResponse({"error": "the ticket doesn't match"}, status_code=403)
            if u.busy:
                return at(u, 409, error="another request is writing this upload")
            said = request.headers.get("upload-offset")
            if said is None:
                m = re.match(r"bytes (\d+)-\d+/\d+$", request.headers.get("content-range", ""))
                said = m.group(1) if m else None
            if said is None or not said.isdigit():
                return at(u, 400, error="each chunk says where it starts (Upload-Offset)")
            if int(said) != u.offset:
                return at(u, 409, error="the upload is at another offset")
            u.busy = True
            over = ""
            try:
                taken = 0
                with open(u.part, "ab") as f:
                    async for piece in request.stream():
                        if not piece:
                            continue
                        if taken + len(piece) > s.cfg.chunk_max:
                            over = f"a chunk may be at most {_size(s.cfg.chunk_max)}"
                            break
                        if u.offset + len(piece) > u.size:
                            over = f"the file was said to be {u.size} bytes"
                            break
                        f.write(piece)
                        u.hasher.update(piece)
                        u.offset += len(piece)
                        taken += len(piece)
            except ClientDisconnect:
                pass  # what came is kept: the client goes on from the offset
            finally:
                u.busy = False
            u.expires = max(u.expires, s.clock() + 600)
            if over:
                return at(u, 413, error=over)
            if u.offset == u.size:
                done = await s.finish(u)
                return at(u, 200, done=True, **done)
            return at(u)

        return app

    async def settle(self) -> None:
        """Wait for the work the service started (sending blobs to the bucket) to finish."""
        while True:  # a finished task leaves self.tasks only by a callback the loop runs later
            pending = [t for t in self.tasks if not t.done()]
            if not pending:
                return
            await asyncio.gather(*pending, return_exceptions=True)

    async def aclose(self) -> None:
        for t in list(self.tasks):
            t.cancel()
        await self.store.aclose()
