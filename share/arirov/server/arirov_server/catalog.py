"""What the server keeps across restarts, as JSON in its data directory, each file replaced whole:

* ``datasets.json``: the datasets (``{"next": n, "datasets": {id: entry}}``);
* ``guests.json``: the guests seen, their names, the roles admins gave them and the bans;
* ``view.json``: the shared view.
"""

from __future__ import annotations

import json
import os
from pathlib import Path


def read_json(path: Path, default):
    try:
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    except FileNotFoundError:
        return default


def write_json(path: Path, value) -> bytes:
    """Replace ``path`` with ``value`` (a temporary file beside it, renamed over it); return the
    bytes written."""
    data = json.dumps(value, indent=1, sort_keys=True).encode("utf-8")
    tmp = path.with_name(f".{path.name}.tmp")
    with open(tmp, "wb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)
    return data


class Catalog:
    """The datasets: ``id -> {name, kind, size, sha256, owner, owner_name, added, stored}``.
    ``stored`` is whether the store made the blob durable (an S3 store's upload to the bucket)."""

    def __init__(self, data_dir: Path):
        self.path = Path(data_dir) / "datasets.json"
        raw = read_json(self.path, {})
        self.next = int(raw.get("next", 1))
        self.datasets: dict[str, dict] = dict(raw.get("datasets", {}))

    def save(self) -> bytes:
        return write_json(self.path, {"next": self.next, "datasets": self.datasets})

    def add(self, entry: dict) -> str:
        ident = f"d{self.next}"
        self.next += 1
        self.datasets[ident] = dict(entry)
        return ident

    def owned_by(self, guest: str) -> int:
        """The bytes of the datasets ``guest`` owns."""
        return sum(int(d["size"]) for d in self.datasets.values() if d.get("owner") == guest)

    def blobs(self) -> dict[str, int]:
        """Each blob named, with its size."""
        return {d["sha256"]: int(d["size"]) for d in self.datasets.values()}

    def used(self) -> int:
        """The store's bytes: each blob once."""
        return sum(self.blobs().values())

    def names_blob(self, sha: str) -> bool:
        return any(d["sha256"] == sha for d in self.datasets.values())


class Guests:
    """``guest id -> {name, role, banned}``: ``role`` only where an admin set one."""

    def __init__(self, data_dir: Path):
        self.path = Path(data_dir) / "guests.json"
        self.guests: dict[str, dict] = dict(read_json(self.path, {}).get("guests", {}))

    def save(self) -> None:
        write_json(self.path, {"guests": self.guests})

    def get(self, gid: str) -> dict:
        return self.guests.setdefault(gid, {})
