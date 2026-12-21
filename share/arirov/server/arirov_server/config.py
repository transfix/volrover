"""arirov's server settings, read from the environment (``ARIROV_*``).

A deployment keeps them in an env file the service manager reads (deploy/arisrvx/arirov.env), and
the S3 secret in a second one, readable by the service's user alone.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from pathlib import Path

# The files arirov opens (share/arirov/main.ari's Open dialog), by extension, and what each one is
# in arirov's data browser. An upload must be one of them; the server never parses the file.
KINDS = {
    ".rawiv": "volume", ".rawv": "volume", ".mrc": "volume", ".map": "volume", ".vtk": "volume",
    ".off": "geometry", ".ply": "geometry", ".raw": "geometry", ".rawn": "geometry",
    ".obj": "geometry", ".stl": "geometry",
    ".ser": "contours", ".cvcc": "contours", ".contour": "contours",
    ".pdb": "molecule", ".pqr": "molecule",
}

# From least to most: a viewer loads and follows; a contributor also uploads, removes its own
# datasets and changes the shared view; an admin also removes any dataset, sets roles and bans.
ROLES = ("viewer", "contributor", "admin")

_UNITS = {"": 1, "k": 1 << 10, "m": 1 << 20, "g": 1 << 30, "t": 1 << 40}
_SIZE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*([kmgt]?)(?:i?b)?\s*$", re.IGNORECASE)


def parse_size(text: str | int) -> int:
    """Bytes from ``"10G"``, ``"512MiB"``, ``"2gb"`` or a plain number (binary units)."""
    if isinstance(text, int):
        return text
    m = _SIZE.match(str(text))
    if not m:
        raise ValueError(f"{text!r} is not a size (a number, then k, M, G or T)")
    return int(float(m.group(1)) * _UNITS[m.group(2).lower()])


def _list(text: str) -> list[str]:
    return [p for p in re.split(r"[\s,]+", text or "") if p]


@dataclass
class Config:
    data_dir: Path = Path("arirov-data")
    # The base URL clients fetch datasets from and upload to: the HTTP service as the internet sees
    # it (behind paladin's Apache, https://paladin.sublevels.net/arirov).
    public_url: str = "http://127.0.0.1:7713"
    http_listen: str = "127.0.0.1:7713"
    # The page origins a browser may fetch and upload from (CORS).
    origins: list[str] = field(default_factory=list)
    default_role: str = "contributor"
    admins: set[str] = field(default_factory=set)  # guest ids
    store_max: int = 10 << 30  # the store's bytes, each blob once
    file_max: int = 2 << 30  # one dataset
    guest_max: int = 4 << 30  # what one guest's datasets add up to
    uploads_max: int = 4  # uploads in progress at once, per guest
    chunk_size: int = 8 << 20  # what a client sends per PATCH
    chunk_max: int = 64 << 20  # the most one PATCH may carry
    ticket_ttl: float = 3600.0  # seconds an upload's ticket lasts
    store: str = "local"  # "local" or "s3"
    cache_max: int = 4 << 30  # the S3 store's local copies
    s3_endpoint: str = ""  # http://10.10.10.42:3900, the catx Garage
    s3_bucket: str = ""
    s3_region: str = "garage"
    s3_prefix: str = ""
    s3_access_key: str = field(default="", repr=False)
    s3_secret_key: str = field(default="", repr=False)

    @classmethod
    def from_env(cls, env=None) -> "Config":
        env = os.environ if env is None else env
        c = cls()

        def get(name, default=""):
            return str(env.get(f"ARIROV_{name}", default)).strip()

        if get("DATA_DIR"):
            c.data_dir = Path(get("DATA_DIR"))
        if get("HTTP_LISTEN"):
            c.http_listen = get("HTTP_LISTEN")
        c.public_url = (get("PUBLIC_URL") or f"http://{c.http_listen}").rstrip("/")
        c.origins = _list(get("ORIGINS"))
        c.default_role = get("DEFAULT_ROLE") or c.default_role
        c.admins = set(_list(get("ADMINS")))
        for name, attr in (("STORE_MAX", "store_max"), ("FILE_MAX", "file_max"),
                           ("GUEST_MAX", "guest_max"), ("CHUNK_SIZE", "chunk_size"),
                           ("CHUNK_MAX", "chunk_max"), ("CACHE_MAX", "cache_max")):
            if get(name):
                setattr(c, attr, parse_size(get(name)))
        if get("UPLOADS_MAX"):
            c.uploads_max = int(get("UPLOADS_MAX"))
        if get("TICKET_TTL"):
            c.ticket_ttl = float(get("TICKET_TTL"))
        c.store = get("STORE") or c.store
        c.s3_endpoint = get("S3_ENDPOINT").rstrip("/")
        c.s3_bucket = get("S3_BUCKET")
        c.s3_region = get("S3_REGION") or c.s3_region
        c.s3_prefix = get("S3_PREFIX")
        c.s3_access_key = get("S3_ACCESS_KEY_ID")
        c.s3_secret_key = get("S3_SECRET_ACCESS_KEY")
        c.check()
        return c

    def check(self) -> None:
        """Raise ValueError naming the first setting that can't work."""
        if self.default_role not in ROLES:
            raise ValueError(f"ARIROV_DEFAULT_ROLE: {self.default_role!r} is not one of "
                             f"{', '.join(ROLES)}")
        for gid in self.admins:
            if not GUEST_ID.match(gid):
                raise ValueError(f"ARIROV_ADMINS: {gid!r} is not a guest id (g and hex digits)")
        if self.store not in ("local", "s3"):
            raise ValueError(f"ARIROV_STORE: {self.store!r} is not local or s3")
        if self.store == "s3":
            missing = [n for n, v in (("S3_ENDPOINT", self.s3_endpoint),
                                      ("S3_BUCKET", self.s3_bucket),
                                      ("S3_ACCESS_KEY_ID", self.s3_access_key),
                                      ("S3_SECRET_ACCESS_KEY", self.s3_secret_key)) if not v]
            if missing:
                raise ValueError("ARIROV_STORE=s3 needs "
                                 + ", ".join(f"ARIROV_{n}" for n in missing))
        if not 0 < self.chunk_size <= self.chunk_max:
            raise ValueError("ARIROV_CHUNK_SIZE must be above 0 and at most ARIROV_CHUNK_MAX")
        if not 0 < self.file_max <= self.guest_max <= self.store_max:
            raise ValueError("the caps must be file <= guest <= store, each above 0")
        if self.uploads_max < 1:
            raise ValueError("ARIROV_UPLOADS_MAX must be at least 1")


# A guest id: g, then the room-scoped device tag's hex digits.
GUEST_ID = re.compile(r"^g[0-9a-f]{8,64}$")
