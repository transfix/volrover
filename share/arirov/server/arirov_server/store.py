"""Where datasets' bytes live, each under its SHA-256: a directory (``LocalStore``) or an S3 bucket
(``S3Store``, the catx Garage), which keeps a bounded local copy of the blobs it serves.

A store's life for one blob:
  * ``adopt(sha, path)``: a finished upload's file becomes the blob. From then on ``fetch(sha)``
    gives a local path to serve it from.
  * ``persist(sha)``: the blob is made durable. A local store already is; an S3 store sends it to
    the bucket, and only then lets its local copy be evicted.
  * ``delete(sha)``: the blob goes.
"""

from __future__ import annotations

import os
import uuid
from pathlib import Path
from urllib.parse import quote

from . import sigv4


class StoreError(RuntimeError):
    pass


def _remove(path: Path) -> None:
    try:
        path.unlink()
    except FileNotFoundError:
        pass


class LocalStore:
    kind = "local"

    def __init__(self, data_dir: Path):
        self.dir = Path(data_dir) / "blobs"
        self.dir.mkdir(parents=True, exist_ok=True)

    def _path(self, sha: str) -> Path:
        return self.dir / sha

    async def adopt(self, sha: str, src: Path) -> None:
        dst = self._path(sha)
        if dst.exists():
            _remove(Path(src))
        else:
            os.replace(src, dst)

    def pin(self, sha: str) -> None:
        return None

    async def persist(self, sha: str) -> None:
        return None

    async def fetch(self, sha: str) -> Path | None:
        p = self._path(sha)
        return p if p.is_file() else None

    async def delete(self, sha: str) -> None:
        _remove(self._path(sha))

    async def put_catalog(self, data: bytes) -> None:
        return None  # the catalog is already in the data directory

    async def aclose(self) -> None:
        return None


class S3Store:
    """Blobs in ``<bucket>/<prefix>blobs/<sha256>``, through ``endpoint`` (path-style, as Garage
    serves it), with a copy of the latest in ``<data dir>/cache`` up to ``cache_max`` bytes."""

    kind = "s3"
    PIECE = 1 << 20

    def __init__(self, cfg, data_dir: Path, *, transport=None):
        import httpx

        self.cfg = cfg
        self.cache = Path(data_dir) / "cache"
        self.cache.mkdir(parents=True, exist_ok=True)
        self.client = httpx.AsyncClient(transport=transport,
                                        timeout=httpx.Timeout(120.0, connect=10.0))
        self.pinned: set[str] = set()  # blobs the bucket doesn't have yet: never evicted

    # -- requests ----------------------------------------------------------------------------------

    def _url(self, key: str) -> str:
        path = quote(f"/{self.cfg.s3_bucket}/{self.cfg.s3_prefix}{key}", safe="/-_.~")
        return f"{self.cfg.s3_endpoint}{path}"

    def _headers(self, method: str, url: str, payload_hash: str, extra=None) -> dict:
        headers = {"x-amz-content-sha256": payload_hash, **(extra or {})}
        return sigv4.sign(method, url, headers, access_key=self.cfg.s3_access_key,
                          secret_key=self.cfg.s3_secret_key, region=self.cfg.s3_region,
                          payload_hash=payload_hash)

    async def _put(self, key: str, *, data: bytes | None = None, path: Path | None = None) -> None:
        url = self._url(key)
        if data is not None:
            import hashlib

            headers = self._headers("PUT", url, hashlib.sha256(data).hexdigest(),
                                    {"content-length": str(len(data))})
            r = await self.client.put(url, content=data, headers=headers)
        else:
            size = path.stat().st_size

            async def pieces():
                with open(path, "rb") as f:
                    while True:
                        piece = f.read(self.PIECE)
                        if not piece:
                            return
                        yield piece

            headers = self._headers("PUT", url, sigv4.UNSIGNED, {"content-length": str(size)})
            r = await self.client.put(url, content=pieces(), headers=headers)
        if r.status_code // 100 != 2:
            raise StoreError(f"S3 PUT {key}: HTTP {r.status_code} {r.text[:200]}")

    # -- the store ---------------------------------------------------------------------------------

    def _cached(self, sha: str) -> Path:
        return self.cache / sha

    def pin(self, sha: str) -> None:
        """Keep the local copy of ``sha`` until ``persist`` has sent it to the bucket."""
        self.pinned.add(sha)

    async def adopt(self, sha: str, src: Path) -> None:
        dst = self._cached(sha)
        if dst.exists():
            _remove(Path(src))
        else:
            os.replace(src, dst)

    async def persist(self, sha: str) -> None:
        p = self._cached(sha)
        if not p.is_file():
            raise StoreError(f"{sha}: no local copy to send to the bucket")
        await self._put(f"blobs/{sha}", path=p)
        self.pinned.discard(sha)
        self._trim()

    async def fetch(self, sha: str) -> Path | None:
        p = self._cached(sha)
        if p.is_file():
            os.utime(p)  # the most recently used
            return p
        url = self._url(f"blobs/{sha}")
        tmp = self.cache / f".{sha}.{uuid.uuid4().hex}"
        async with self.client.stream("GET", url, headers=self._headers("GET", url,
                                                                         sigv4.EMPTY_SHA256)) as r:
            if r.status_code == 404:
                return None
            if r.status_code // 100 != 2:
                raise StoreError(f"S3 GET {sha}: HTTP {r.status_code}")
            try:
                with open(tmp, "wb") as f:
                    async for piece in r.aiter_bytes(self.PIECE):
                        f.write(piece)
                os.replace(tmp, p)
            finally:
                _remove(tmp)
        self._trim(keep=sha)
        return p

    async def delete(self, sha: str) -> None:
        url = self._url(f"blobs/{sha}")
        r = await self.client.delete(url, headers=self._headers("DELETE", url, sigv4.EMPTY_SHA256))
        if r.status_code not in (200, 204, 404):
            raise StoreError(f"S3 DELETE {sha}: HTTP {r.status_code}")
        self.pinned.discard(sha)
        _remove(self._cached(sha))

    async def put_catalog(self, data: bytes) -> None:
        await self._put("catalog/datasets.json", data=data)

    async def aclose(self) -> None:
        await self.client.aclose()

    def _trim(self, keep: str = "") -> None:
        """Evict the least recently used local copies past cache_max, never a pinned one (or
        ``keep``, just fetched)."""
        files = []
        for p in self.cache.iterdir():
            if p.name.startswith(".") or not p.is_file():
                continue
            st = p.stat()
            files.append((st.st_mtime, st.st_size, p))
        total = sum(size for _, size, _ in files)
        for _, size, p in sorted(files, key=lambda t: t[0]):
            if total <= self.cfg.cache_max:
                break
            if p.name in self.pinned or p.name == keep:
                continue
            _remove(p)
            total -= size


def make_store(cfg, *, transport=None):
    if cfg.store == "s3":
        return S3Store(cfg, cfg.data_dir, transport=transport)
    return LocalStore(cfg.data_dir)
