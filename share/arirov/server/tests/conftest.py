"""Fixtures for arirov's server tests: the service over a fresh Host, under pycvc's ServerHarness
(the relay's side, room-call and the published tree) and an httpx client over its HTTP app, both
on the host's loop, as arisrvx runs them.

Run with arisrvx's interpreter (or any python with pycvc-cp312, fastapi and httpx):

    arisrvx python -m pytest share/arirov/server/tests
"""

from __future__ import annotations

import hashlib
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

pycvc = pytest.importorskip("pycvc")
if not hasattr(pycvc, "ariadne"):
    pytest.skip("this pycvc ships no pycvc.ariadne", allow_module_level=True)
pytest.importorskip("fastapi")
httpx = pytest.importorskip("httpx")

from pycvc.ariadne import Host, current_host  # noqa: E402
from pycvc.ariadne.testing import ServerHarness  # noqa: E402

from arirov_server.config import Config  # noqa: E402
from arirov_server.service import Server  # noqa: E402

# Device tags as the relay derives them (16 hex digits); test values only.
ALICE = "a1a1a1a1a1a1a1a1"
BOB = "b0b0b0b0b0b0b0b0"
CAROL = "c4c4c4c4c4c4c4c4"
ROOT = "0d0d0d0d0d0d0d0d"


class Clock:
    def __init__(self, t: float = 1_800_000_000.0):
        self.t = t

    def __call__(self) -> float:
        return self.t


class Rig:
    """The service under test, its harness, and helpers that act as arirov's clients do."""

    def __init__(self, tmp_path, *, s3_transport=None, clock=None, **settings):
        self.dir = tmp_path
        self.clock = clock or Clock()
        self.settings = settings
        self.s3_transport = s3_transport
        self._start()

    def _start(self):
        cfg = Config(data_dir=self.dir / "data", public_url="https://rov.test/arirov",
                     admins={f"g{ROOT}"}, file_max=1 << 20, guest_max=3 << 20,
                     store_max=8 << 20, chunk_size=1 << 16, chunk_max=1 << 18)
        for k, v in self.settings.items():
            setattr(cfg, k, v)
        cfg.check()
        self.cfg = cfg
        # A program has one Host: the tests share it, and each Server replaces rov whole.
        self.host = current_host() or Host()
        self.server = Server(self.host, cfg, s3_transport=self.s3_transport, clock=self.clock)
        self.harness = ServerHarness(self.host, publish=["rov"], room="arirov")
        self.http = httpx.AsyncClient(transport=httpx.ASGITransport(app=self.server.app),
                                      base_url="https://rov.test")  # Apache strips /arirov

    def restart(self):
        """The server stops and starts again over the same data directory."""
        self.close()
        self._start()

    def close(self):
        self.run(self.http.aclose())
        self.run(self.server.aclose())
        self.harness.close()

    def run(self, coro):
        return self.host.loop.run_until_complete(coro)

    def settle(self, timeout: float = 20.0):
        """Wait for the service's own work (blobs to the bucket); a test that would wait longer
        fails instead of hanging."""
        import asyncio

        self.run(asyncio.wait_for(self.server.settle(), timeout))

    # -- clients -----------------------------------------------------------------------------------

    def guest(self, device: str | None, name: str = "", pid: str | None = None):
        """A client in the room: verified as ``device``'s holder, or (None) one whose device
        didn't prove its key."""
        pid = pid or f"p{device or 'anon'}{len(self.harness._clients)}"
        c = self.harness.client({"id": pid, "roles": []}, pid=pid, name=name or pid,
                                client={"kind": "arigl"})
        if device:
            c.client["verified"] = True
            c.client["device"] = device
        # (room-call FN (dict ...)): one dict argument is the function's keyword arguments.
        c.rov = lambda fn, **kw: c.call_with(fn, (), kw)
        return c

    def request(self, method: str, path: str, **kw):
        return self.run(self.http.request(method, path, **kw))

    def upload(self, client, name: str, data: bytes, *, chunk: int | None = None) -> dict:
        """What libcvc's http-upload does with as=chunks: a ticket, then PATCHes at the offset the
        server answered. Returns the last answer's JSON."""
        t = client.rov("rov_upload_begin", name=name, size=len(data))
        step = chunk or t["chunk_size"]
        offset = 0
        while True:
            r = self.request("PATCH", t["url"].removeprefix(self.cfg.public_url),
                             content=data[offset:offset + step],
                             headers={"X-Arirov-Ticket": t["ticket"],
                                      "Upload-Offset": str(offset)})
            assert r.status_code == 200, r.text
            offset = int(r.headers["Upload-Offset"])
            if r.json().get("done"):
                return r.json()

    def tree(self, client, key="rov"):
        return client.get_tree(key)


@pytest.fixture
def rig(tmp_path):
    r = Rig(tmp_path)
    yield r
    r.close()


@pytest.fixture
def make_rig(tmp_path):
    made = []

    def make(**kw):
        r = Rig(tmp_path, **kw)
        made.append(r)
        return r

    yield make
    for r in made:
        r.close()


def blob(n: int, seed: int = 0) -> bytes:
    """``n`` bytes that differ by ``seed``."""
    out = bytearray()
    block = hashlib.sha256(str(seed).encode()).digest()
    while len(out) < n:
        out += block
        block = hashlib.sha256(block).digest()
    return bytes(out[:n])
