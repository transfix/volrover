"""The S3 store (the catx Garage) against a fake bucket, SigV4 against AWS's published examples,
and the settings."""

from __future__ import annotations

import datetime as dt
import hashlib
import json

import httpx
import pytest
from conftest import ALICE, BOB, blob

from arirov_server import service, sigv4
from arirov_server.config import Config, parse_size

# -- SigV4 -----------------------------------------------------------------------------------------

# AWS's documented example credentials and requests (the S3 API reference, "Signature
# Calculations for the Authorization Header: Transferring Payload in a Single Chunk"): not secrets.
AWS_KEY = "AKIAIOSFODNN7EXAMPLE"
AWS_SECRET = "wJalrXUtnFEMI/K7MDENG/bPxRfiCYEXAMPLEKEY"
AWS_NOW = dt.datetime(2013, 5, 24, tzinfo=dt.timezone.utc)


def aws_sign(method, url, headers, payload_hash):
    return sigv4.sign(method, url, headers, access_key=AWS_KEY, secret_key=AWS_SECRET,
                      region="us-east-1", payload_hash=payload_hash, now=AWS_NOW)


def signature(signed):
    return signed["authorization"].rsplit("Signature=", 1)[1]


def test_sigv4_get_object():
    signed = aws_sign("GET", "https://examplebucket.s3.amazonaws.com/test.txt",
                      {"range": "bytes=0-9", "x-amz-content-sha256": sigv4.EMPTY_SHA256},
                      sigv4.EMPTY_SHA256)
    assert "SignedHeaders=host;range;x-amz-content-sha256;x-amz-date," in signed["authorization"]
    assert signature(signed) == "f0e8bdb87c964420e857bd35b5d6ed310bd44f0170aba48dd91039c6036bdb41"


def test_sigv4_put_object():
    body = hashlib.sha256(b"Welcome to Amazon S3.").hexdigest()
    signed = aws_sign("PUT", "https://examplebucket.s3.amazonaws.com/test%24file.text",
                      {"date": "Fri, 24 May 2013 00:00:00 GMT",
                       "x-amz-storage-class": "REDUCED_REDUNDANCY",
                       "x-amz-content-sha256": body}, body)
    assert signature(signed) == "98ad721746da40c64f1a55b78f14c238d841ea1380cd77a1b5971af0ece108bd"


def test_sigv4_query():
    signed = aws_sign("GET", "https://examplebucket.s3.amazonaws.com/?max-keys=2&prefix=J",
                      {"x-amz-content-sha256": sigv4.EMPTY_SHA256}, sigv4.EMPTY_SHA256)
    assert signature(signed) == "34b48302e7b5fa45bde8084f4b7868a86f0a534bc59db6670ed5711ef69dc6f7"


# -- a fake bucket ---------------------------------------------------------------------------------

TEST_KEY, TEST_SECRET = "GKtestkey", "test-secret-not-real"


class Bucket:
    """Garage as the store sees it: path-style objects in one bucket, each request's signature
    checked by signing it again."""

    def __init__(self, name="arirov-datasets"):
        self.name = name
        self.objects: dict[str, bytes] = {}
        self.log: list[tuple[str, str]] = []
        self.fail_puts = 0  # answer the next N PUTs 503

    async def __call__(self, request: httpx.Request) -> httpx.Response:
        body = await request.aread()
        auth = request.headers["authorization"]
        assert auth.startswith(f"AWS4-HMAC-SHA256 Credential={TEST_KEY}/")
        assert TEST_SECRET not in str(request.headers)
        names = auth.split("SignedHeaders=")[1].split(",")[0].split(";")
        assert {"host", "x-amz-content-sha256", "x-amz-date"} <= set(names)
        when = dt.datetime.strptime(request.headers["x-amz-date"], "%Y%m%dT%H%M%SZ").replace(
            tzinfo=dt.timezone.utc)
        payload = request.headers["x-amz-content-sha256"]
        if payload != sigv4.UNSIGNED:
            assert payload == hashlib.sha256(body).hexdigest()
        given = {n: request.headers[n] for n in names if n not in ("host", "x-amz-date")}
        again = sigv4.sign(request.method, str(request.url), given,
                           access_key=TEST_KEY, secret_key=TEST_SECRET, region="garage",
                           payload_hash=payload, now=when)
        assert again["authorization"] == auth, "the signature doesn't match what was sent"
        path = request.url.path
        assert path.startswith(f"/{self.name}/")
        key = path[len(self.name) + 2:]
        self.log.append((request.method, key))
        if request.method == "PUT":
            if self.fail_puts:
                self.fail_puts -= 1
                return httpx.Response(503, text="SlowDown")
            assert int(request.headers["content-length"]) == len(body)
            self.objects[key] = body
            return httpx.Response(200)
        if request.method == "GET":
            if key not in self.objects:
                return httpx.Response(404, text="NoSuchKey")
            return httpx.Response(200, content=self.objects[key])
        if request.method == "DELETE":
            self.objects.pop(key, None)
            return httpx.Response(204)
        return httpx.Response(405)


@pytest.fixture
def bucket():
    return Bucket()


def s3_rig(make_rig, bucket, **kw):
    return make_rig(s3_transport=httpx.MockTransport(bucket), store="s3",
                    s3_endpoint="http://garage.test:3900", s3_bucket=bucket.name,
                    s3_access_key=TEST_KEY, s3_secret_key=TEST_SECRET, s3_prefix="arirov/", **kw)


def stored(rig, ident):
    raw = json.loads((rig.dir / "data" / "datasets.json").read_text())
    return raw["datasets"][ident]["stored"]


def test_an_upload_goes_to_the_bucket(make_rig, bucket):
    rig = s3_rig(make_rig, bucket)
    data = blob(200_000, 1)
    d = rig.upload(rig.guest(ALICE), "head.rawiv", data)
    assert rig.host.get("rov.server.store") == "s3"
    rig.settle()
    assert bucket.objects[f"arirov/blobs/{d['sha256']}"] == data
    assert stored(rig, d["id"]) is True
    copy = json.loads(bucket.objects["arirov/catalog/datasets.json"])
    assert copy["datasets"][d["id"]]["sha256"] == d["sha256"]
    assert rig.request("GET", f"/data/{d['sha256']}/head.rawiv").content == data


def test_the_local_copies_are_bounded_and_refetched(make_rig, bucket):
    rig = s3_rig(make_rig, bucket, cache_max=250_000)
    alice = rig.guest(ALICE)
    a, b = blob(200_000, 2), blob(200_000, 3)
    da = rig.upload(alice, "a.rawiv", a)
    rig.settle()
    db = rig.upload(alice, "b.rawiv", b)
    rig.settle()
    cache = rig.dir / "data" / "cache"
    assert sorted(p.name for p in cache.iterdir()) == [db["sha256"]]  # a's copy went
    bucket.log.clear()
    assert rig.request("GET", f"/data/{da['sha256']}/a.rawiv").content == a
    assert bucket.log == [("GET", f"arirov/blobs/{da['sha256']}")]
    assert sorted(p.name for p in cache.iterdir()) == [da["sha256"]]
    bucket.log.clear()
    assert rig.request("GET", f"/data/{da['sha256']}/a.rawiv").content == a
    assert bucket.log == []  # served from the copy


def test_a_blob_waits_for_the_bucket_and_is_never_evicted_meanwhile(make_rig, bucket,
                                                                     monkeypatch):
    monkeypatch.setattr(service, "RETRY_S", 0.01)
    rig = s3_rig(make_rig, bucket, cache_max=1)
    bucket.fail_puts = 3
    data = blob(100_000, 4)
    d = rig.upload(rig.guest(ALICE), "head.rawiv", data)
    assert stored(rig, d["id"]) is False
    assert (rig.dir / "data" / "cache" / d["sha256"]).exists()
    rig.settle()
    assert bucket.objects[f"arirov/blobs/{d['sha256']}"] == data
    assert stored(rig, d["id"]) is True
    assert not (rig.dir / "data" / "cache" / d["sha256"]).exists()  # past cache_max: evicted
    assert rig.request("GET", f"/data/{d['sha256']}/head.rawiv").content == data


def test_a_restart_sends_what_the_bucket_did_not_get(make_rig, bucket):
    rig = s3_rig(make_rig, bucket)
    bucket.fail_puts = 1000
    d = rig.upload(rig.guest(ALICE), "head.rawiv", blob(1000, 5))
    rig.run(rig.server.aclose())  # stopped before the bucket took it
    bucket.fail_puts = 0
    rig.restart()
    rig.settle()
    assert f"arirov/blobs/{d['sha256']}" in bucket.objects
    assert stored(rig, d["id"]) is True


def test_removing_a_dataset_deletes_its_blob_from_the_bucket(make_rig, bucket):
    rig = s3_rig(make_rig, bucket)
    alice, bob = rig.guest(ALICE), rig.guest(BOB)
    data = blob(1000, 6)
    a = rig.upload(alice, "a.rawiv", data)
    b = rig.upload(bob, "b.rawiv", data)
    rig.settle()
    alice.rov("rov_dataset_remove", id=a["id"])
    assert f"arirov/blobs/{a['sha256']}" in bucket.objects  # b's still names it
    bob.rov("rov_dataset_remove", id=b["id"])
    rig.settle()
    assert f"arirov/blobs/{a['sha256']}" not in bucket.objects
    assert not (rig.dir / "data" / "cache" / a["sha256"]).exists()


# -- settings --------------------------------------------------------------------------------------


def test_sizes():
    assert parse_size("10G") == 10 << 30 and parse_size("2GiB") == 2 << 30
    assert parse_size("512mb") == 512 << 20 and parse_size("4096") == 4096
    assert parse_size("1.5k") == 1536 and parse_size(7) == 7
    for bad in ("", "ten", "10X", "-1G"):
        with pytest.raises(ValueError):
            parse_size(bad)


def test_settings_from_the_environment(tmp_path):
    c = Config.from_env({
        "ARIROV_DATA_DIR": str(tmp_path), "ARIROV_PUBLIC_URL": "https://paladin.example/arirov/",
        "ARIROV_HTTP_LISTEN": "127.0.0.1:7713", "ARIROV_STORE_MAX": "10G",
        "ARIROV_FILE_MAX": "2G", "ARIROV_GUEST_MAX": "4G",
        "ARIROV_ORIGINS": "https://transfix.github.io, http://localhost:8000",
        "ARIROV_ADMINS": f"g{ALICE} g{BOB}", "ARIROV_DEFAULT_ROLE": "viewer"})
    assert c.public_url == "https://paladin.example/arirov"
    assert (c.store_max, c.file_max, c.guest_max) == (10 << 30, 2 << 30, 4 << 30)
    assert c.origins == ["https://transfix.github.io", "http://localhost:8000"]
    assert c.admins == {f"g{ALICE}", f"g{BOB}"} and c.default_role == "viewer"
    assert c.store == "local" and "secret" not in repr(c)
    d = Config.from_env({})
    assert d.public_url == "http://127.0.0.1:7713" and d.default_role == "contributor"


@pytest.mark.parametrize("env, says", [
    ({"ARIROV_DEFAULT_ROLE": "owner"}, "ARIROV_DEFAULT_ROLE"),
    ({"ARIROV_ADMINS": "alice"}, "ARIROV_ADMINS"),
    ({"ARIROV_STORE": "ftp"}, "ARIROV_STORE"),
    ({"ARIROV_STORE": "s3", "ARIROV_S3_ENDPOINT": "http://g:3900"}, "ARIROV_S3_BUCKET"),
    ({"ARIROV_FILE_MAX": "5G"}, "file <= guest <= store"),
    ({"ARIROV_CHUNK_SIZE": "128M"}, "ARIROV_CHUNK_SIZE"),
    ({"ARIROV_UPLOADS_MAX": "0"}, "ARIROV_UPLOADS_MAX"),
])
def test_settings_that_cant_work(env, says):
    with pytest.raises(ValueError) as e:
        Config.from_env(env)
    assert says in str(e.value)
