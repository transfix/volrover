"""arirov's server: guests and roles, datasets pulled and pushed within the caps, the shared view,
and what the room is sent (libcvc's docs/roadmap/ARIROV_SHARED_SCENE.md §2)."""

from __future__ import annotations

import hashlib
import json

import pytest
from conftest import ALICE, BOB, CAROL, ROOT, blob
from arirov_server.service import PEOPLE_QUIET_MAX_S, PEOPLE_STALE_S, SWEEP_S
from pycvc.ariadne import CallError


def code_of(excinfo) -> str:
    return excinfo.value.code


# -- guests and roles ------------------------------------------------------------------------------


def test_a_verified_guest_is_its_device_tag_and_a_contributor(rig):
    alice = rig.guest(ALICE, "Alice")
    me = alice.rov("rov_whoami")
    assert me == {"guest": f"g{ALICE}", "verified": True, "name": "Alice",
                  "role": "contributor", "used": 0, "pid": alice.pid}
    # The same device on another connection is the same guest.
    assert rig.guest(ALICE, "Alice again").rov("rov_whoami")["guest"] == f"g{ALICE}"
    assert rig.host.get(f"rov.guests.g{ALICE}.role") == "contributor"


def test_an_unverified_device_loads_and_follows_and_nothing_more(rig):
    anon = rig.guest(None, "anon")
    me = anon.rov("rov_whoami")
    assert me["guest"] == "" and me["verified"] is False and me["role"] == "viewer"
    for fn, kw in (("rov_upload_begin", {"name": "a.rawiv", "size": 10}),
                   ("rov_view_set", {"field": "slice_x", "value": 0.2}),
                   ("rov_mark_add", {"x": 0, "y": 0, "z": 0}),
                   ("rov_dataset_remove", {"id": "d1"})):
        with pytest.raises(CallError) as e:
            anon.rov(fn, **kw)
        assert code_of(e) == "unverified", fn
    assert anon.get("rov.status") == "up"  # what it may do: read the room's tree


def test_admins_set_roles_and_others_may_not(rig):
    root, alice, bob = rig.guest(ROOT, "root"), rig.guest(ALICE), rig.guest(BOB)
    bob.rov("rov_whoami")
    with pytest.raises(CallError) as e:
        alice.rov("rov_role_set", guest=f"g{BOB}", role="viewer")
    assert code_of(e) == "forbidden"
    assert root.rov("rov_role_set", guest=f"g{BOB}", role="viewer") is True
    assert bob.rov("rov_whoami")["role"] == "viewer"
    with pytest.raises(CallError) as e:
        bob.rov("rov_view_set", field="slice_x", value=0.1)
    assert code_of(e) == "forbidden" and "contributor" in e.value.message
    with pytest.raises(CallError) as e:
        root.rov("rov_role_set", guest=f"g{ROOT}", role="viewer")
    assert code_of(e) == "conflict"  # an admin by the server's settings stays one
    for bad in ("bob", "g12", "gZZZZZZZZZZZZZZZZ"):
        with pytest.raises(CallError) as e:
            root.rov("rov_role_set", guest=bad, role="viewer")
        assert code_of(e) == "bad_request"
    with pytest.raises(CallError) as e:
        root.rov("rov_role_set", guest=f"g{BOB}", role="owner")
    assert code_of(e) == "bad_request"


def test_the_default_role_is_a_setting(make_rig):
    rig = make_rig(default_role="viewer")
    assert rig.guest(ALICE).rov("rov_whoami")["role"] == "viewer"
    with pytest.raises(CallError) as e:
        rig.guest(ALICE).rov("rov_upload_begin", name="a.rawiv", size=10)
    assert code_of(e) == "forbidden"


def test_a_ban_closes_the_guests_connections_and_refuses_its_calls(rig):
    root, bob = rig.guest(ROOT, "root"), rig.guest(BOB, "bob")
    bob.rov("rov_upload_begin", name="b.rawiv", size=100)
    assert len(rig.server.uploads) == 1
    with pytest.raises(CallError) as e:
        root.rov("rov_ban", guest=f"g{ROOT}")
    assert code_of(e) == "conflict"
    root.rov("rov_ban", guest=f"g{BOB}")
    assert bob.connected is False
    assert rig.server.uploads == {}  # its uploads went with it
    assert rig.host.get(f"rov.guests.g{BOB}.banned") == "1"
    again = rig.guest(BOB, "bob")
    with pytest.raises(CallError) as e:
        again.rov("rov_whoami")
    assert code_of(e) == "forbidden"
    root.rov("rov_ban", guest=f"g{BOB}", banned=False)
    assert rig.guest(BOB).rov("rov_whoami")["role"] == "contributor"


def test_a_guests_name_follows_its_room_name(rig):
    rig.guest(ALICE, "Alice").rov("rov_whoami")
    assert rig.host.get(f"rov.guests.g{ALICE}.name") == "Alice"
    rig.guest(ALICE, "Alice R").rov("rov_whoami")
    assert rig.host.get(f"rov.guests.g{ALICE}.name") == "Alice R"


# -- datasets: push --------------------------------------------------------------------------------


def test_a_guest_goes_by_the_name_its_client_says(rig):
    # The relay names a guest's participant guest-xxxx; arirov's window says the name it picked.
    a = rig.guest(ALICE, "guest-a11c")
    assert a.rov("rov_whoami")["name"] == "guest-a11c"
    me = a.rov("rov_whoami", name="Alice")
    assert me["name"] == "Alice"
    assert rig.host.get(f"rov.people.{a.pid}.name") == "Alice"
    assert rig.host.get(f"rov.guests.g{ALICE}.name") == "Alice"
    # A call without one keeps it; the heartbeat renames; what it uploads carries it.
    assert a.rov("rov_here") is True
    assert rig.host.get(f"rov.people.{a.pid}.name") == "Alice"
    assert a.rov("rov_here", name="Alice R") is True
    assert rig.host.get(f"rov.people.{a.pid}.name") == "Alice R"
    d = rig.upload(a, "head.rawiv", blob(64, 3))
    assert rig.host.get(f"rov.datasets.{d['id']}.owner_name") == "Alice R"
    # Another participant of the same guest goes by its own.
    b = rig.guest(ALICE, "guest-a11c", pid="alice_two")
    assert b.rov("rov_whoami")["name"] == "guest-a11c"
    assert rig.host.get(f"rov.people.{a.pid}.name") == "Alice R"
    # A name is text: not empty once trimmed, short, no control characters.
    for bad in ("   ", "x" * 65, "a\nb", 7):
        with pytest.raises(CallError) as e:
            a.rov("rov_whoami", name=bad)
        assert code_of(e) == "bad_request", bad
    # Gone, its name goes with it.
    assert a.rov("rov_bye") is True
    assert a.pid not in rig.server.names


def test_an_upload_in_chunks_becomes_a_dataset_the_room_is_sent(rig):
    alice, bob = rig.guest(ALICE, "Alice"), rig.guest(BOB, "Bob")
    data = blob(300_000, 1)
    done = rig.upload(alice, "head.rawiv", data)
    sha = hashlib.sha256(data).hexdigest()
    assert done["done"] is True and done["id"] == "d1" and done["sha256"] == sha
    d = bob.get_tree("rov.datasets.d1")
    assert d["name"] == "head.rawiv" and d["kind"] == "volume" and d["size"] == "300000"
    assert d["sha256"] == sha and d["owner"] == f"g{ALICE}" and d["owner_name"] == "Alice"
    assert d["url"] == f"https://rov.test/arirov/data/{sha}/head.rawiv"
    assert rig.host.get("rov.server.used") == "300000"
    assert alice.rov("rov_whoami")["used"] == 300000
    assert rig.server.uploads == {}
    assert list((rig.dir / "data" / "uploads").iterdir()) == []


def test_an_upload_resumes_from_the_servers_offset(rig):
    alice = rig.guest(ALICE)
    data = blob(200_000, 2)
    t = alice.rov("rov_upload_begin", name="part.mrc", size=len(data))
    path = t["url"].removeprefix(rig.cfg.public_url)
    hdr = {"X-Arirov-Ticket": t["ticket"]}
    r = rig.request("PATCH", path, content=data[:70_000], headers={**hdr, "Upload-Offset": "0"})
    assert r.status_code == 200 and r.headers["Upload-Offset"] == "70000"
    # A client that lost the answer sends the same chunk again: told where the upload is.
    r = rig.request("PATCH", path, content=data[:70_000], headers={**hdr, "Upload-Offset": "0"})
    assert r.status_code == 409 and r.headers["Upload-Offset"] == "70000"
    # Content-Range says where a chunk starts too.
    r = rig.request("PATCH", path, content=data[70_000:],
                    headers={**hdr, "Content-Range": f"bytes 70000-199999/{len(data)}"})
    assert r.status_code == 200 and r.json()["done"] is True
    assert r.json()["sha256"] == hashlib.sha256(data).hexdigest()


def test_an_upload_needs_its_ticket_and_an_offset(rig):
    alice = rig.guest(ALICE)
    t = alice.rov("rov_upload_begin", name="a.off", size=10)
    path = t["url"].removeprefix(rig.cfg.public_url)
    r = rig.request("PATCH", path, content=b"0123456789",
                    headers={"X-Arirov-Ticket": "not-it", "Upload-Offset": "0"})
    assert r.status_code == 403
    r = rig.request("PATCH", path, content=b"0123456789", headers={"X-Arirov-Ticket": t["ticket"]})
    assert r.status_code == 400
    r = rig.request("PATCH", "/upload/u0000000000000000", content=b"x",
                    headers={"X-Arirov-Ticket": t["ticket"], "Upload-Offset": "0"})
    assert r.status_code == 404


def test_an_upload_may_not_pass_its_size_or_the_chunk_cap(rig):
    alice = rig.guest(ALICE)
    t = alice.rov("rov_upload_begin", name="a.off", size=10)
    path = t["url"].removeprefix(rig.cfg.public_url)
    hdr = {"X-Arirov-Ticket": t["ticket"], "Upload-Offset": "0"}
    r = rig.request("PATCH", path, content=b"0123456789AB", headers=hdr)
    assert r.status_code == 413 and "10 bytes" in r.json()["error"]
    t = alice.rov("rov_upload_begin", name="b.rawiv", size=1 << 20)
    path = t["url"].removeprefix(rig.cfg.public_url)
    r = rig.request("PATCH", path, content=blob((1 << 18) + 1),
                    headers={"X-Arirov-Ticket": t["ticket"], "Upload-Offset": "0"})
    assert r.status_code == 413 and "chunk" in r.json()["error"]


def test_a_ticket_expires(rig):
    alice = rig.guest(ALICE)
    t = alice.rov("rov_upload_begin", name="a.off", size=10)
    rig.clock.t += rig.cfg.ticket_ttl + 1
    r = rig.request("PATCH", t["url"].removeprefix(rig.cfg.public_url), content=b"0123456789",
                    headers={"X-Arirov-Ticket": t["ticket"], "Upload-Offset": "0"})
    assert r.status_code == 404
    assert list((rig.dir / "data" / "uploads").iterdir()) == []


def test_upload_names_are_arirovs_files(rig):
    alice = rig.guest(ALICE)
    for bad in ("notes.txt", "noext", "../x.rawiv", "a/b.rawiv", "a\\b.rawiv", "", "x\n.rawiv",
                "a" * 200 + ".rawiv"):
        with pytest.raises(CallError) as e:
            alice.rov("rov_upload_begin", name=bad, size=10)
        assert code_of(e) == "bad_request", bad
    for bad in (0, -1, 1.5, "10", True):
        with pytest.raises(CallError) as e:
            alice.rov("rov_upload_begin", name="a.rawiv", size=bad)
        assert code_of(e) == "bad_request", bad
    assert alice.rov("rov_upload_begin", name="1JJ4.PDB", size=10)["size"] == 10


def test_the_caps(rig):
    alice, bob, carol = rig.guest(ALICE), rig.guest(BOB), rig.guest(CAROL)
    with pytest.raises(CallError) as e:  # a file
        alice.rov("rov_upload_begin", name="big.rawiv", size=(1 << 20) + 1)
    assert code_of(e) == "too_large" and "1 MiB" in e.value.message
    for i in range(3):  # a guest: 3 MiB
        rig.upload(alice, f"v{i}.rawiv", blob(1 << 20, 10 + i))
    with pytest.raises(CallError) as e:
        alice.rov("rov_upload_begin", name="v4.rawiv", size=1)
    assert code_of(e) == "quota" and "a guest may keep" in e.value.message
    for i in range(3):
        rig.upload(bob, f"w{i}.rawiv", blob(1 << 20, 20 + i))
    rig.upload(carol, "x0.rawiv", blob(1 << 20, 30))
    t = carol.rov("rov_upload_begin", name="x1.rawiv", size=1 << 20)  # reserves the last MiB
    with pytest.raises(CallError) as e:  # the store: 8 MiB, an upload under way counted
        carol.rov("rov_upload_begin", name="x2.rawiv", size=1)
    assert code_of(e) == "quota" and "the store has" in e.value.message
    carol.rov("rov_upload_cancel", upload=t["upload"])
    assert carol.rov("rov_upload_begin", name="x2.rawiv", size=1)["size"] == 1


def test_uploads_at_once_are_capped(make_rig):
    rig = make_rig(uploads_max=2)
    alice = rig.guest(ALICE)
    alice.rov("rov_upload_begin", name="a.rawiv", size=1)
    alice.rov("rov_upload_begin", name="b.rawiv", size=1)
    with pytest.raises(CallError) as e:
        alice.rov("rov_upload_begin", name="c.rawiv", size=1)
    assert code_of(e) == "busy"
    assert rig.guest(BOB).rov("rov_upload_begin", name="c.rawiv", size=1)["size"] == 1


def test_a_guest_cancels_only_its_own_upload(rig):
    t = rig.guest(ALICE).rov("rov_upload_begin", name="a.rawiv", size=5)
    with pytest.raises(CallError) as e:
        rig.guest(BOB).rov("rov_upload_cancel", upload=t["upload"])
    assert code_of(e) == "not_found"


def test_the_same_bytes_are_stored_once(rig):
    alice, bob = rig.guest(ALICE), rig.guest(BOB)
    data = blob(100_000, 3)
    a = rig.upload(alice, "a.rawiv", data)
    again = rig.upload(alice, "a.rawiv", data)  # the same file from its owner: the same dataset
    assert again["id"] == a["id"]
    b = rig.upload(bob, "copy.rawiv", data)
    assert b["id"] != a["id"] and b["sha256"] == a["sha256"]
    assert rig.host.get("rov.server.used") == "100000"
    blobs = rig.dir / "data" / "blobs"
    assert [p.name for p in blobs.iterdir()] == [a["sha256"]]
    alice.rov("rov_dataset_remove", id=a["id"])
    assert (blobs / a["sha256"]).exists()  # bob's still names it
    bob.rov("rov_dataset_remove", id=b["id"])
    assert not (blobs / a["sha256"]).exists()


# -- datasets: pull --------------------------------------------------------------------------------


def test_a_dataset_downloads_by_its_hash_with_ranges_and_caching(rig):
    alice = rig.guest(ALICE)
    data = blob(50_000, 4)
    sha = rig.upload(alice, "head.rawiv", data)["sha256"]
    r = rig.request("GET", f"/data/{sha}/head.rawiv")
    assert r.status_code == 200 and r.content == data
    assert r.headers["etag"] == f'"{sha}"' and "immutable" in r.headers["cache-control"]
    assert r.headers["content-type"] == "application/octet-stream"
    assert r.headers["x-content-type-options"] == "nosniff"
    r = rig.request("GET", f"/data/{sha}/head.rawiv", headers={"Range": "bytes=100-199"})
    assert r.status_code == 206 and r.content == data[100:200]
    assert rig.request("HEAD", f"/data/{sha}/head.rawiv").headers["content-length"] == "50000"
    assert rig.request("GET", f"/data/{'0' * 64}/head.rawiv").status_code == 404
    assert rig.request("GET", "/data/../etc/passwd").status_code == 404
    assert rig.request("GET", "/data/not-a-hash/x.rawiv").status_code == 404
    listed = rig.request("GET", "/datasets").json()
    assert listed["d1"]["sha256"] == sha
    assert rig.request("GET", "/health").json() == {"ok": True, "datasets": 1, "used": 50000}


def test_cors_lets_the_page_fetch_and_upload(make_rig):
    rig = make_rig(origins=["https://transfix.github.io"])
    r = rig.request("OPTIONS", "/upload/u1", headers={
        "Origin": "https://transfix.github.io", "Access-Control-Request-Method": "PATCH",
        "Access-Control-Request-Headers": "upload-offset,x-arirov-ticket"})
    assert r.status_code == 200
    assert r.headers["access-control-allow-origin"] == "https://transfix.github.io"
    r = rig.request("GET", "/health", headers={"Origin": "https://evil.test"})
    assert "access-control-allow-origin" not in r.headers


# -- removing and renaming -------------------------------------------------------------------------


def test_only_the_owner_or_an_admin_removes_or_renames(rig):
    alice, bob, root = rig.guest(ALICE), rig.guest(BOB), rig.guest(ROOT)
    a = rig.upload(alice, "a.rawiv", blob(1000, 5))["id"]
    b = rig.upload(alice, "b.rawiv", blob(1000, 6))["id"]
    for fn, kw in (("rov_dataset_remove", {"id": a}),
                   ("rov_dataset_rename", {"id": a, "name": "x.rawiv"})):
        with pytest.raises(CallError) as e:
            bob.rov(fn, **kw)
        assert code_of(e) == "forbidden"
    alice.rov("rov_dataset_rename", id=a, name="head.rawiv")
    assert rig.host.get(f"rov.datasets.{a}.name") == "head.rawiv"
    with pytest.raises(CallError) as e:  # a volume stays a volume
        alice.rov("rov_dataset_rename", id=a, name="head.off")
    assert code_of(e) == "bad_request"
    root.rov("rov_dataset_remove", id=b)
    alice.rov("rov_dataset_remove", id=a)
    assert rig.host.get_tree("rov.datasets") in (None, {}, "")
    with pytest.raises(CallError) as e:
        alice.rov("rov_dataset_remove", id=a)
    assert code_of(e) == "not_found"


# -- the shared view -------------------------------------------------------------------------------


def test_the_shared_view(rig):
    alice, bob = rig.guest(ALICE), rig.guest(BOB)
    d = rig.upload(alice, "head.rawiv", blob(1000, 7))["id"]
    assert rig.host.get("rov.view.rev") == "0"
    assert alice.rov("rov_view_set", field="dataset", value=d) == 1
    assert bob.rov("rov_view_set", field="slice_z", value=0.25) == 2
    tf = json.dumps({"points": [[0, 0], [1, 1]]})
    assert bob.rov("rov_view_set", field="tf", value=tf) == 3
    v = bob.get_tree("rov.view")
    assert v["dataset"] == d and float(v["slice_z"]) == 0.25 and v["tf"] == tf and v["rev"] == "3"
    for field, value in (("dataset", "d99"), ("slice_x", "half"), ("slice_x", float("nan")),
                         ("camera", 1), ("tf", "x" * (64 << 10 | 1)), ("tf", 3)):
        with pytest.raises(CallError) as e:
            alice.rov("rov_view_set", field=field, value=value)
        assert code_of(e) in ("bad_request", "not_found"), (field, value)
    # Removing the view's dataset clears it from the view.
    alice.rov("rov_dataset_remove", id=d)
    assert rig.host.get("rov.view.dataset") == ""


# -- the people ------------------------------------------------------------------------------------


def test_the_people_are_who_called_and_leave_by_bye_or_silence(rig):
    alice, anon = rig.guest(ALICE, "Alice"), rig.guest(None, "anon")
    assert alice.rov("rov_whoami")["pid"] == alice.pid
    anon.rov("rov_whoami")
    people = rig.tree(alice, "rov.people")
    assert people[alice.pid]["name"] == "Alice" and people[alice.pid]["guest"] == f"g{ALICE}"
    assert people[alice.pid]["role"] == "contributor"
    assert people[anon.pid]["guest"] == "" and people[anon.pid]["role"] == "unverified"
    # rov_bye: gone at once.
    assert anon.rov("rov_bye") is True
    assert anon.pid not in rig.tree(alice, "rov.people")
    assert anon.rov("rov_bye") is False
    # Silence: one not heard from in PEOPLE_STALE_S is dropped by the next call's sweep.
    carol = rig.guest(CAROL, "Carol")
    carol.rov("rov_here")
    rig.clock.t += PEOPLE_STALE_S - 1
    alice.rov("rov_here")
    rig.clock.t += 2
    alice.rov("rov_here")
    people = rig.tree(alice, "rov.people")
    assert carol.pid not in people and alice.pid in people
    # A banned guest's participant goes with its connections.
    rig.guest(ROOT, "root").rov("rov_ban", guest=f"g{ALICE}")
    rig.clock.t += PEOPLE_STALE_S + 1
    rig.guest(ROOT, "root").rov("rov_here")
    assert alice.pid not in (rig.host.get_tree("rov.people") or {})


def test_an_open_connection_keeps_a_quiet_participant(rig, monkeypatch):
    """A page in a background tab can go past PEOPLE_STALE_S without a call while the relay keeps
    its link open: it stays, up to PEOPLE_QUIET_MAX_S. Its link closed, it goes at once."""
    alice, carol = rig.guest(ALICE, "Alice"), rig.guest(CAROL, "Carol")
    alice.rov("rov_here")
    carol.rov("rov_here")
    open_pids = {alice.pid, carol.pid}
    # The relay's client list (host.clients.active(): each client's connections), which the test
    # harness leaves empty.
    monkeypatch.setattr(rig.host.clients, "active", lambda: [
        {"connections": [{"pid": pid, "active": True}]} for pid in sorted(open_pids)])
    # Carol's tab is hidden: 45 s without a call, her link open.
    rig.clock.t += PEOPLE_STALE_S + 30
    alice.rov("rov_here")
    assert carol.pid in rig.tree(alice, "rov.people")
    # Silent past PEOPLE_QUIET_MAX_S, open link or not, she has left.
    rig.clock.t += PEOPLE_QUIET_MAX_S - 30
    alice.rov("rov_here")
    assert carol.pid not in rig.tree(alice, "rov.people")
    # Back, then her link closes: gone at the next sweep, without waiting out any silence.
    carol.rov("rov_here")
    assert carol.pid in rig.tree(alice, "rov.people")
    open_pids.discard(carol.pid)
    rig.clock.t += SWEEP_S + 0.5
    alice.rov("rov_here")
    people = rig.tree(alice, "rov.people")
    assert carol.pid not in people and alice.pid in people


def test_a_participants_camera_is_published_for_others_to_follow(rig):
    alice, anon, root = rig.guest(ALICE, "Alice"), rig.guest(None), rig.guest(ROOT)
    cam = {"azimuth": 30.0, "elevation": 10.0, "distance": 123.5, "cx": 1.0, "cy": 2.0, "cz": 3.0}
    assert alice.rov("rov_camera_set", **cam) is True
    got = rig.tree(anon, f"rov.people.{alice.pid}.camera")
    assert {k: float(v) for k, v in got.items()} == cam
    # Sooner than CAMERA_MIN_S after the last, it is dropped; later, taken.
    assert alice.rov("rov_camera_set", **{**cam, "azimuth": 31.0}) is False
    rig.clock.t += 0.1
    assert alice.rov("rov_camera_set", **{**cam, "azimuth": 31.0}) is True
    assert float(rig.host.get(f"rov.people.{alice.pid}.camera.azimuth")) == 31.0
    # A republish (a role change) keeps it.
    root.rov("rov_role_set", guest=f"g{ALICE}", role="viewer")
    assert float(rig.host.get(f"rov.people.{alice.pid}.camera.azimuth")) == 31.0
    assert rig.host.get(f"rov.people.{alice.pid}.role") == "viewer"
    # Part of one is merged into what it had.
    rig.clock.t += 0.1
    assert alice.rov("rov_camera_set", distance=50.0) is True
    got = rig.tree(anon, f"rov.people.{alice.pid}.camera")
    assert float(got["distance"]) == 50.0 and float(got["azimuth"]) == 31.0
    for bad in ({**cam, "distance": float("nan")}, {}, {**cam, "cx": "1"}, {**cam, "cy": True}):
        rig.clock.t += 0.1
        with pytest.raises(CallError) as e:
            alice.rov("rov_camera_set", **bad)
        assert code_of(e) == "bad_request", bad


def test_marks(rig):
    alice, bob, root = rig.guest(ALICE), rig.guest(BOB), rig.guest(ROOT)
    m = alice.rov("rov_mark_add", x=1, y=2.5, z=-3, label="tumor")
    assert m == "m1"
    got = bob.get_tree("rov.view.marks.m1")
    assert got["label"] == "tumor" and float(got["y"]) == 2.5 and got["owner"] == f"g{ALICE}"
    assert bob.rov("rov_mark_add", x=0, y=0, z=0) == "m2"
    assert rig.host.get("rov.view.marks.m2.label") == "mark"
    with pytest.raises(CallError) as e:
        bob.rov("rov_mark_remove", id="m1")
    assert code_of(e) == "forbidden"
    root.rov("rov_mark_remove", id="m1")
    bob.rov("rov_mark_remove", id="m2")
    for bad in ({"x": 0, "y": 0}, {"x": "a", "y": 0, "z": 0}, {"x": True, "y": 0, "z": 0},
                {"x": 0, "y": 0, "z": 0, "label": "\x07"}):
        with pytest.raises(CallError) as e:
            alice.rov("rov_mark_add", **bad)
        assert code_of(e) == "bad_request", bad


# -- across restarts -------------------------------------------------------------------------------


def test_a_restart_keeps_datasets_guests_and_view_and_drops_uploads(rig):
    root, alice = rig.guest(ROOT), rig.guest(ALICE, "Alice")
    data = blob(5000, 8)
    d = rig.upload(alice, "head.rawiv", data)
    alice.rov("rov_view_set", field="dataset", value=d["id"])
    alice.rov("rov_mark_add", x=1, y=1, z=1)
    alice.rov("rov_upload_begin", name="half.rawiv", size=100)  # under way at the restart
    root.rov("rov_role_set", guest=f"g{ALICE}", role="viewer")
    rig.restart()
    assert rig.host.get_tree(f"rov.datasets.{d['id']}")["sha256"] == d["sha256"]
    assert rig.host.get("rov.view.dataset") == d["id"]
    assert rig.host.get("rov.view.marks.m1.owner") == f"g{ALICE}"
    assert rig.host.get(f"rov.guests.g{ALICE}.role") == "viewer"
    assert rig.server.uploads == {} and list((rig.dir / "data" / "uploads").iterdir()) == []
    assert rig.request("GET", f"/data/{d['sha256']}/head.rawiv").content == data
    # Ids aren't reused.
    rig.guest(ROOT).rov("rov_role_set", guest=f"g{ALICE}", role="contributor")
    assert rig.upload(rig.guest(ALICE), "b.rawiv", blob(10, 9))["id"] == "d2"
