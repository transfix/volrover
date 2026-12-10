"""arirov's Python side: the hooks for extensions, and for Python programs run in arirov's context.

arirov runs in ariglx, arigl with an embedded Python (bin/arirov; ariglx-web in a browser). Its
main document's ``python:`` block puts this package's directory on ``sys.path``, imports it and
calls ``load_extensions()``. A program run in arirov's context (``bin/arirov --app prog.py``)
imports it too and calls ``start()``.

An extension is a Python module, named in ``$ARIROV_EXTENSIONS`` (separated by commas or spaces;
``bin/arirov --python-path DIR`` puts a directory of them on ``sys.path``) or registered by an
installed package under the ``arirov.extensions`` entry-point group. arirov imports each one at
load and, if it defines ``setup(host)``, calls that with the ``pycvc.ari.Host`` over arirov. There
it can register functions the document's programs and the Python console call
(``host.function``), watch keys (``host.watch``), run code each frame (``host.on_frame``), and read
and write the app's state (``host.get``, ``host.set``). ``datasets()`` lists the data browser's
rows and ``open_dataset(uri)`` opens a file or URI as File > Open does.

    # my_tools.py, run as: ARIROV_EXTENSIONS=my_tools bin/arirov --python-path DIR
    import arirov

    def setup(host):
        @host.function("my-histogram")
        def histogram(key):
            ...
        arirov.status("my_tools loaded")

Natively an extension runs with the user's authority, as any program they start does.
"""

from __future__ import annotations

import importlib
import os
import re
import sys
import traceback
import types
from pathlib import Path

#: arirov's main document: share/arirov/main.ari, two directories above this package.
DOCUMENT = str(Path(__file__).resolve().parents[2] / "main.ari")
#: The environment variable that names extension modules.
EXTENSIONS_ENV = "ARIROV_EXTENSIONS"
#: The entry-point group an installed package registers an extension under.
ENTRY_POINT_GROUP = "arirov.extensions"

#: The extensions the last load_extensions() loaded, by name, in order.
loaded: list[str] = []
#: The ones that failed, by name: the error.
failed: dict[str, str] = {}


def host():
    """The ``pycvc.ari.Host`` over the arirov this interpreter runs in; None under plain
    ``python`` or when pycvc is missing."""
    try:
        from pycvc.ari import current_host
    except ImportError:
        return None
    return current_host()


def _host():
    h = host()
    if h is None:
        raise RuntimeError("arirov: not running in a scripting host (run arirov in ariglx)")
    return h


def dsl_string(text: str) -> str:
    """``text`` as a DSL string literal: quoted, with backslashes, quotes and control characters
    escaped."""
    out = []
    for ch in str(text):
        if ch in ('"', "\\"):
            out.append("\\" + ch)
        elif ord(ch) < 0x20 or ord(ch) == 0x7F:
            out.append("\\x%02x" % ord(ch))
        else:
            out.append(ch)
    return '"' + "".join(out) + '"'


def open_dataset(uri: str) -> None:
    """Open the file or URI as a new dataset, as File > Open does (the document's
    ``arirov-load``). A relative path is the document's directory's; a URL needs the network on
    (``--net-allow ORIGIN``). It runs in the next frame."""
    _host().run_program("(arirov-load " + dsl_string(uri) + ")")


def datasets() -> list[dict]:
    """The data browser's rows, in order: each a dict of ``name``, ``kind`` (``volume``,
    ``geometry``, ``contours``, ``molecule``, or ``""`` while it is read), ``key`` (its data
    node, ``data.d<k>``) and ``shown``."""
    h = _host()
    rows = []
    for i in range(h.get_int("app.sets.count", 0)):
        at = "app.sets.%d." % i
        rows.append({
            "name": h.get(at + "name", ""),
            "kind": h.get(at + "kind", ""),
            "key": "data.d" + (h.get(at + "k", "") or ""),
            "shown": h.get(at + "shown", "") == "1",
        })
    return rows


def status(text: str) -> None:
    """Show ``text`` in arirov's status line."""
    _host().set("app.status", text)


def extension_names() -> list[str]:
    """The modules ``$ARIROV_EXTENSIONS`` names."""
    return [n for n in re.split(r"[\s,]+", os.environ.get(EXTENSIONS_ENV, "")) if n]


def _entry_points() -> list:
    try:
        from importlib.metadata import entry_points
    except ImportError:
        return []
    try:
        return list(entry_points(group=ENTRY_POINT_GROUP))
    except TypeError:  # Python before 3.10: a dict of groups
        return list(entry_points().get(ENTRY_POINT_GROUP, []))


def load_extensions(h=None) -> list[str]:
    """Import each extension (``$ARIROV_EXTENSIONS``, then the ``arirov.extensions`` entry
    points) and call its ``setup(host)``. An entry point may name the setup function itself.
    One that fails is reported on stderr and in ``failed``, and the rest still load. Returns the
    names loaded (also kept in ``loaded``)."""
    h = host() if h is None else h
    del loaded[:]
    failed.clear()
    loaders = [(name, lambda name=name: importlib.import_module(name))
               for name in extension_names()]
    loaders += [(ep.name, ep.load) for ep in _entry_points()]
    for name, load in loaders:
        if name in loaded:
            continue
        try:
            obj = load()
            if isinstance(obj, types.ModuleType):
                setup = getattr(obj, "setup", None)
            else:
                setup = obj
            if callable(setup):
                setup(h)
        except Exception as e:  # noqa: BLE001 - one extension must not stop arirov
            failed[name] = "%s: %s" % (type(e).__name__, e)
            print("arirov: extension %s did not load:" % name, file=sys.stderr)
            traceback.print_exc()
            continue
        loaded.append(name)
    return list(loaded)


def start(args=(), **host_options):
    """For a program run in arirov's context (``bin/arirov --app prog.py``): the Host over this
    ariglx (or a new one, with ``host_options``, under plain ``python``) with arirov's document
    loaded. ``args`` are arirov's own: the datasets to open. Register what the program adds on the
    Host, then call ``host.run()``."""
    h = host()
    if h is None:
        from pycvc.ari import Host
        h = Host(**host_options)
    h.load(DOCUMENT, [str(a) for a in args])
    return h
