# arirov

**arirov** is VolumeRover as an [Ariadne](https://github.com/transfix/libcvc/blob/master/docs/ARIADNE.md)
application: open volumes, surfaces and contours, browse them as datasets, and run VolumeRover's
tools on them. It is documents and a small Python package: `share/arirov/main.ari`, its icons and
`share/arirov/python/arirov`. Every node type, job and verb it uses is libcvc's, and every tool
window is a component of libcvc's library. It runs in `ariglx` (arigl with an embedded Python), so
Python extensions and Python programs work in its context, and in `ariglx-web` in a browser. The
stock `arigl` runs it too, without the Python.

It lives here, beside the legacy VolumeRover2 and volrover3 it replaces, until it reaches parity
(libcvc's [apps roadmap](https://github.com/transfix/libcvc/blob/master/docs/roadmap/VOLROVER-TEXMOL-APPS-ROADMAP.md),
§5 and §9 item 2). It is built the way [nicotina](https://github.com/cy-pca/nicotina) is.

> **Status: AR1 part 1.** It needs libcvc 4.0.23 or newer (`meta.min_libcvc`): `data-new`,
> `data-close`, the mesh encoder and optional `python:` blocks came in transfix/libcvc#1755, the
> HLS Surface dialog in transfix/libcvc#1816, and the shared, fitted transfer function
> (`follow:`, `fit_opacity:`, volume_grid's `tf_window`) in transfix/libcvc#1899, with the
> fitted opacity's table sized for VTK in transfix/libcvc#1928. The Shared session window's link
> to arirov's server takes its room-calls and mirrors its namespace (`relay-open`'s `calls` and
> `subscribe`, transfix/libcvc#1997).

## Running it

```bash
cvcpkg install ariglx                # libcvc 4.0.23 or newer
bin/arirov                           # a window: ariglx run share/arirov/main.ari
bin/arirov -- vh4.rawiv head.off     # with datasets open (files, or https:// with --net-allow)
bin/arirov --no-python               # the stock arigl: no Python console, extensions or programs
bin/arirov --terminal                # drawn in the terminal
bin/arirov --app myapp.py            # a Python program in arirov's context
ARIROV_ARIGL=~/libcvc/build/bin/ariglx bin/arirov    # a libcvc build
ARIROV_SERVER_ORIGIN=https://example.org bin/arirov  # another server's datasets (none: no grant)
```

The launcher passes `--net-allow https://paladin.sublevels.net`, so File > Shared session... can
load and upload arirov's server's datasets.

**From a release.** Each VolumeRover release (a `v*` tag) has arirov's archives beside its other
packages, `arirov-VERSION-PLATFORM-ARCH` (`.tar.gz` on Linux, `.zip` on macOS and Windows), for
Linux x86_64 and arm64, macOS arm64 and Windows x86_64. Each is a hermetic cvcpkg prefix: ariglx
and everything it needs to run from cvcpkg.org (libcvc, its component library, vtk, SDL3, CPython
with numpy), and arirov installed into it by its recipe; headers, static and import libraries and
debug symbols are left out. Unpack it anywhere and run `bin/arirov` (`bin\arirov.cmd` on
Windows); nothing else is installed. `.github/workflows/arirov-bundle.yml` builds them
(`ci/arirov/bundle.sh`), unpacks each in another directory and runs ariglx, its Python, the
launcher and `tests/arirov/run.sh` there, on each pull request that touches arirov and on the tag,
where `release.yml`'s release job attaches them. A platform whose ariglx has a libcvc older than
`meta.min_libcvc` is left out of the release, with a warning.

Once the `arirov` recipe (`recipes/arirov`) is published, `cvcpkg install arirov` installs the
documents, the package and the launcher beside ariglx. On Windows the launcher is
`bin\arirov.cmd`.

**In a browser:** https://transfix.github.io/volrover/ runs arirov in ariglx-web, with the datasets
libcvc's demos use (VolRover's `vh4.rawiv` CT and TexMol's `head.off`) open.
`.github/workflows/arirov-pages.yml` builds it (`ci/arirov/pages.sh`) and deploys it from master.
The page's config points the Shared session window at the server's WebSocket
(`--set share.url=wss://paladin.sublevels.net/arirov-ws`), grants its origin, and gives the page
a device key of its own, so each browser is the same guest on each visit.

## Python: extensions and programs

`main.ari`'s `python:` block puts `share/arirov/python` on `sys.path`, imports the `arirov`
package and calls `arirov.load_extensions()`. The console's cells (View > Dev tools > Python
console) run in the same namespace, with `arirov` imported.

**An extension** is a module with `setup(host)`, called with the `pycvc.ari.Host` running arirov:
it adds functions the document's programs can call (`host.function`), watches state
(`host.watch`), runs on each frame (`host.on_frame`) and calls arirov's helpers. Name it in
`ARIROV_EXTENSIONS` (commas or spaces between names) and put its directory on the host's
`--python-path`, or register it from an installed package as an entry point in the group
`arirov.extensions`. One that fails to load is reported on stderr, and the others still load.

```python
# myext.py:  ARIROV_EXTENSIONS=myext bin/arirov --python-path .
import arirov

def setup(host):
    @host.function("myext-count")
    def count():
        return len(arirov.datasets())

    arirov.status("myext: ready")
```

**A program** runs arirov inside itself: `arirov.start(args)` loads `main.ari` (with `args` as the
datasets to open) and returns the Host, and the program adds what it needs before `host.run()`.
`bin/arirov --app myapp.py` runs one with the package on its path.

```python
import arirov

host = arirov.start(["vh4.rawiv"])
host.on_frame(lambda dt: None)       # the program's own work, each frame
host.run()
```

The package's helpers: `arirov.host()`, `arirov.datasets()` (the data browser's rows: name, kind,
key, shown), `arirov.open_dataset(uri)`, `arirov.status(text)`, `arirov.loaded` and
`arirov.failed` (the extensions), `arirov.DOCUMENT`.

## What it does

- **Menus.** File (Open, Save, Close, Quit), View (the data browser, the volume grid, the transfer
  function, the raycast, viewer settings, the camera, Dev tools), Tools, Segmentation, Meshing,
  and Help (About), which joins the shell's Help menu when arirov runs inside libcvc's shell.
- **Datasets.** Each file the user opens (File > Open, `file_dialog:` and `data-open`) is a dataset
  under the app's prefix, `data.d0`, `data.d1`, ..., never reused. The data browser lists them (a
  `table`: show, name, kind, status, current) with Make current, Rename, Save and Close, the
  selected one's outputs in a `tree`. Close frees the dataset (`data-close`).
- **The current volume.** Every volume tool takes it as its input. `data.volume` is a dataset of
  the app's own whose volume is the chosen one's (`data-put` of that very volume, no copy), so the
  main view's raycast, `volume_grid` (GenSeg on its Segmentation tab), the filters and the
  material classes all follow the data browser's choice: VolumeRover2's View > Select Current
  Volume. `data.geometry` does the same for the surface tools and `data.contours` for the contour
  tiler.
- **One transfer function.** The main view's volume and the volume grid's planes and 3D view draw
  the current volume through one model, the main view's: the grid's node follows it
  (`transfer_function: { follow: render }`), View > Transfer function edits it, the volume grid's
  Transfer function tab opens that window, and every editor on it shows the others' edits. Its
  opacity starts fitted to the volume's histogram (`fit_opacity`): the background clear, then a
  cubed ramp, so a CT shows bone inside a faint shell of soft tissue. Each new current volume is
  fitted again until someone edits the transfer function.
- **Tools.** Each window is `include:`d from libcvc's collections: `volume/` (the volume grid,
  the filters, the material classes, the transfer function, the HLS surface), `mesh/` (Tight
  Cocone, pockets and tunnels, secondary structures, the skeleton and mesh tools, the contour
  tiler, LBIE), `params/` (the GenSeg, tiler and skeleton panels) and `dev/` (processes, the state
  inspector, the exec console, the Python console). Each data tool runs as a job beside the frame;
  its result becomes a new dataset (`data-new`, then `data-put`), named for the tool and its input,
  and a filtered volume is made current in place of its input. Tools > HLS Surface (VolumeRover2's
  dialog, libcvc's `cvc::hls_surface`) takes the current geometry's points; its volume is a new
  dataset, and the main view draws the last one as its isosurface, at the level its run found, in
  place of the geometry. A Jobs window lists every tool's progress, with Stop.
- **A shared session.** File > Shared session... joins arirov's server
  ([`server/`](server/README.md), on arisrvx at paladin.sublevels.net), a room where people share
  datasets and a view:
  - **Connect** opens a link to the server's relay (`relay-open` with `calls` and `subscribe`):
    `grpcs://paladin.sublevels.net:7710` natively, the page's `wss://` in a browser. The relay
    verifies the device's key, and the server knows it as a guest, `g` and 16 hex digits, the
    same on each visit. The window says the guest id and role.
  - **Datasets in the room**: name, kind, size and who uploaded it. **Load** (or a double-click)
    opens one here from the server and makes it current. **Upload...** sends a file the user picks,
    in chunks, with a progress bar; **Remove** takes out one's own (an admin's: any). The server
    checks the caps (2 GB a file, 10 GB in all).
  - **People**: everyone in the room, with their guest id and role. **Follow camera** makes the
    main view's camera follow theirs: each client sends its camera's orbit to the server, which
    publishes it with the people.
  - **Follow the room's view**: the room's dataset, transfer function and volume grid planes are
    this view's, both ways. A change here is sent at most ten times a second, and the planes go as
    fractions of the volume.
  - A viewer (an unverified device, or a guest an admin made one) loads and follows; a contributor
    (every verified guest, by default) also uploads and changes the shared view.

## Tests

`tests/arirov/run.sh` runs on ariglx (`.github/workflows/arirov.yml` installs it from cvcpkg.org
with `ci/arirov/install-hosts.sh`):

- the launcher, from the checkout and from a prefix the recipe's `build.sh` installed into;
- the `arirov` package against a stand-in host (`tests/arirov/test_arirov_package.py`, no
  Ariadne host needed);
- `ariglx check`: it loads with no warning but the Shared session window's optional verbs, which
  `check` doesn't attach (`run` and `test` do);
- `ariglx snapshot --terminal`: the menu bar and the data browser as text;
- Python in the host: an extension (`tests/arirov/ext_probe.py`, through `ARIROV_EXTENSIONS`) and
  a program (`tests/arirov/app_probe.py`, as `--app` runs it) each run in arirov's context (the
  program as a `snapshot --png`: a Python program needs a window, so a display or Xvfb);
- `ariglx snapshot --png`: the main window against `tests/arirov/golden/arirov.png`, with libcvc's
  tolerance for its goldens (`tests/arirov/png_compare.py`);
- `ariglx test`: `main.ari`'s `tests:` block, each a tool's scripted run on data the test makes
  (Tools > HLS Surface on the built-in bunny), offscreen where there is a display;
- the server: its tests under arisrvx's Python, `arisrvx check`, and with the server on loopback,
  a client end to end (`server/tests/e2e_client.ari`) and `main.ari`'s Shared session tests
  (`share_*`, run with `--set share.test=1`): connect, the tables, a dataset uploaded, loaded from
  the room and removed, the planes and the transfer function both ways, and the camera.

While the newest ariglx on cvcpkg.org has a libcvc older than `meta.min_libcvc`, the workflow runs
only the launcher, recipe and package tests and marks the others skipped, with a warning in the
job's summary; the Pages workflow builds and checks the page but does not deploy it. After a libcvc
release, re-run the jobs (or `workflow_dispatch`); the Pages workflow's daily run picks it up too.

## Not here yet (AR1 part 2)

- **A scripted run of the other tools.** `arigl test` (transfix/libcvc#1801) runs `main.ari`'s
  `tests:`, which has HLS Surface's so far. libcvc ran the others as a C++ test before arirov moved
  here (`cvcgl_arirov`, in transfix/libcvc#1755's history).
- **The skeleton and LBIE on the current dataset.** `mesh_lab` and `fe_lab` read a file of their
  own (their window's File field) and start from a built-in placeholder, so they do not take the
  current geometry or volume, and their results are not datasets yet.
- Save asks for a name, not a place; File > Save / Load Property Map; Help > About's version line.
- **The shared session's marks and logins.** The server keeps marks in the shared view
  (`rov_mark_add`), which the window does not show yet, and everyone is a guest until logins come.
