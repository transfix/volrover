# arirov

**arirov** is VolumeRover as an [Ariadne](https://github.com/transfix/libcvc/blob/master/docs/ARIADNE.md)
application: open volumes, surfaces and contours, browse them as datasets, and run VolumeRover's
tools on them. It is documents only, `share/arirov/main.ari` and its icons. Every node type, job
and verb it uses is libcvc's, and every tool window is a component of libcvc's library, so it runs
in the stock `arigl`, in `ariglx` (with a Python console) and in an arigl-web page.

It lives here, beside the legacy VolumeRover2 and volrover3 it replaces, until it reaches parity
(libcvc's [apps roadmap](https://github.com/transfix/libcvc/blob/master/docs/roadmap/VOLROVER-TEXMOL-APPS-ROADMAP.md),
§5 and §9 item 2). It is built the way [nicotina](https://github.com/cy-pca/nicotina) is.

> **Status: AR1 part 1.** It needs libcvc 4.0.16 or newer (`meta.min_libcvc`): `data-new`,
> `data-close`, the mesh encoder and optional `python:` blocks came in transfix/libcvc#1755.

## Running it

```bash
cvcpkg install arigl                 # libcvc 4.0.16 or newer
bin/arirov                           # a window: arigl run share/arirov/main.ari
bin/arirov --python                  # ariglx: the Python console too (cvcpkg install ariglx)
bin/arirov --terminal                # drawn in the terminal
ARIROV_ARIGL=~/libcvc/build/bin/arigl bin/arirov    # a libcvc build
```

Once the `arirov` recipe (`recipes/arirov`) is published, `cvcpkg install arirov` installs the
documents and the launcher beside the stock host. On Windows the launcher is `bin\arirov.cmd`.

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
- **Tools.** Each window is `include:`d from libcvc's collections: `volume/` (the volume grid,
  the filters, the material classes, the transfer function), `mesh/` (Tight Cocone, pockets and
  tunnels, secondary structures, the skeleton and mesh tools, the contour tiler, LBIE), `params/`
  (the GenSeg, tiler and skeleton panels) and `dev/` (processes, the state inspector, the exec
  console, the Python console). Each data
  tool runs as a job beside the frame; its result becomes a new dataset (`data-new`, then
  `data-put`), named for the tool and its input, and a filtered volume is made current in place
  of its input. A Jobs window lists every tool's progress, with Stop.

## Tests

`tests/arirov/run.sh` runs on the stock arigl (`.github/workflows/arirov.yml` installs it from
cvcpkg.org with `ci/arirov/install-hosts.sh`):

- the launcher, from the checkout and from a prefix the recipe's `build.sh` installed into;
- `arigl check`: it loads with no warning;
- `arigl snapshot --terminal`: the menu bar and the data browser as text;
- `arigl snapshot --png`: the main window against `tests/arirov/golden/arirov.png`, with libcvc's
  tolerance for its goldens (`tests/arirov/png_compare.py`).

While the newest arigl on cvcpkg.org has a libcvc older than `meta.min_libcvc`, the workflow runs
only the launcher and recipe tests and marks the other three skipped, with a warning in the job's
summary. After a libcvc release, re-run the job (or the workflow, `workflow_dispatch`) and it
installs the new arigl.

## Not here yet (AR1 part 2)

- **A scripted run of each tool on a fixture.** The stock hosts can't run one yet: `ari test` has
  no GL scene and `arigl` has no test command. libcvc ran it as a C++ test before arirov moved here
  (`cvcgl_arirov`, in transfix/libcvc#1755's history); it comes back as test documents once
  `arigl` can run them.
- **The skeleton and LBIE on the current dataset.** `mesh_lab` and `fe_lab` read a file of their
  own (their window's File field) and start from a built-in placeholder, so they do not take the
  current geometry or volume, and their results are not datasets yet.
- Save asks for a name, not a place; File > Save / Load Property Map; Help > About's version line.
