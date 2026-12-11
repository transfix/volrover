"""A probe program in arirov's context (tests/arirov/run.sh), as bin/arirov --app runs one:
ariglx run --python-path share/arirov/python app_probe.py (the test takes a snapshot --png: a
Python program needs a window, not --terminal). It loads arirov, adds a function the document's
programs call, and on the first frame has a program call it and show the answer in the status
line. On the next frame it prints the status line back, for the test to read on stdout."""

import arirov

host = arirov.start()


@host.function("probe-label")
def probe_label(x):
    return "app_probe: twice %d = %d" % (x, 2 * x)


frames = []


def on_frame(dt):
    frames.append(dt)
    if len(frames) == 1:
        host.run_program('(state-set "app.status" (probe-label 21))')
    elif len(frames) == 2:
        print("status: %s" % host.get("app.status"), flush=True)


host.on_frame(on_frame)
host.run()
