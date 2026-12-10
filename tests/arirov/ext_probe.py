"""A probe extension (tests/arirov/run.sh): ARIROV_EXTENSIONS=ext_probe, with this directory on
the host's --python-path. On arirov's first frame it shows, in the status line, that it ran in
arirov's context and what the data browser holds."""

import arirov


def setup(host):
    frames = []

    def first_frame(dt):
        if frames:
            return
        frames.append(dt)
        arirov.status("ext_probe: %d frame, %d datasets" % (len(frames), len(arirov.datasets())))

    host.on_frame(first_frame)
