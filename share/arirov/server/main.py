"""arirov's shared-scene server, run by arisrvx beside its relay (libcvc's
docs/roadmap/ARIROV_SHARED_SCENE.md):

    arisrvx --python main.py --doc server.ari --bind-writes on --room arirov [relay flags]

Its settings come from the environment (ARIROV_*: arirov_server/config.py); its HTTP service, which
clients download datasets from and upload them to, listens at ARIROV_HTTP_LISTEN (127.0.0.1:7713).
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from pycvc.ariadne import Host, serve_asgi  # noqa: E402

from arirov_server.config import Config  # noqa: E402
from arirov_server.service import Server  # noqa: E402

host = Host()
server = Server(host, Config.from_env())
addr, _, port = server.cfg.http_listen.rpartition(":")
serve_asgi(server.app, host=addr or "127.0.0.1", port=int(port))
host.run()
