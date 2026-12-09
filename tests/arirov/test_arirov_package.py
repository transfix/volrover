"""The arirov Python package (share/arirov/python/arirov), with a stand-in for pycvc.ari's Host:
no Ariadne host needed. Run by tests/arirov/run.sh, or alone: python3 test_arirov_package.py."""

import os
import sys
import tempfile
import textwrap
import types
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARE = HERE.parent.parent / "share" / "arirov"
sys.path.insert(0, str(SHARE / "python"))


class FakeHost:
    """The part of pycvc.ari.Host arirov uses: state by key, programs and functions recorded."""

    def __init__(self):
        self.state = {}
        self.programs = []
        self.functions = {}
        self.loaded = []

    def get(self, key, default=None):
        return self.state.get(key, default)

    def get_int(self, key, default=0):
        try:
            return int(self.state[key])
        except (KeyError, ValueError):
            return default

    def set(self, key, value):
        self.state[key] = str(value)

    def run_program(self, script, done=None):
        self.programs.append(script)

    def function(self, name, fn=None):
        def mark(f):
            self.functions[name] = f
            return f
        return mark(fn) if fn is not None else mark

    def load(self, path, args=None):
        self.loaded.append((path, list(args or [])))
        return []


def install_fake_pycvc(host):
    pycvc = types.ModuleType("pycvc")
    ari = types.ModuleType("pycvc.ari")
    ari.current_host = lambda: host
    pycvc.ari = ari
    sys.modules["pycvc"] = pycvc
    sys.modules["pycvc.ari"] = ari


import arirov  # noqa: E402 - after sys.path


class ArirovPackage(unittest.TestCase):
    def setUp(self):
        self.host = FakeHost()
        install_fake_pycvc(self.host)
        self.saved_env = os.environ.get(arirov.EXTENSIONS_ENV)
        self.tmp = tempfile.TemporaryDirectory()
        sys.path.insert(0, self.tmp.name)

    def tearDown(self):
        sys.path.remove(self.tmp.name)
        self.tmp.cleanup()
        for name in [m for m in sys.modules if m.startswith("arirov_test_ext")]:
            del sys.modules[name]
        if self.saved_env is None:
            os.environ.pop(arirov.EXTENSIONS_ENV, None)
        else:
            os.environ[arirov.EXTENSIONS_ENV] = self.saved_env

    def module(self, name, source):
        Path(self.tmp.name, name + ".py").write_text(textwrap.dedent(source), encoding="utf-8")

    def test_the_document_is_arirovs_main_ari(self):
        self.assertEqual(Path(arirov.DOCUMENT), SHARE / "main.ari")
        self.assertTrue(Path(arirov.DOCUMENT).is_file())

    def test_a_dsl_string_escapes_quotes_backslashes_and_control_characters(self):
        self.assertEqual(arirov.dsl_string("plain"), '"plain"')
        self.assertEqual(arirov.dsl_string('a "b" \\c'), '"a \\"b\\" \\\\c"')
        self.assertEqual(arirov.dsl_string("line\nnext\ttab"), '"line\\x0anext\\x09tab"')

    def test_open_dataset_runs_arirov_load(self):
        arirov.open_dataset('https://example.org/v "1".rawiv')
        self.assertEqual(self.host.programs,
                         ['(arirov-load "https://example.org/v \\"1\\".rawiv")'])

    def test_datasets_reads_the_data_browser_rows(self):
        self.host.state.update({
            "app.sets.count": "2",
            "app.sets.0.name": "vh4", "app.sets.0.kind": "volume", "app.sets.0.k": "0",
            "app.sets.0.shown": "1",
            "app.sets.1.name": "head", "app.sets.1.kind": "geometry", "app.sets.1.k": "3",
            "app.sets.1.shown": "0",
        })
        self.assertEqual(arirov.datasets(), [
            {"name": "vh4", "kind": "volume", "key": "data.d0", "shown": True},
            {"name": "head", "kind": "geometry", "key": "data.d3", "shown": False},
        ])

    def test_status_sets_the_status_line(self):
        arirov.status("ready")
        self.assertEqual(self.host.state["app.status"], "ready")

    def test_no_host_says_so(self):
        install_fake_pycvc(None)
        self.assertIsNone(arirov.host())
        with self.assertRaisesRegex(RuntimeError, "scripting host"):
            arirov.status("x")

    def test_extension_names_split_on_commas_and_spaces(self):
        os.environ[arirov.EXTENSIONS_ENV] = " a, b  c,,d "
        self.assertEqual(arirov.extension_names(), ["a", "b", "c", "d"])

    def test_an_extension_is_imported_and_set_up_with_the_host(self):
        self.module("arirov_test_ext_a", """
            def setup(host):
                @host.function("ext-a-twice")
                def twice(x):
                    return 2 * x
                host.set("ext_a.ready", 1)
            """)
        os.environ[arirov.EXTENSIONS_ENV] = "arirov_test_ext_a"
        self.assertEqual(arirov.load_extensions(), ["arirov_test_ext_a"])
        self.assertEqual(self.host.functions["ext-a-twice"](21), 42)
        self.assertEqual(self.host.state["ext_a.ready"], "1")

    def test_a_failing_extension_is_reported_and_the_others_still_load(self):
        self.module("arirov_test_ext_bad", "def setup(host):\n    raise ValueError('no')\n")
        self.module("arirov_test_ext_good", "def setup(host):\n    host.set('good', 'yes')\n")
        os.environ[arirov.EXTENSIONS_ENV] = (
            "arirov_test_ext_bad,arirov_test_ext_missing,arirov_test_ext_good")
        saved, sys.stderr = sys.stderr, open(os.devnull, "w")
        try:
            loaded = arirov.load_extensions()
        finally:
            sys.stderr.close()
            sys.stderr = saved
        self.assertEqual(loaded, ["arirov_test_ext_good"])
        self.assertEqual(self.host.state["good"], "yes")
        self.assertIn("ValueError: no", arirov.failed["arirov_test_ext_bad"])
        self.assertIn("arirov_test_ext_missing", arirov.failed)

    def test_an_extension_without_setup_is_just_imported(self):
        self.module("arirov_test_ext_plain", "IMPORTED = True\n")
        os.environ[arirov.EXTENSIONS_ENV] = "arirov_test_ext_plain"
        self.assertEqual(arirov.load_extensions(), ["arirov_test_ext_plain"])
        self.assertTrue(sys.modules["arirov_test_ext_plain"].IMPORTED)

    def test_an_entry_point_names_a_module_or_its_setup(self):
        calls = []

        class EntryPoint:
            def __init__(self, name, obj):
                self.name, self._obj = name, obj

            def load(self):
                return self._obj

        module = types.ModuleType("arirov_test_ext_ep")
        module.setup = lambda host: calls.append(("module", host))
        os.environ.pop(arirov.EXTENSIONS_ENV, None)
        saved = arirov._entry_points
        arirov._entry_points = lambda: [
            EntryPoint("by-module", module),
            EntryPoint("by-function", lambda host: calls.append(("function", host))),
        ]
        try:
            self.assertEqual(arirov.load_extensions(), ["by-module", "by-function"])
        finally:
            arirov._entry_points = saved
        self.assertEqual(calls, [("module", self.host), ("function", self.host)])

    def test_start_loads_arirov_with_its_datasets(self):
        h = arirov.start(["vh4.rawiv", Path("head.off")])
        self.assertIs(h, self.host)
        self.assertEqual(self.host.loaded, [(arirov.DOCUMENT, ["vh4.rawiv", "head.off"])])


if __name__ == "__main__":
    unittest.main()
