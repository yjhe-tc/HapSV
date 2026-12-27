"""Check the installed entry point from outside the source tree."""
import importlib.metadata
import subprocess
import sys
import tempfile
import unittest

from hapsv import __version__


class DispatchTests(unittest.TestCase):
    def cli(self, *args):
        with tempfile.TemporaryDirectory() as tmp:
            return subprocess.run([sys.executable, "-m", "hapsv", *args], cwd=tmp,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  text=True, timeout=30)

    def test_version(self):
        self.assertEqual(importlib.metadata.version("hapsv"), __version__)
        for command in [[], ["phasing"], ["call"]]:
            result = self.cli(*command, "--version")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertIn(__version__, result.stdout)

    def test_help(self):
        for command in [[], ["phasing"], ["call"]]:
            result = self.cli(*command, "--help")
            self.assertEqual(result.returncode, 0, result.stdout)
            self.assertIn("hapsv", result.stdout)
        self.assertIn("phasing", self.cli().stdout)
        self.assertIn("call", self.cli().stdout)

    def test_usage_error(self):
        for args in [["unknown"], ["call"], ["phasing"]]:
            res = self.cli(*args)
            self.assertEqual(res.returncode, 2, res.stdout)
            self.assertNotIn("Traceback", res.stdout)
