"""Lifecycle tests for the shared local model servers, using a stand-in llama-server."""

import os
from pathlib import Path
import stat
import sys
from tempfile import TemporaryDirectory
import time
import unittest
from unittest.mock import patch

import zmap_react_model as rm

FAKE_SERVER = '''#!{python}
import json, sys
from http.server import BaseHTTPRequestHandler, HTTPServer
args = sys.argv[1:]
value = lambda flag: args[args.index(flag) + 1]
alias, port = value("--alias"), int(value("--port"))
key = open(value("--api-key-file")).read().strip()
class H(BaseHTTPRequestHandler):
    def reply(self, data):
        if self.headers.get("Authorization") != "Bearer " + key:
            self.send_response(401); self.end_headers(); return
        body = json.dumps(data).encode(); self.send_response(200)
        self.send_header("Content-Length", str(len(body))); self.end_headers(); self.wfile.write(body)
    def do_GET(self): self.reply({{"data": [{{"id": alias}}]}})
    def do_POST(self):
        self.rfile.read(int(self.headers.get("Content-Length", 0)))
        self.reply({{"choices": [{{"message": {{"content": json.dumps({{"action": "finish", "pid": __import__("os").getpid()}})}}}}]}})
    def log_message(self, *a): pass
HTTPServer(("127.0.0.1", port), H).serve_forever()
'''


class SharedServerTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        root = Path(self.tmp.name)
        self.exe = root / "llama-server"
        self.exe.write_text(FAKE_SERVER.format(python=sys.executable))
        self.exe.chmod(self.exe.stat().st_mode | stat.S_IEXEC)
        self.model = root / "model.gguf"
        self.model.write_bytes(b"x")
        self.patches = [patch.object(rm, "EXECUTABLE", self.exe), patch.object(rm, "MODEL", self.model)]
        for item in self.patches:
            item.start()
        rm.shutdown_servers()
        rm._SHARED.clear()

    def tearDown(self):
        rm.shutdown_servers()
        rm._SHARED.clear()
        for item in self.patches:
            item.stop()
        self.tmp.cleanup()

    def pid(self):
        with rm.local_model() as decide:
            return decide([{"role": "user", "content": "hi"}], {"type": "object"})["pid"]

    def test_server_is_reused_between_requests(self):
        first = self.pid()
        self.assertEqual(first, self.pid())

    def test_dead_server_is_restarted(self):
        first = self.pid()
        os.kill(first, 9)
        time.sleep(0.3)
        self.assertNotEqual(first, self.pid())

    def test_idle_server_is_stopped(self):
        with patch.object(rm, "IDLE_SECONDS", 0.5):
            rm._REAPER = None
            pid = self.pid()
            deadline = time.monotonic() + 5
            while time.monotonic() < deadline:
                entry = next(iter(rm._SHARED.values()))
                if entry.running is None:
                    break
                time.sleep(0.2)
            self.assertIsNone(entry.running)
            with self.assertRaises(ProcessLookupError):
                time.sleep(0.3)
                os.kill(pid, 0)
            self.assertNotEqual(pid, self.pid())

    def test_busy_server_is_not_reaped(self):
        with patch.object(rm, "IDLE_SECONDS", 0.5):
            rm._REAPER = None
            with rm.local_model() as decide:
                pid = decide([], {})["pid"]
                time.sleep(2)
                self.assertEqual(pid, decide([], {})["pid"])

    def test_shutdown_stops_everything(self):
        pid = self.pid()
        rm.shutdown_servers()
        time.sleep(0.2)
        with self.assertRaises(ProcessLookupError):
            os.kill(pid, 0)


if __name__ == "__main__":
    unittest.main()
