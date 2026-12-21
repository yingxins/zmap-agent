"""Run the local models on private loopback ports, kept warm between requests."""

import atexit
from contextlib import closing, contextmanager
from dataclasses import dataclass
from http.client import HTTPConnection, HTTPException
import json
import os
from pathlib import Path
import secrets
import socket
import subprocess
import threading
from tempfile import TemporaryDirectory
import time
from zmap_i18n import T


RUNTIME = Path(__file__).resolve().parent / ".react_runtime"
MODEL = RUNTIME / "Qwen3-4B-Q4_K_M.gguf"
EXECUTABLE = RUNTIME / "bin" / "llama-server"
# Two slots of 5120 tokens: the dispatcher's prompt (zmap_prompt) and the question reader's (zmap_parser) each keep
# their computed beginning instead of pushing each other out of a single slot.
CHAT_OPTIONS = ("--ctx-size", "10240", "--parallel", "2")


class LocalModelError(Exception):
    pass


def request_json(port, key, route, timeout, payload=None):
    with closing(HTTPConnection("127.0.0.1", port, timeout=timeout)) as connection:
        headers = {"Authorization": f"Bearer {key}", "Content-Type": "application/json"}
        body = json.dumps(payload, ensure_ascii=False).encode("utf-8") if payload is not None else None
        connection.request("POST" if body else "GET", route, body=body, headers=headers)
        response = connection.getresponse()
        content = response.read()            # embeddings of a batch of card texts are larger than 128 KB
        if response.status != 200:
            raise LocalModelError(T("本机模型接口返回 HTTP {0}。", response.status))
        return json.loads(content)


try:
    from zmap_config import CONFIG as _CONFIG
    IDLE_SECONDS = float(_CONFIG["model_idle_seconds"])
except (ImportError, KeyError, ValueError):
    IDLE_SECONDS = float(os.environ.get("ZMAP_MODEL_IDLE_SECONDS", "600"))
READY_SECONDS = 15
SHARED_READY_SECONDS = float(os.environ.get("ZMAP_MODEL_READY_SECONDS", "45"))
WATCHDOG = ('while kill -0 "$1" 2>/dev/null && kill -0 "$2" 2>/dev/null; do sleep 2; done; '
            'kill "$2" 2>/dev/null')


@dataclass
class _Running:
    process: subprocess.Popen
    watchdog: subprocess.Popen | None
    temporary: TemporaryDirectory
    port: int
    key: str
    alias: str


def _watch_parent(process):
    """Stop the model server if this Python process dies without cleaning up."""
    try:
        return subprocess.Popen(["/bin/sh", "-c", WATCHDOG, "zmap-model-watchdog", str(os.getpid()), str(process.pid)],
                                stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                                start_new_session=True)
    except OSError:
        return None


def _stop_server(running):
    process = running.process
    if process.poll() is None:
        process.terminate()
        try:
            process.wait(timeout=2)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()
    if running.watchdog is not None and running.watchdog.poll() is None:
        running.watchdog.terminate()
        try:
            running.watchdog.wait(timeout=2)
        except subprocess.TimeoutExpired:
            running.watchdog.kill()
    running.temporary.cleanup()


def _start_server(model_path, label, options, *, warmup=False, ready_seconds=READY_SECONDS):
    if not EXECUTABLE.is_file() or not model_path.is_file():
        raise LocalModelError(T("{0}的本机模型组件尚未就绪。", label))

    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as listener:
        listener.bind(("127.0.0.1", 0))
        port = listener.getsockname()[1]
    key = secrets.token_urlsafe(24)
    alias = "zmap-" + secrets.token_hex(8)
    temporary = TemporaryDirectory(prefix="zmap-model-")
    try:
        key_file = Path(temporary.name) / "key"
        key_file.write_text(key + "\n", encoding="ascii")
        command = [str(EXECUTABLE), "--model", str(model_path), "--alias", alias,
                   "--host", "127.0.0.1", "--port", str(port), "--api-key-file", str(key_file),
                   *(() if "--parallel" in options else ("--parallel", "1")), "--no-webui", "--no-agent", "--log-disable",
                   *(() if warmup else ("--no-warmup",)), *options]
        env = {name: value for name, value in os.environ.items()
               if not name.startswith(("LLAMA_ARG_", "LLAMA_API_KEY"))}
        try:
            process = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                       stderr=subprocess.DEVNULL, env=env)
        except OSError as exc:
            raise LocalModelError(T("{0}的本机推理程序无法启动。", label)) from exc
    except BaseException:
        temporary.cleanup()
        raise
    running = _Running(process, _watch_parent(process), temporary, port, key, alias)
    try:
        ready_by = time.monotonic() + ready_seconds
        while time.monotonic() < ready_by and process.poll() is None:
            try:
                models = request_json(port, key, "/v1/models", 1)
                if any(model.get("id") == alias for model in models.get("data", [])):
                    return running
            except (OSError, HTTPException, ValueError, LocalModelError):
                pass
            time.sleep(0.15)
        raise LocalModelError(T("{0}的本机模型未能就绪。", label))
    except BaseException:
        _stop_server(running)
        raise


@contextmanager
def model_server(model_path, *, label, options):
    """Start a private server for one block and stop it afterwards."""
    running = _start_server(model_path, label, options)
    try:
        yield running.port, running.key, running.alias
    finally:
        _stop_server(running)


class _Shared:
    def __init__(self):
        self.lock = threading.Lock()
        self.running = None
        self.leases = 0
        self.last_used = 0.0


_SHARED = {}
_SHARED_LOCK = threading.Lock()
_REAPER = None


def _reap_idle():
    while True:
        time.sleep(max(1.0, min(30.0, IDLE_SECONDS / 4)))
        now = time.monotonic()
        with _SHARED_LOCK:
            entries = list(_SHARED.values())
        for shared in entries:
            with shared.lock:
                if (shared.running is not None and shared.leases == 0
                        and now - shared.last_used >= IDLE_SECONDS):
                    _stop_server(shared.running)
                    shared.running = None


def _ensure_reaper():
    global _REAPER
    with _SHARED_LOCK:
        if IDLE_SECONDS > 0 and (_REAPER is None or not _REAPER.is_alive()):
            _REAPER = threading.Thread(target=_reap_idle, name="zmap-model-reaper", daemon=True)
            _REAPER.start()


@contextmanager
def shared_server(model_path, *, label, options):
    """Lease a long-lived server; it starts on first use and stops after IDLE_SECONDS unused."""
    name = (str(model_path), tuple(options))
    with _SHARED_LOCK:
        shared = _SHARED.setdefault(name, _Shared())
    with shared.lock:
        if shared.running is not None and shared.running.process.poll() is not None:
            _stop_server(shared.running)
            shared.running = None
        if shared.running is None:
            shared.running = _start_server(model_path, label, options, warmup=True,
                                           ready_seconds=SHARED_READY_SECONDS)
        shared.leases += 1
        running = shared.running
    _ensure_reaper()
    try:
        yield running.port, running.key, running.alias
    finally:
        with shared.lock:
            shared.leases -= 1
            shared.last_used = time.monotonic()
            if IDLE_SECONDS <= 0 and shared.leases == 0 and shared.running is not None:
                _stop_server(shared.running)
                shared.running = None


def shutdown_servers():
    with _SHARED_LOCK:
        entries = list(_SHARED.values())
    for shared in entries:
        with shared.lock:
            if shared.running is not None:
                _stop_server(shared.running)
                shared.running = None


atexit.register(shutdown_servers)


@contextmanager
def local_model():
    if os.environ.get("ZMAP_CHAT_GGUF"):        # llama-cpp-python in process (tests and tuning in the cloud)
        from zmap_parser import local_decide

        with local_decide() as decide:
            yield decide
        return
    with shared_server(MODEL, label="Plan B ", options=CHAT_OPTIONS) as (port, key, alias):
        deadline = time.monotonic() + 45

        def decide(messages, schema, max_tokens=280):
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise LocalModelError(T("Plan B 已达到本次查询的时间上限。"))
            # cache_prompt: reuse the computed beginning shared with the previous request (zmap_prompt's layout)
            payload = {"model": alias, "messages": messages, "temperature": 0, "cache_prompt": True,
                       "max_tokens": max_tokens, "chat_template_kwargs": {"enable_thinking": False},
                       "response_format": {"type": "json_schema", "schema": schema}}
            try:
                # a free answer (zmap_agent) is longer than an action: more time for it
                reply = request_json(port, key, "/v1/chat/completions", min(18 if max_tokens <= 300 else 40, remaining),
                                     payload)
                return json.loads(reply["choices"][0]["message"]["content"])
            except (OSError, HTTPException, ValueError, IndexError, KeyError, TypeError) as exc:
                raise LocalModelError(T("Plan B 的本机模型没有返回可用的动作。")) from exc

        yield decide


def warm_chat():
    with shared_server(MODEL, label="Plan B ", options=CHAT_OPTIONS):
        pass
    # Compute the shared beginning of the dispatcher's prompts once (zmap_prompt: identity, tools, task rules), so
    # the first question only pays for its own part.
    try:
        from zmap_agent import ROUTE_SCHEMA
        from zmap_prompt import system

        with local_model() as decide:
            decide([{"role": "system", "content": system()},
                    {"role": "user", "content": "Selected file: none.\n\nTask: ROUTE\n\nMessage: hello"}],
                   ROUTE_SCHEMA, max_tokens=8)
    except Exception:  # noqa: BLE001 — only a head start; the first question computes it otherwise
        pass
