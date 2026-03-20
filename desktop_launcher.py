"""
InferMix desktop launcher.

This entry point provides a lightweight desktop shell that starts the bundled
Flask/Socket.IO server, opens the local web UI, and shuts the server down when
the desktop window closes.
"""
from __future__ import annotations

import argparse
import atexit
import contextlib
import os
import signal
import socket
import subprocess
import sys
import time
import urllib.request
import webbrowser
from pathlib import Path


APP_NAME = "InferMix"
DEFAULT_HOST = "127.0.0.1"
DEFAULT_PORT = 5002
PORT_SCAN_LIMIT = 25
SERVER_READY_TIMEOUT = 60.0


def project_root() -> Path:
    if getattr(sys, "frozen", False) and getattr(sys, "_MEIPASS", None):
        return Path(sys._MEIPASS)
    return Path(__file__).resolve().parent


def log_path() -> Path:
    base = Path.home() / ".infermix"
    base.mkdir(parents=True, exist_ok=True)
    return base / "infermix-desktop.log"


def health_url(host: str, port: int) -> str:
    return f"http://{host}:{port}/api/health"


def app_url(host: str, port: int) -> str:
    return f"http://{host}:{port}"


def find_free_port(host: str = DEFAULT_HOST, start: int = DEFAULT_PORT, attempts: int = PORT_SCAN_LIMIT) -> int:
    for port in range(start, start + attempts):
        with contextlib.closing(socket.socket(socket.AF_INET, socket.SOCK_STREAM)) as sock:
            sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            try:
                sock.bind((host, port))
            except OSError:
                continue
            return port
    raise RuntimeError(f"Could not find a free port in the range {start}-{start + attempts - 1}.")


def build_server_command(host: str, port: int) -> list[str]:
    if getattr(sys, "frozen", False):
        return [sys.executable, "--server", "--host", host, "--port", str(port)]
    return [sys.executable, str(Path(__file__).resolve()), "--server", "--host", host, "--port", str(port)]


def wait_for_server(url: str, timeout: float = SERVER_READY_TIMEOUT) -> bool:
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        try:
            with urllib.request.urlopen(url, timeout=2.5) as response:
                if response.status == 200:
                    return True
        except Exception:
            time.sleep(0.5)
    return False


def stop_server_process(process: subprocess.Popen | None) -> None:
    if process is None or process.poll() is not None:
        log_file = getattr(process, "_infermix_log_file", None) if process is not None else None
        if log_file is not None and not log_file.closed:
            with contextlib.suppress(Exception):
                log_file.close()
        return

    with contextlib.suppress(Exception):
        process.terminate()
    try:
        process.wait(timeout=8)
        return
    except subprocess.TimeoutExpired:
        pass

    with contextlib.suppress(Exception):
        process.kill()
    with contextlib.suppress(Exception):
        process.wait(timeout=5)

    log_file = getattr(process, "_infermix_log_file", None)
    if log_file is not None and not log_file.closed:
        with contextlib.suppress(Exception):
            log_file.close()


def launch_server_process(host: str, port: int) -> subprocess.Popen:
    env = os.environ.copy()
    env["HOST"] = host
    env["PORT"] = str(port)
    env["FLASK_DEBUG"] = "0"
    env.setdefault("EVENTLET_NO_GREENDNS", "yes")
    env.setdefault("PYTHONUTF8", "1")

    log_file = open(log_path(), "a", encoding="utf-8")
    command = build_server_command(host, port)
    creationflags = 0
    if sys.platform == "win32":
        creationflags = getattr(subprocess, "CREATE_NO_WINDOW", 0)

    process = subprocess.Popen(
        command,
        cwd=str(project_root()),
        env=env,
        stdout=log_file,
        stderr=subprocess.STDOUT,
        creationflags=creationflags,
    )
    setattr(process, "_infermix_log_file", log_file)
    return process


def run_server(host: str, port: int) -> int:
    os.environ["HOST"] = host
    os.environ["PORT"] = str(port)
    os.environ["FLASK_DEBUG"] = "0"
    os.environ.setdefault("EVENTLET_NO_GREENDNS", "yes")

    from app.server import app, socketio

    socketio.run(app, host=host, port=port, debug=False)
    return 0


def run_headless(host: str, port: int, open_browser: bool = True) -> int:
    process = launch_server_process(host, port)
    atexit.register(stop_server_process, process)

    if not wait_for_server(health_url(host, port)):
        stop_server_process(process)
        raise RuntimeError(f"{APP_NAME} server did not become ready on {app_url(host, port)}.")

    if open_browser:
        webbrowser.open(app_url(host, port), new=1, autoraise=True)

    return process.wait()


def run_desktop_shell(host: str, port: int, open_browser: bool = True) -> int:
    try:
        import tkinter as tk
        from tkinter import messagebox, ttk
    except Exception:
        return run_headless(host, port, open_browser=open_browser)

    process = launch_server_process(host, port)
    atexit.register(stop_server_process, process)

    url = app_url(host, port)
    health = health_url(host, port)
    browser_opened = False

    root = tk.Tk()
    root.title(APP_NAME)
    root.geometry("520x240")
    root.minsize(500, 220)

    frame = ttk.Frame(root, padding=18)
    frame.pack(fill="both", expand=True)

    ttk.Label(frame, text=APP_NAME, font=("TkDefaultFont", 18, "bold")).pack(anchor="w")
    ttk.Label(
        frame,
        text="Desktop launcher for the local forensic DNA mixture analysis server.",
        wraplength=460,
    ).pack(anchor="w", pady=(4, 12))

    url_var = tk.StringVar(value=url)
    status_var = tk.StringVar(value="Starting local server...")
    detail_var = tk.StringVar(value="Waiting for the health check endpoint to respond.")

    ttk.Label(frame, textvariable=url_var, foreground="#2E86AB").pack(anchor="w")
    ttk.Label(frame, textvariable=status_var).pack(anchor="w", pady=(10, 2))
    ttk.Label(frame, textvariable=detail_var, wraplength=460).pack(anchor="w")

    button_row = ttk.Frame(frame)
    button_row.pack(anchor="w", pady=(18, 0))

    open_button = ttk.Button(button_row, text="Open InferMix", command=lambda: webbrowser.open(url, new=1, autoraise=True))
    open_button.pack(side="left")
    open_button.state(["disabled"])

    def copy_url() -> None:
        root.clipboard_clear()
        root.clipboard_append(url)
        status_var.set("App URL copied to clipboard.")
        detail_var.set(url)

    ttk.Button(button_row, text="Copy URL", command=copy_url).pack(side="left", padx=(8, 0))

    def open_log() -> None:
        webbrowser.open(log_path().as_uri(), new=1, autoraise=True)

    ttk.Button(button_row, text="Open Log", command=open_log).pack(side="left", padx=(8, 0))

    def close_app() -> None:
        stop_server_process(process)
        root.destroy()

    ttk.Button(button_row, text="Quit", command=close_app).pack(side="left", padx=(8, 0))

    def poll_server() -> None:
        nonlocal browser_opened

        if process.poll() is not None:
            status_var.set("Server exited unexpectedly.")
            detail_var.set(f"See the log for details: {log_path()}")
            open_button.state(["disabled"])
            return

        if wait_for_server(health, timeout=0.2):
            status_var.set("InferMix is running.")
            detail_var.set(f"Open the app in your browser at {url}")
            open_button.state(["!disabled"])
            if open_browser and not browser_opened:
                browser_opened = True
                webbrowser.open(url, new=1, autoraise=True)
            root.after(1500, poll_server)
            return

        root.after(500, poll_server)

    root.protocol("WM_DELETE_WINDOW", close_app)
    root.after(300, poll_server)
    root.mainloop()
    return 0


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="InferMix desktop launcher")
    parser.add_argument("--server", action="store_true", help="Run only the local Flask/Socket.IO server.")
    parser.add_argument("--host", default=DEFAULT_HOST, help="Host interface for the local server.")
    parser.add_argument("--port", type=int, default=DEFAULT_PORT, help="Port for the local server.")
    parser.add_argument("--no-browser", action="store_true", help="Do not automatically open the browser.")
    parser.add_argument("--headless", action="store_true", help="Run without the desktop shell window.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    host = str(args.host or DEFAULT_HOST)
    port = int(args.port or DEFAULT_PORT)

    if args.server:
        return run_server(host, port)

    port = find_free_port(host=host, start=port)
    if args.headless:
        return run_headless(host, port, open_browser=not args.no_browser)
    return run_desktop_shell(host, port, open_browser=not args.no_browser)


if __name__ == "__main__":
    raise SystemExit(main())
