"""Serve the viewer and one bundle: / is hamrvis/viewer/, /bundle/ is the bundle directory.

By default the server binds to 127.0.0.1 (localhost only, as in a remote-ssh session where the
colleague reaches it via an SSH port forward); --host 0.0.0.0 binds all interfaces so it is reachable
at the machine's IP. There is no authentication: don't expose an untrusted address."""
import functools
import http.server
import io
import os
import re
import socket
import threading
import webbrowser

VIEWER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "viewer")


class Handler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *a, bundle, **k):
        self.bundle = bundle
        super().__init__(*a, directory=VIEWER, **k)

    def translate_path(self, path):
        path = path.split("?", 1)[0].split("#", 1)[0]
        if path.startswith("/bundle/"):
            rel = os.path.normpath(path[len("/bundle/"):]).lstrip(os.sep)
            full = os.path.abspath(os.path.join(self.bundle, rel))    # abspath: "C:/..." would replace the bundle on Windows
            if rel.startswith("..") or not full.startswith(self.bundle + os.sep):
                return os.path.join(self.bundle, "__outside__")       # 404, never leave the bundle
            return full
        return super().translate_path(path)

    def send_head(self):
        """A plain file, or the byte range the viewer asked for: long grain series are read in blocks."""
        m = re.fullmatch(r"bytes=(\d+)-(\d+)", self.headers.get("Range", ""))
        path = self.translate_path(self.path)
        if not m or not os.path.isfile(path):
            return super().send_head()
        size = os.path.getsize(path)
        a, b = int(m.group(1)), min(int(m.group(2)), size - 1)
        if a > b:
            self.send_error(416)
            return None
        with open(path, "rb") as f:
            f.seek(a)
            data = f.read(b - a + 1)
        self.send_response(206)
        self.send_header("Content-Type", "application/octet-stream")
        self.send_header("Content-Range", f"bytes {a}-{b}/{size}")
        self.send_header("Content-Length", str(b - a + 1))
        self.end_headers()
        return io.BytesIO(data)

    def end_headers(self):
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Cache-Control", "no-store")                 # a rebuilt bundle shows on reload
        super().end_headers()

    def log_message(self, fmt, *args):
        if args and str(args[1])[0] in "45":                           # only report failed requests
            super().log_message(fmt, *args)


def _machine_ip():
    """A reachable IP a colleague can type: the address of the machine's default-route interface."""
    for family, target in ((socket.AF_INET, ("8.8.8.8", 119)),
                           (socket.AF_INET6, ("2001:4860:4860::8888", 119))):
        try:
            with socket.socket(family, socket.SOCK_DGRAM) as s:
                s.connect(target)    # sends no data; just reveals the default-route interface
                return s.getsockname()[0]
        except OSError:
            pass
    return None


def serve(bundle, port=8737, browser=True, host="127.0.0.1"):
    bundle = os.path.abspath(bundle)
    if not os.path.exists(os.path.join(bundle, "manifest.json")):
        raise SystemExit(f"{bundle} has no manifest.json: make it with 'python3 -m hamrvis reduce'")
    try:
        srv = http.server.ThreadingHTTPServer((host, port), functools.partial(Handler, bundle=bundle))
    except OSError as err:
        raise SystemExit(f"cannot serve on {host}:{port} ({err.strerror}): another viewer or program is using it; "
                         f"stop it or choose another port with -p") from None
    url = f"http://{host}:{port}/"
    note = ""
    if host in ("0.0.0.0", "::"):
        ip = _machine_ip()
        url = f"http://{ip}:{port}/" if ip else f"http://<this machine's IP>:{port}/"
        if ip:
            note = " (bound to all interfaces; reachable by anyone who can reach this machine)"
        else:
            note = " — could not auto-detect the IP: find it with 'ifconfig'"
    print(f"Viewing {bundle}\nOpen {url}  (Ctrl+C to stop)" + note, flush=True)
    if browser and not url.startswith("http://<"):
        threading.Timer(0.5, webbrowser.open, (url,)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
