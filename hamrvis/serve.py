"""Serve the viewer and one bundle: / is hamrvis/viewer/, /bundle/ is the bundle directory.

By default the server binds to 127.0.0.1 (localhost only, as in a remote-ssh session where the
colleague reaches it via an SSH port forward); --host 0.0.0.0 binds all interfaces so it is reachable
at the machine's IP. There is no authentication: don't expose an untrusted address.

Every file answer carries an ETag and Cache-Control: no-cache, and If-None-Match is honoured with
a 304 without a body: a reloaded page or another client of the same server re-downloads only what
changed, not the whole bundle. Whole files and ranges are also read through a small in-RAM LRU, so
the repeated byte-range requests (the grain series) cost one read of the file."""
from collections import OrderedDict
import functools
import http.server
import io
import os
import re
import socket
import stat
import threading
import webbrowser

VIEWER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "viewer")


class _ReadCache:
    """Whole files in RAM, an LRU of at most max_bytes: an entry is served only while the file's size and
    mtime are unchanged, so a rebuilt bundle is never read stale. A range request slices an entry the cache
    already holds, so the repeated byte-range requests read the file once."""

    def __init__(self, max_bytes=96 * 2 ** 20, file_max=32 * 2 ** 20):
        self._max, self._file_max = max_bytes, file_max
        self._d, self._bytes = OrderedDict(), 0
        self._lock = threading.Lock()

    def get(self, path, st, a=0, n=None):
        with self._lock:
            e = self._d.get(path)
            if not e or e[0] != st.st_mtime_ns or e[1] != st.st_size:
                return None
            self._d.move_to_end(path)
            data = e[2]
            return data[a:] if n is None else data[a:a + n]

    def put(self, path, st, data):
        with self._lock:
            if len(data) > self._file_max:
                return
            old = self._d.pop(path, None)
            if old is not None:
                self._bytes -= len(old[2])
            self._d[path] = (st.st_mtime_ns, st.st_size, data)
            self._bytes += len(data)
            while self._bytes > self._max and self._d:
                self._bytes -= len(self._d.popitem(last=False)[1][2])


_cache = _ReadCache()


class Handler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *a, bundle, **k):
        self.bundle = bundle
        super().__init__(*a, directory=VIEWER, **k)

    def handle(self):
        try:
            super().handle()
        except (ConnectionResetError, BrokenPipeError):   # the browser dropped a download it no longer needs (tab switch, reload)
            pass

    def translate_path(self, path):
        path = path.split("?", 1)[0].split("#", 1)[0]
        if path.startswith("/bundle/"):
            rel = os.path.normpath(path[len("/bundle/"):]).lstrip(os.sep)
            full = os.path.abspath(os.path.join(self.bundle, rel))    # abspath: "C:/..." would replace the bundle on Windows
            if rel.startswith("..") or not full.startswith(self.bundle + os.sep):
                return os.path.join(self.bundle, "__outside__")       # 404, never leave the bundle
            return full
        return super().translate_path(path)

    @staticmethod
    def _etag(st):
        return 'W/"%d-%d"' % (st.st_size, st.st_mtime_ns)

    def _not_modified(self, st):
        etag = self._etag(st)
        return any(t.strip() in (etag, "*") for t in (self.headers.get("If-None-Match") or "").split(","))

    def send_head(self):
        """A plain file, the byte range the viewer asked for, or 304 when the client's copy is current:
        a reloaded page re-validates, and re-downloads only what changed, not the whole bundle."""
        path = self.translate_path(self.path)
        self.gz = False
        try:
            st = os.stat(path)
        except OSError:
            return super().send_head()                          # 404 (never outside the bundle)
        if not stat.S_ISREG(st.st_mode):
            return super().send_head()                          # directories and redirects, as before
        etag = self._etag(st)
        if self._not_modified(st):
            self.send_response(304)
            self.send_header("ETag", etag)
            self.end_headers()
            return None
        m = re.fullmatch(r"bytes=(\d+)-(\d+)", self.headers.get("Range", ""))
        if not m:
            data = _cache.get(path, st)
            if data is None:
                with open(path, "rb") as f:
                    data = f.read()
                _cache.put(path, st, data)
            # a whole .gz file goes out as gzip-encoded, so the browser unpacks it off the page's thread (the same bytes)
            self.gz = path.endswith(".gz")
            self.send_response(200)
            self.send_header("Content-Type", self.guess_type(path))
            self.send_header("ETag", etag)
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            return io.BytesIO(data)
        size = st.st_size
        a, b = int(m.group(1)), min(int(m.group(2)), size - 1)
        if a > b:
            self.send_error(416)
            return None
        data = _cache.get(path, st, a, b - a + 1)
        if data is None:
            with open(path, "rb") as f:
                f.seek(a)
                data = f.read(b - a + 1)
        self.send_response(206)
        self.send_header("Content-Type", "application/octet-stream")
        self.send_header("ETag", etag)
        self.send_header("Content-Range", f"bytes {a}-{b}/{size}")
        self.send_header("Content-Length", str(b - a + 1))
        self.end_headers()
        return io.BytesIO(data)

    def end_headers(self):
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Cache-Control", "no-cache")             # revalidate before use: a rebuilt bundle is served, an unchanged one is a 304
        if getattr(self, "gz", False):
            self.send_header("Content-Encoding", "gzip")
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
