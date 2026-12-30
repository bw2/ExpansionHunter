"""What the tests of the multi-sample tools share: running a tool, and a stand-in for Google Cloud Storage."""

import http.server
import json
import os
import re
import resource
import subprocess
import sys
import threading
import unittest
import urllib.parse

from e2e_support import RELEASE_BINARY

TOOLS_DIR = os.path.dirname(os.environ.get("EH_BINARY") or RELEASE_BINARY)
# With this limit, the tools merge at most two inputs at once, so more than two per thread go through temporary files
OPEN_FILE_LIMIT_FOR_TWO_INPUTS_PER_MERGE = 66


def find_tool(name):
    """Returns the path of a tool, which cargo builds into the same directory as ExpansionHunter.

    Raises:
        RuntimeError: if $EH_BINARY is set but the tool isn't next to it.
        unittest.SkipTest: if $EH_BINARY isn't set and there is no release build.
    """
    path = os.path.join(TOOLS_DIR, name)
    if os.access(path, os.X_OK):
        return path
    if os.environ.get("EH_BINARY"):
        raise RuntimeError(f"there is no {name} next to EH_BINARY={os.environ['EH_BINARY']}")
    raise unittest.SkipTest(f"no {path}; build it with `cargo build --release`")


def run_tool(name, args, gcs_server=None, open_file_limit=None):
    """Runs a tool and returns what it printed.

    Args:
        name (str): the tool.
        args (list): its arguments.
        gcs_server (FakeGcsServer): the server to read gs:// paths from.
        open_file_limit (int): the most files the tool may have open at once.

    Raises:
        SystemExit: if the tool reports a mistake on the command line (exit status 2). Its message is printed to stderr.
        ValueError: if it reports another error (exit status 1), with its message.
    """
    env = dict(os.environ)
    if gcs_server is not None:
        env["STORAGE_EMULATOR_HOST"] = gcs_server.url
    set_limit = None
    if open_file_limit is not None:
        def set_limit():
            resource.setrlimit(resource.RLIMIT_NOFILE, (open_file_limit, open_file_limit))
    result = subprocess.run([find_tool(name)] + [str(arg) for arg in args], capture_output=True, text=True, env=env,
                            preexec_fn=set_limit)
    if result.returncode == 2:
        print(result.stderr, file=sys.stderr, end="")
        raise SystemExit(2)
    if result.returncode != 0:
        raise ValueError(f"exit status {result.returncode}: {result.stderr}")
    return result.stdout


class FakeGcsServer:
    """Serves local files as gs://<bucket>/<name> files, through the parts of Google Cloud Storage's JSON API that the
    tools use. The first request for each file's contents fails with status 503, as real ones sometimes do.

    Args:
        local_path_by_gcs_path (dict): the files.
        first_byte_held_back (int): requests for this byte of a file or later ones get no answer.

    Attributes:
        url (str): the server's address.
        ranges_by_path (dict): the byte ranges requested of each gs:// path, as (first byte, last byte).
        is_holding_back (threading.Event): set once a request has got no answer because of first_byte_held_back.
    """

    def __init__(self, local_path_by_gcs_path, first_byte_held_back=None):
        self.ranges_by_path = {gcs_path: [] for gcs_path in local_path_by_gcs_path}
        self.is_holding_back = is_holding_back = threading.Event()
        self.is_closing = is_closing = threading.Event()
        failed_paths = set()
        ranges_by_path = self.ranges_by_path

        class Handler(http.server.BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.1"

            def do_GET(self):
                url = urllib.parse.urlsplit(self.path)
                bucket, name = re.fullmatch(r"(?:/download)?/storage/v1/b/([^/]+)/o/([^/]+)", url.path).groups()
                gcs_path = f"gs://{bucket}/{urllib.parse.unquote(name)}"
                if gcs_path not in local_path_by_gcs_path:
                    self.answer(404, b"{}")
                elif not url.path.startswith("/download"):
                    size = os.path.getsize(local_path_by_gcs_path[gcs_path])
                    self.answer(200, json.dumps({"size": str(size)}).encode())
                elif gcs_path not in failed_paths:
                    failed_paths.add(gcs_path)
                    self.answer(503, b"try again")
                else:
                    first, last = map(int, re.fullmatch(r"bytes=(\d+)-(\d+)", self.headers["Range"]).groups())
                    ranges_by_path[gcs_path].append((first, last))
                    if first_byte_held_back is not None and first >= first_byte_held_back:
                        is_holding_back.set()
                        is_closing.wait()
                        self.close_connection = True
                        return
                    with open(local_path_by_gcs_path[gcs_path], "rb") as f:
                        f.seek(first)
                        self.answer(206, f.read(last + 1 - first))

            def answer(self, status, body):
                self.send_response(status)
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)

            def log_message(self, *args):
                pass

        class Server(http.server.ThreadingHTTPServer):
            # The tools read the headers of many files at the same time
            request_queue_size = 128

        self.server = Server(("127.0.0.1", 0), Handler)
        self.url = f"http://127.0.0.1:{self.server.server_port}"

    def __enter__(self):
        threading.Thread(target=self.server.serve_forever, daemon=True).start()
        return self

    def __exit__(self, *exception_info):
        self.is_closing.set()
        self.server.shutdown()
        self.server.server_close()
