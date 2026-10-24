"""Authenticated loopback workbench with bounded asynchronous computation.

One scientific worker serializes database access. HTTP remains responsive while
an alignment runs; at most eight queued/running/results-awaiting-poll jobs exist.
"""
from concurrent.futures import ThreadPoolExecutor
import hmac
from http.server import BaseHTTPRequestHandler, HTTPServer
import json
from pathlib import Path
import secrets
import time
from urllib.parse import urlsplit

from ._assembly.gfa import DomainError

MAX_BODY = 4 * 1024 * 1024


def make_server(project, token, port=0):
    assets = Path(__file__).with_name('investigation_web')
    worker = ThreadPoolExecutor(max_workers=1, thread_name_prefix='chromosort-evidence')
    jobs = {}

    def compute(operation, arguments):
        try:
            return {'ok': True, 'result': project.call(operation, arguments)}
        except DomainError as exc:
            return {'ok': False, 'error': {'code': exc.code, 'message': exc.message,
                                          'details': getattr(exc, 'details', {})}}
        except (ValueError, TypeError, KeyError, OSError) as exc:
            return {'ok': False, 'error': {'code': 'invalid_argument', 'message': str(exc)}}
        except Exception:
            return {'ok': False, 'error': {'code': 'internal_error', 'message': 'Evidence operation failed'}}

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt, *args):
            pass

        def setup(self):
            super().setup()
            self.connection.settimeout(5)

        def send(self, status, payload, mime='application/json'):
            body = payload if isinstance(payload, bytes) else json.dumps(payload).encode()
            self.send_response(status)
            self.send_header('Content-Type', mime)
            self.send_header('Content-Length', str(len(body)))
            self.send_header('Cache-Control', 'no-store')
            self.send_header('Referrer-Policy', 'no-referrer')
            self.send_header('X-Content-Type-Options', 'nosniff')
            self.send_header('Content-Security-Policy', "default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; connect-src 'self'; object-src 'none'; base-uri 'none'; frame-ancestors 'none'")
            self.end_headers()
            self.wfile.write(body)

        def error(self, status, code, message):
            self.send(status, {'ok': False, 'error': {'code': code, 'message': message}})

        def allowed(self, authenticated=False):
            host = '127.0.0.1:%d' % self.server.server_port
            if self.headers.get('Host') != host or self.headers.get('Origin', 'http://' + host) != 'http://' + host:
                self.error(403, 'not_authorized', 'Only the launched loopback origin is allowed')
                return False
            if authenticated and not hmac.compare_digest(self.headers.get('Authorization', '').encode(), ('Bearer ' + token).encode()):
                self.error(401, 'not_authorized', 'Open the URL printed by chromo investigate serve')
                return False
            return True

        def do_GET(self):
            path = urlsplit(self.path).path
            if not self.allowed(path.startswith('/api/')):
                return
            if path.startswith('/api/jobs/'):
                identifier = path.removeprefix('/api/jobs/')
                item = jobs.get(identifier)
                if item is None:
                    self.error(404, 'not_found', 'Job expired or does not exist')
                elif not item[0].done():
                    self.send(200, {'ok': True, 'pending': True})
                else:
                    self.send(200, item[0].result())
                    del jobs[identifier]
                return
            names = {'/': ('index.html', 'text/html'), '/index.html': ('index.html', 'text/html'),
                     '/app.js': ('app.js', 'text/javascript'), '/style.css': ('style.css', 'text/css')}
            if path not in names:
                self.error(404, 'not_found', 'Unknown workbench asset')
                return
            name, mime = names[path]
            self.send(200, (assets / name).read_bytes(), mime)

        def do_POST(self):
            if not self.allowed(True):
                return
            if self.path != '/api/call':
                self.error(404, 'not_found', 'Unknown endpoint')
                return
            if self.headers.get_content_type() != 'application/json' or self.headers.get('Transfer-Encoding'):
                self.error(415, 'invalid_request', 'Use application/json and Content-Length')
                return
            try:
                size = int(self.headers.get('Content-Length', '0'))
                if not 0 < size <= MAX_BODY:
                    self.error(413, 'limit_exceeded', 'Request exceeds 4 MiB')
                    return
                request = json.loads(self.rfile.read(size))
                if not isinstance(request, dict) or set(request) != {'operation', 'arguments'}:
                    raise ValueError('Expected operation and arguments')
            except (ValueError, UnicodeError):
                self.error(400, 'invalid_request', 'Invalid JSON request')
                return
            now = time.monotonic()
            for identifier, (future, created) in list(jobs.items()):
                if future.done() and now - created > 300:
                    del jobs[identifier]
            if len(jobs) >= 8:
                self.error(429, 'busy', 'Eight evidence requests are pending; wait for completion')
                return
            identifier = secrets.token_urlsafe(24)
            jobs[identifier] = (worker.submit(compute, request['operation'], request['arguments']), now)
            self.send(202, {'ok': True, 'job_id': identifier})

    class Server(HTTPServer):
        def server_close(self):
            super().server_close()
            worker.shutdown(wait=True, cancel_futures=True)

    return Server(('127.0.0.1', port), Handler)
