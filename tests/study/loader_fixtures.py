"""In-memory London data loader fixtures for offline tests."""
from pathlib import Path

from src.data_acquisition.loaders.base import RunContext
from src.data_acquisition.loaders.http import Response, Session, SizeCapExceeded
from src.data_acquisition.loaders.registry import City

LONDON = City("london", "London", "GBR", (-0.5103, 51.2868, 0.334, 51.6919))


class FakeTransport:
    """Answers from a dict keyed by (method, url); records every call."""

    name = "fake"

    def __init__(self, routes: dict[tuple[str, str], Response | list[Response]]) -> None:
        self.routes = routes
        self.calls: list[tuple[str, str, dict[str, str]]] = []

    def fetch(self, method, url, headers, data, timeout, sink, max_bytes) -> Response:
        self.calls.append((method, url, dict(headers)))
        if url.endswith("/robots.txt"):
            route = self.routes.get(("GET", url), Response(404, {}, b""))
        else:
            route = self.routes[(method, url)]
        resp = route.pop(0) if isinstance(route, list) else route
        if isinstance(resp, BaseException):
            raise resp
        final = resp.final_url or url
        if max_bytes is not None and len(resp.body) > max_bytes and method != "HEAD":
            raise SizeCapExceeded("too big")
        if sink is not None and resp.status == 200 and method != "HEAD":
            sink.write(resp.body)
            return Response(resp.status, resp.headers, b"", final, len(resp.body))
        return Response(resp.status, resp.headers, resp.body, final, len(resp.body))


def ok(body: bytes | str, ctype: str = "application/octet-stream") -> Response:
    data = body.encode() if isinstance(body, str) else body
    return Response(200, {"content-type": ctype, "content-length": str(len(data))}, data)


def context(root: Path, routes: dict, cap_bytes: int = 200_000_000, **kw) -> tuple[RunContext, FakeTransport]:
    transport = FakeTransport(routes)
    session = Session(transport=transport, sleep=lambda s: None, cap_bytes=cap_bytes)
    return RunContext(session=session, city=LONDON, root=root, **kw), transport
