"""Provide IPv6-safe HTTP streaming, Git LFS resolution, ZIP range access, and remote SQLite B-tree readers.

Run a connectivity self-check from the repository root with:
    VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
      uv run --with requests python3 neuro/conjectures/03-cortical-connectome/bridge/http_sqlite_utils.py
"""

import bisect
import socket
import struct
import threading
import time
import zlib
from concurrent.futures import ThreadPoolExecutor

import requests
import urllib3.util.connection

_DNS_CACHE: dict[tuple, list] = {}
_DNS_LOCK = threading.Lock()
_ORIG_GETADDRINFO = socket.getaddrinfo


def _cached_getaddrinfo(*args):
    """Return cached DNS resolution entries across threads."""
    with _DNS_LOCK:
        if args in _DNS_CACHE:
            return _DNS_CACHE[args]
    resolved = _ORIG_GETADDRINFO(*args)
    with _DNS_LOCK:
        _DNS_CACHE[args] = resolved
    return resolved


def configure_network() -> str:
    """Return the active outbound socket mode after configuring DNS caching and IPv6 fallback."""
    socket.getaddrinfo = _cached_getaddrinfo
    probe = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    probe.settimeout(1.5)
    try:
        probe.connect(("52.218.224.1", 443))
        probe.close()
        return "IPv4+IPv6"
    except OSError:
        probe.close()
        urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET6
        return "IPv6-only"


def make_session(pool_size: int = 16) -> requests.Session:
    """Return a requests.Session configured with connection pooling and retry backoff."""
    session = requests.Session()
    adapter = requests.adapters.HTTPAdapter(
        pool_connections=pool_size,
        pool_maxsize=pool_size,
        max_retries=3,
    )
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    session.headers.update({"User-Agent": "OffPolicy-Track03-ConnectomeBridge/1.0"})
    return session


def fetch_bytes(
    session: requests.Session,
    url: str,
    byte_range: tuple[int, int] | None = None,
    identity_encoding: bool = False,
    timeout: int = 60,
) -> bytes:
    """Return raw bytes fetched from an HTTPS endpoint with retry backoff."""
    headers: dict[str, str] = {}
    if byte_range is not None:
        headers["Range"] = f"bytes={byte_range[0]}-{byte_range[1]}"
    if identity_encoding:
        headers["Accept-Encoding"] = "identity"
    for attempt in range(5):
        try:
            resp = session.get(url, headers=headers, timeout=timeout)
            resp.raise_for_status()
            return resp.content
        except requests.RequestException:
            if attempt == 4:
                raise
            time.sleep(1.2 * (attempt + 1))
    return b""


def resolve_github_lfs_urls(
    session: requests.Session,
    repo_slug: str,
    objects: list[tuple[str, str, int]],
) -> dict[str, tuple[str, dict[str, str]]]:
    """Return a mapping from logical name to presigned download URL and headers via Git LFS batch API."""
    batch_url = f"https://github.com/{repo_slug}.git/info/lfs/objects/batch"
    payload = {
        "operation": "download",
        "transfers": ["basic"],
        "objects": [{"oid": oid, "size": size} for _, oid, size in objects],
    }
    resp = session.post(
        batch_url,
        headers={
            "Accept": "application/vnd.git-lfs+json",
            "Content-Type": "application/vnd.git-lfs+json",
        },
        json=payload,
        timeout=30,
    )
    resp.raise_for_status()
    items = resp.json().get("objects", [])
    resolved: dict[str, tuple[str, dict[str, str]]] = {}
    for (name, _, _), item in zip(objects, items, strict=True):
        dl = item.get("actions", {}).get("download", {})
        resolved[name] = (dl["href"], dict(dl.get("header", {})))
    return resolved


def list_remote_zip_entries(
    session: requests.Session,
    url: str,
    total_size: int,
    tail_bytes: int = 262144,
) -> list[dict[str, int | str]]:
    """Return parsed Central Directory file entries from a remote ZIP archive over HTTP Range requests."""
    start = max(0, total_size - tail_bytes)
    tail = fetch_bytes(session, url, (start, total_size - 1), identity_encoding=True)
    eocd_pos = tail.rfind(b"PK\x05\x06")
    if eocd_pos < 0:
        raise ValueError(f"EOCD marker missing in trailing {tail_bytes} bytes of {url}")
    _, _, _, _, _, cd_size, cd_offset, _ = struct.unpack(
        "<4sHHHHIIH",
        tail[eocd_pos : eocd_pos + 22],
    )
    if cd_offset >= start and (cd_offset - start + cd_size) <= len(tail):
        cd_buf = tail[cd_offset - start : cd_offset - start + cd_size]
    else:
        cd_buf = fetch_bytes(
            session,
            url,
            (cd_offset, cd_offset + cd_size - 1),
            identity_encoding=True,
        )
    entries: list[dict[str, int | str]] = []
    pos = 0
    while pos + 46 <= len(cd_buf) and cd_buf[pos : pos + 4] == b"PK\x01\x02":
        (
            _,
            _,
            _,
            _,
            comp_method,
            _,
            _,
            _,
            comp_size,
            uncomp_size,
            fname_len,
            extra_len,
            comment_len,
            _,
            _,
            _,
            local_offset,
        ) = struct.unpack("<4sHHHHHHIIIHHHHHII", cd_buf[pos : pos + 46])
        filename = cd_buf[pos + 46 : pos + 46 + fname_len].decode("utf-8", "replace")
        if not filename.endswith("/"):
            entries.append(
                {
                    "filename": filename,
                    "comp_method": int(comp_method),
                    "comp_size": int(comp_size),
                    "uncomp_size": int(uncomp_size),
                    "local_offset": int(local_offset),
                }
            )
        pos += 46 + fname_len + extra_len + comment_len
    return entries


def extract_zip_entry_from_buffer(
    archive_bytes: bytes,
    entry: dict[str, int | str],
) -> bytes:
    """Return decompressed member bytes from an in-memory ZIP archive buffer."""
    off = int(entry["local_offset"])
    comp_size = int(entry["comp_size"])
    comp_method = int(entry["comp_method"])
    fname_len, extra_len = struct.unpack("<HH", archive_bytes[off + 26 : off + 30])
    data_start = off + 30 + fname_len + extra_len
    payload = archive_bytes[data_start : data_start + comp_size]
    if comp_method == 0:
        return payload
    if comp_method == 8:
        return zlib.decompress(payload, -zlib.MAX_WBITS)
    raise ValueError(f"Unsupported ZIP compression method: {comp_method}")


def read_varint(buf: bytes, pos: int) -> tuple[int, int]:
    """Return a decoded SQLite big-endian varint and the next byte position."""
    val = 0
    for idx in range(8):
        byte_val = buf[pos + idx]
        val = (val << 7) | (byte_val & 0x7F)
        if not (byte_val & 0x80):
            return val, pos + idx + 1
    val = (val << 8) | buf[pos + 8]
    return val, pos + 9


def decode_serial_value(serial_type: int, buf: bytes, pos: int) -> tuple[object, int]:
    """Return a decoded SQLite record field value and the next byte offset."""
    if serial_type == 0:
        return None, pos
    if serial_type == 1:
        return struct.unpack(">b", buf[pos : pos + 1])[0], pos + 1
    if serial_type == 2:
        return struct.unpack(">h", buf[pos : pos + 2])[0], pos + 2
    if serial_type == 3:
        return int.from_bytes(buf[pos : pos + 3], "big", signed=True), pos + 3
    if serial_type == 4:
        return struct.unpack(">i", buf[pos : pos + 4])[0], pos + 4
    if serial_type == 5:
        return int.from_bytes(buf[pos : pos + 6], "big", signed=True), pos + 6
    if serial_type == 6:
        return struct.unpack(">q", buf[pos : pos + 8])[0], pos + 8
    if serial_type == 7:
        return struct.unpack(">d", buf[pos : pos + 8])[0], pos + 8
    if serial_type == 8:
        return 0, pos
    if serial_type == 9:
        return 1, pos
    if serial_type >= 13 and (serial_type & 1) == 1:
        length = (serial_type - 13) >> 1
        return buf[pos : pos + length].decode("utf-8", "replace"), pos + length
    if serial_type >= 12 and (serial_type & 1) == 0:
        length = (serial_type - 12) >> 1
        return buf[pos : pos + length], pos + length
    return None, pos


def _sqlite_key_tuple(values: tuple | list) -> tuple:
    """Return a Python-comparable tuple matching SQLite storage-class sort order (NULL < NUMERIC < TEXT < BLOB)."""
    out = []
    for val in values:
        if val is None:
            out.append((0, 0))
        elif isinstance(val, int | float):
            out.append((1, val))
        elif isinstance(val, str):
            out.append((2, val))
        else:
            out.append((3, val))
    return tuple(out)


def _decode_record(
    buf: bytes, start_pos: int, max_cols: int | None = None
) -> list[object]:
    """Return decoded record values starting at a SQLite record header offset."""
    hlen, pos = read_varint(buf, start_pos)
    hend = start_pos + hlen
    serial_types: list[int] = []
    while pos < hend:
        st, pos = read_varint(buf, pos)
        serial_types.append(st)
    limit = len(serial_types) if max_cols is None else min(len(serial_types), max_cols)
    values: list[object] = []
    for idx in range(limit):
        val, pos = decode_serial_value(serial_types[idx], buf, pos)
        values.append(val)
    return values


class RemoteSQLiteBTree:
    """Query covering B-tree indexes of a remote SQLite database over coalesced HTTP Range requests."""

    def __init__(
        self,
        session: requests.Session,
        db_url: str,
        max_io_threads: int = 8,
        coalesce_gap_pages: int = 16,
    ) -> None:
        """Initialize the remote SQLite reader by reading page 1 and parsing sqlite_master."""
        self.session = session
        self.db_url = db_url
        self.max_io_threads = max_io_threads
        self.coalesce_gap_pages = coalesce_gap_pages
        first_chunk = fetch_bytes(session, db_url, (0, 65535), identity_encoding=True)
        raw_ps = int.from_bytes(first_chunk[16:18], "big")
        self.page_size = 65536 if raw_ps == 1 else raw_ps
        self.root_pages = self._parse_master(first_chunk[: self.page_size])

    def _parse_master(self, page1: bytes) -> dict[str, int]:
        """Return mapping from table or index name to 1-based root page number."""
        ptype = page1[100]
        ncells = struct.unpack(">H", page1[103:105])[0]
        roots: dict[str, int] = {}
        if ptype == 0x0D:
            for idx in range(ncells):
                coff = struct.unpack(">H", page1[108 + 2 * idx : 110 + 2 * idx])[0]
                _, pos = read_varint(page1, coff)
                _, pos = read_varint(page1, pos)
                vals = _decode_record(page1, pos, max_cols=4)
                if (
                    len(vals) >= 4
                    and isinstance(vals[1], str)
                    and isinstance(vals[3], int)
                ):
                    roots[vals[1]] = int(vals[3])
        return roots

    def fetch_pages(self, page_numbers: list[int]) -> dict[int, bytes]:
        """Return a mapping from 1-based page number to raw page bytes using coalesced HTTP Range GETs."""
        unique_pages = sorted(set(page_numbers))
        if not unique_pages:
            return {}
        runs: list[tuple[int, int]] = []
        run_start = unique_pages[0]
        run_end = unique_pages[0]
        for pno in unique_pages[1:]:
            if (pno - run_end) <= self.coalesce_gap_pages and (pno - run_start) < 256:
                run_end = pno
            else:
                runs.append((run_start, run_end))
                run_start = pno
                run_end = pno
        runs.append((run_start, run_end))

        ps = self.page_size

        def _get_run(bounds: tuple[int, int]) -> tuple[int, int, bytes]:
            a, b = bounds
            raw = fetch_bytes(
                self.session,
                self.db_url,
                ((a - 1) * ps, b * ps - 1),
                identity_encoding=True,
                timeout=60,
            )
            return a, b, raw

        wanted = set(unique_pages)
        out: dict[int, bytes] = {}
        if len(runs) == 1 or self.max_io_threads <= 1:
            results = [_get_run(r) for r in runs]
        else:
            with ThreadPoolExecutor(
                max_workers=min(self.max_io_threads, len(runs))
            ) as pool:
                results = list(pool.map(_get_run, runs))
        for a, b, raw in results:
            for pno in range(a, b + 1):
                if pno in wanted:
                    off = (pno - a) * ps
                    out[pno] = raw[off : off + ps]
        return out

    def parse_index_page(
        self,
        page_bytes: bytes,
        interior_cols: int | None = None,
        leaf_cols: int | None = None,
    ) -> tuple[int, list, int | None]:
        """Return `(page_type, parsed_cells, right_child)` for a SQLite B-tree index page."""
        ptype = page_bytes[0]
        ncells = struct.unpack(">H", page_bytes[3:5])[0]
        if ptype == 0x02:
            right_child = struct.unpack(">I", page_bytes[8:12])[0]
            cells: list[tuple[int, list[object]]] = []
            for idx in range(ncells):
                coff = struct.unpack(">H", page_bytes[12 + 2 * idx : 14 + 2 * idx])[0]
                left_child = struct.unpack(">I", page_bytes[coff : coff + 4])[0]
                _, pos = read_varint(page_bytes, coff + 4)
                vals = _decode_record(page_bytes, pos, max_cols=interior_cols)
                cells.append((left_child, vals))
            return ptype, cells, right_child
        if ptype == 0x0A:
            rows: list[list[object]] = []
            for idx in range(ncells):
                coff = struct.unpack(">H", page_bytes[8 + 2 * idx : 10 + 2 * idx])[0]
                _, pos = read_varint(page_bytes, coff)
                vals = _decode_record(page_bytes, pos, max_cols=leaf_cols)
                rows.append(vals)
            return ptype, rows, None
        raise ValueError(f"Unexpected SQLite index page type: {hex(ptype)}")

    def query_index_by_sorted_prefixes(
        self,
        index_name: str,
        sorted_prefixes: list[tuple],
        prefix_len: int,
        leaf_cols: int | None = None,
    ) -> list[list[object]]:
        """Return all index rows whose leading `prefix_len` columns match `sorted_prefixes`."""
        if not sorted_prefixes:
            return []
        prefix_set = set(sorted_prefixes)
        typed_prefixes = sorted(_sqlite_key_tuple(p) for p in prefix_set)
        root_pno = self.root_pages[index_name]

        def _overlaps(lo_key: tuple | None, hi_key: tuple | None) -> bool:
            idx = 0 if lo_key is None else bisect.bisect_left(typed_prefixes, lo_key)
            if idx >= len(typed_prefixes):
                return False
            if hi_key is None:
                return True
            return typed_prefixes[idx] <= hi_key

        frontier: list[tuple[int, tuple | None, tuple | None]] = [
            (root_pno, None, None)
        ]
        matched_rows: list[list[object]] = []
        while frontier:
            next_frontier: list[tuple[int, tuple | None, tuple | None]] = []
            for chunk_start in range(0, len(frontier), 1024):
                chunk = frontier[chunk_start : chunk_start + 1024]
                page_map = self.fetch_pages([item[0] for item in chunk])
                for pno, lo_bound, hi_bound in chunk:
                    pt, cells, rc = self.parse_index_page(
                        page_map[pno],
                        interior_cols=prefix_len,
                        leaf_cols=leaf_cols,
                    )
                    if pt == 0x0A:
                        for row in cells:
                            key_pref = tuple(row[:prefix_len])
                            if key_pref in prefix_set:
                                matched_rows.append(row)
                    else:
                        prev_k = lo_bound
                        for left_child, divider_vals in cells:
                            div_k = _sqlite_key_tuple(divider_vals[:prefix_len])
                            if _overlaps(prev_k, div_k):
                                next_frontier.append((left_child, prev_k, div_k))
                            prev_k = div_k
                        if rc is not None and _overlaps(prev_k, hi_bound):
                            next_frontier.append((rc, prev_k, hi_bound))
                del page_map
            frontier = next_frontier
        return matched_rows

    def query_index_by_sorted_intervals(
        self,
        index_name: str,
        sorted_intervals: list[tuple[tuple, tuple]],
        prefix_len: int,
        leaf_cols: int | None = None,
    ) -> list[list[object]]:
        """Return all index rows whose leading `prefix_len` columns fall inside disjoint `(lo, hi)` intervals."""
        if not sorted_intervals:
            return []
        typed_intervals = sorted(
            (_sqlite_key_tuple(lo), _sqlite_key_tuple(hi))
            for lo, hi in sorted_intervals
        )
        lo_keys = [iv[0] for iv in typed_intervals]
        root_pno = self.root_pages[index_name]

        def _overlaps_iv(lo_key: tuple | None, hi_key: tuple | None) -> bool:
            if lo_key is None:
                idx = 0
            else:
                idx = bisect.bisect_left(lo_keys, lo_key)
                if idx > 0 and typed_intervals[idx - 1][1] >= lo_key:
                    idx -= 1
            if idx >= len(typed_intervals):
                return False
            if hi_key is None:
                return True
            return lo_keys[idx] <= hi_key

        def _point_in_iv(key_t: tuple) -> bool:
            idx = bisect.bisect_right(lo_keys, key_t) - 1
            if idx < 0:
                return False
            lo_iv, hi_iv = typed_intervals[idx]
            return lo_iv <= key_t <= hi_iv

        frontier: list[tuple[int, tuple | None, tuple | None]] = [
            (root_pno, None, None)
        ]
        matched_rows: list[list[object]] = []
        while frontier:
            next_frontier: list[tuple[int, tuple | None, tuple | None]] = []
            for chunk_start in range(0, len(frontier), 1024):
                chunk = frontier[chunk_start : chunk_start + 1024]
                page_map = self.fetch_pages([item[0] for item in chunk])
                for pno, lo_bound, hi_bound in chunk:
                    pt, cells, rc = self.parse_index_page(
                        page_map[pno],
                        interior_cols=prefix_len,
                        leaf_cols=leaf_cols,
                    )
                    if pt == 0x0A:
                        for row in cells:
                            if _point_in_iv(_sqlite_key_tuple(row[:prefix_len])):
                                matched_rows.append(row)
                    else:
                        prev_k = lo_bound
                        for left_child, divider_vals in cells:
                            div_k = _sqlite_key_tuple(divider_vals[:prefix_len])
                            if _overlaps_iv(prev_k, div_k):
                                next_frontier.append((left_child, prev_k, div_k))
                            prev_k = div_k
                        if rc is not None and _overlaps_iv(prev_k, hi_bound):
                            next_frontier.append((rc, prev_k, hi_bound))
                del page_map
            frontier = next_frontier
        return matched_rows


if __name__ == "__main__":
    mode = configure_network()
    sess = make_session()
    head = sess.head(
        "https://storage.googleapis.com/h01-release/data/20210601/c3/tables/somas.csv",
        timeout=15,
    )
    print(
        f"Network mode: {mode} | H01 somas.csv HTTP {head.status_code} ({head.headers.get('Content-Length')} B)"
    )
