"""Datacache downloads with immutable snapshot receipts (Linux and macOS).

Files live in the OpenVax shared cache, the same layout vaxrank and other
OpenVax tools use, so identical bytes are stored once:

    <root>/objects/sha256/<sha256><original suffixes>   shared content
    <root>/osteosarc/...                                 osteosarc's own records

<root> is OSTEOSARC_CACHE (an isolated cache), else OPENVAX_DATA_CACHE, else
the platform cache directory for "openvax": datacache.get_cache_root decides.
"""

from __future__ import annotations

import fcntl
import hashlib
import json
import math
import os
import random
import secrets
import shutil
import stat
import tempfile
import time
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from pathlib import Path
from typing import Any
from urllib.parse import unquote, urlsplit

import datacache
import requests

from .errors import IntegrityError, OfflineError, OsteosarcError

#: Tries at an identity check (an HTTP HEAD) that meets a passing failure (_transient).
ATTEMPTS = 5

#: Shared prefixes for temporary staging files and directories left behind by killed runs (#119).
STAGING_PREFIXES = (
    ".reads-",
    ".header-",
    ".object-",
    ".json-",
    ".recovery-",
    ".osteosarc-",
    ".export-",
    ".bundle-",
    ".cohort-",
    ".compact-",
    ".names-",
    ".own-",
)

#: Default age threshold (days) for pruning unused derived read subsets, matching saved.UNUSED_DAYS.
DERIVED_UNUSED_DAYS = 30

#: Interrupted staging files/directories older than this (seconds) are safe to sweep.
STAGING_LEFTOVER_SECONDS = 24 * 3600


def is_offline_env():
    """Return True when OPENVAX_OFFLINE or DATACACHE_OFFLINE requests offline mode."""
    fn = getattr(datacache, "is_offline", None)
    if callable(fn):
        return bool(fn())
    for key in ("OPENVAX_OFFLINE", "DATACACHE_OFFLINE"):
        val = os.environ.get(key, "").strip().lower()
        if val in ("1", "true", "yes", "on"):
            return True
    return False


def offline_env_source():
    """Return a human-readable env-var label if offline mode is active via env, else None."""
    fn = getattr(datacache, "offline_source", None)
    if callable(fn):
        return fn()
    for key in ("OPENVAX_OFFLINE", "DATACACHE_OFFLINE"):
        val = os.environ.get(key, "").strip().lower()
        if val in ("1", "true", "yes", "on"):
            return f"{key}={os.environ.get(key, '').strip()}"
    return None


def _entry_size_bytes(path):
    """Total regular-file bytes under path without following symlinks (read-only)."""
    target = Path(path)
    try:
        st = os.lstat(target)
    except OSError:
        return 0
    if stat.S_ISLNK(st.st_mode):
        return 0
    if stat.S_ISREG(st.st_mode):
        return st.st_size
    if not stat.S_ISDIR(st.st_mode):
        return 0
    total = 0
    for dirpath, _dirnames, filenames in os.walk(target, followlinks=False):
        for name in filenames:
            try:
                fst = os.lstat(os.path.join(dirpath, name))
            except OSError:
                continue
            if stat.S_ISREG(fst.st_mode):
                total += fst.st_size
    return total


def _is_staging_name(name):
    return any(name.startswith(prefix) for prefix in STAGING_PREFIXES)


def sweep_staging_leftovers(folder, *, older_than_seconds=STAGING_LEFTOVER_SECONDS, dry_run=False, now=None):
    """Find (and unless dry_run, remove) interrupted staging files/dirs under folder."""
    root = Path(folder)
    if not root.is_dir():
        return []
    cutoff = (time.time() if now is None else now) - older_than_seconds
    found = []
    try:
        entries = sorted(root.iterdir(), key=lambda p: p.name)
    except OSError:
        return []
    for entry in entries:
        if not _is_staging_name(entry.name):
            continue
        try:
            st = os.lstat(entry)
        except OSError:
            continue
        if stat.S_ISLNK(st.st_mode):
            continue
        if older_than_seconds > 0 and st.st_mtime >= cutoff:
            continue
        size = _entry_size_bytes(entry)
        record = {
            "name": entry.name,
            "path": str(entry),
            "kind": "leftover",
            "mtime": st.st_mtime,
            "size_bytes": size,
        }
        if not dry_run:
            try:
                if stat.S_ISDIR(st.st_mode):
                    shutil.rmtree(entry)
                else:
                    entry.unlink()
            except OSError:
                continue
        found.append(record)
    return found


def prune_derived(
    workspace,
    *,
    days=DERIVED_UNUSED_DAYS,
    max_bytes=None,
    leftover_seconds=STAGING_LEFTOVER_SECONDS,
    dry_run=True,
    now=None,
):
    """Plan or apply eviction for derived/ read subsets and interrupted staging leftovers (#119).

    Defaults to ``dry_run=True`` so callers inspect candidates before deleting.
    """
    if days is not None and (isinstance(days, bool) or days < 0):
        raise ValueError("days must be a nonnegative number or None")
    if max_bytes is not None and (isinstance(max_bytes, bool) or max_bytes < 0):
        raise ValueError("max_bytes must be a nonnegative integer or None")
    ws = Path(workspace)
    derived = ws / "derived"
    ts = time.time() if now is None else now

    leftovers = sweep_staging_leftovers(
        derived, older_than_seconds=leftover_seconds, dry_run=True, now=ts,
    )
    entries: list[dict[str, Any]] = []
    if derived.is_dir():
        try:
            children = sorted(derived.iterdir(), key=lambda p: p.name)
        except OSError:
            children = []
        for child in children:
            if child.name.startswith("."):
                continue
            try:
                st = os.lstat(child)
            except OSError:
                continue
            if stat.S_ISLNK(st.st_mode):
                continue
            if stat.S_ISDIR(st.st_mode) or child.name.endswith(".over-limit.json"):
                entries.append({
                    "name": child.name,
                    "path": str(child),
                    "kind": "derived",
                    "mtime": st.st_mtime,
                    "size_bytes": _entry_size_bytes(child),
                })

    age_cutoff = None if days is None else ts - days * 86400
    selected = []
    kept = []
    for entry in entries:
        if age_cutoff is not None and entry["mtime"] <= age_cutoff:
            selected.append(entry)
        else:
            kept.append(entry)

    if max_bytes is not None:
        # Evict oldest kept entries first until remaining derived bytes fit within max_bytes.
        kept.sort(key=lambda e: (e["mtime"], e["name"]))
        total_kept = sum(e["size_bytes"] for e in kept)
        still_kept = []
        for entry in kept:
            if total_kept > max_bytes:
                selected.append(entry)
                total_kept -= entry["size_bytes"]
            else:
                still_kept.append(entry)
        kept = still_kept

    candidates = leftovers + sorted(selected, key=lambda e: (e["mtime"], e["name"]))
    reclaimable_bytes = sum(c["size_bytes"] for c in candidates)
    deleted = []
    if not dry_run:
        for item in candidates:
            target = Path(item["path"])
            try:
                st = os.lstat(target)
                if stat.S_ISLNK(st.st_mode):
                    continue
                if stat.S_ISDIR(st.st_mode):
                    shutil.rmtree(target)
                else:
                    target.unlink()
                deleted.append(item)
            except OSError:
                continue

    return {
        "workspace": str(ws),
        "derived_dir": str(derived),
        "dry_run": bool(dry_run),
        "days": days,
        "max_bytes": max_bytes,
        "kept_count": len(kept),
        "kept_bytes": sum(e["size_bytes"] for e in kept),
        "candidates": candidates,
        "deleted": deleted,
        "reclaimable_bytes": reclaimable_bytes,
        "freed_bytes": sum(d["size_bytes"] for d in deleted),
    }


def _check_inventory_time(modified, last_modified, *, source):
    """Compare available inventory/HTTP dates and explicitly identify missing evidence."""
    if type(modified) not in (int, float):
        return "inventory_timestamp_unavailable"
    try:
        finite = math.isfinite(modified)
    except OverflowError:
        finite = False
    if not finite:
        raise IntegrityError(f"Invalid inventory modification timestamp for {source}: {modified!r}")
    if not last_modified:
        return "last_modified_unavailable"
    try:
        served = parsedate_to_datetime(last_modified)
        # HTTP's obsolete asctime format has no timezone, but still means UTC.
        if served.tzinfo is None:
            served = served.replace(tzinfo=timezone.utc)
        served = served.timestamp()
    except (TypeError, ValueError, OverflowError, AttributeError) as error:
        raise IntegrityError(f"Invalid Last-Modified date for {source}: {last_modified!r}") from error
    if abs(served - modified) > 1:
        raise IntegrityError(
            f"{source} was modified at {last_modified}, not at the time this snapshot's "
            f"inventory lists ({modified}); create a new snapshot to use the current object")
    return "matched"


def _transient(error):
    """Whether a request may succeed if tried again: a server error or too many
    requests (500, 502, 503, 504, 429), or a dropped connection. Not a refusal
    (other 4xx), a timeout (callers bound their time with it), or a TLS or proxy
    error, which trying again doesn't fix."""
    if isinstance(error, requests.HTTPError):
        return error.response is not None and error.response.status_code in (429, 500, 502, 503, 504)
    return isinstance(error, requests.ConnectionError) and not isinstance(
        error, (requests.exceptions.SSLError, requests.exceptions.ProxyError, requests.exceptions.ConnectTimeout))


def _retry_delay(error, attempt):
    """Seconds to wait before trying again: what the server's Retry-After says, if it
    does (None, give up, if that's over 30 s), else about 1, 2, 4 or 8, with jitter so
    workers don't retry together."""
    response = getattr(error, "response", None)
    retry_after = response.headers.get("Retry-After") if response is not None else None
    if retry_after is None:
        return 2 ** attempt * random.uniform(1, 1.5)
    try:
        seconds = float(retry_after)
    except (TypeError, ValueError):  # given as a date
        return 2 ** attempt * random.uniform(1, 1.5)
    return seconds if seconds <= 30 else None


def http_identity(url, timeout, *, optional=False, attempts=ATTEMPTS):
    """HTTP evidence for a remote object; datacache returns file paths only."""
    for attempt in range(attempts):
        try:
            with requests.head(url, allow_redirects=True, timeout=timeout,
                               headers={"Accept-Encoding": "identity"}) as response:
                response.raise_for_status()
                return {key: response.headers.get(key)
                        for key in ("etag", "last-modified", "content-length")}
        except requests.RequestException as error:
            if optional and error.response is not None and error.response.status_code in (405, 501):
                return dict.fromkeys(("etag", "last-modified", "content-length"))
            delay = _retry_delay(error, attempt) if attempt + 1 < attempts and _transient(error) else None
            if delay is None:
                raise OsteosarcError(f"Cannot inspect {url}: {error}") from error
            time.sleep(delay)


def digest(path, algorithm="sha256"):
    """Hash a file incrementally, without loading large alignments into RAM."""
    return digests(path, (algorithm,))[algorithm]


def digests(path, algorithms=("sha256",)):
    """Several hashes of a file in one read."""
    results = {name: hashlib.new(name) for name in algorithms}
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            for result in results.values():
                result.update(block)
    return {name: result.hexdigest() for name, result in results.items()}


def file_identity(path):
    """Size, modification time and inode: changes whenever a file is rewritten.

    (Not when it's rewritten in place keeping its size and modification time, as
    make and rsync also assume. Its change time would say so, but that also changes
    when it's linked or chmod-ed, as downloads placed in a folder are.)
    """
    status = Path(path).stat()
    return [str(Path(path).resolve()), status.st_size, status.st_mtime_ns, status.st_ino, status.st_dev]


def is_sha256(value):
    """Whether value is a SHA256 digest in lowercase hexadecimal."""
    return isinstance(value, str) and len(value) == 64 and not value.strip("0123456789abcdef")


@contextmanager
def private_folder(folder):
    """An open descriptor of folder/u<uid>, a folder only this user can write in,
    made if need be, or None if it's someone else's or can't be made (in a cache
    other users share, folder must let them write, as a umask of 002 makes it).
    Its files are reached through the descriptor, so the folder can't be swapped
    for another once it's checked. (On a drive that ignores permissions, such as
    exFAT, it's as private as it can be.)
    """
    path = Path(folder) / f"u{os.getuid()}"
    descriptor = None
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        try:
            os.mkdir(path, 0o700)
        except FileExistsError:
            pass
        descriptor = os.open(path, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
        if os.fstat(descriptor).st_uid != os.getuid():
            raise PermissionError(f"{path} isn't this user's")
        if os.fstat(descriptor).st_mode & 0o077:
            try:
                os.fchmod(descriptor, 0o700)
            except OSError:
                pass  # a drive that ignores permissions: as private as it gets
    except OSError:
        if descriptor is not None:
            os.close(descriptor)
        descriptor = None
    try:
        yield descriptor
    finally:
        if descriptor is not None:
            os.close(descriptor)


def read_own(folder, name):
    """The bytes of a file in a private folder (a descriptor), else None: never a
    link, pipe or folder, and only this user's."""
    try:
        descriptor = os.open(name, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=folder)
    except OSError:
        return None
    try:
        status = os.fstat(descriptor)
        if not stat.S_ISREG(status.st_mode) or status.st_uid != os.getuid():
            return None
        with os.fdopen(descriptor, "rb", closefd=False) as handle:
            return handle.read()
    except OSError:
        return None
    finally:
        os.close(descriptor)


def write_own(folder, name, write):
    """Atomically write a file in a private folder that only this user can read or
    write; write(handle) writes its contents."""
    temporary = f".own-{secrets.token_hex(8)}"
    descriptor = os.open(temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o600, dir_fd=folder)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            write(handle)
        os.replace(temporary, name, src_dir_fd=folder, dst_dir_fd=folder)
    except BaseException:
        try:
            os.unlink(temporary, dir_fd=folder)
        except OSError:
            pass
        raise


def prune_own(folder, suffix, days):
    """In a private folder, remove the files ending in suffix unused for days, and
    leftovers of interrupted writes; returns {name: mtime} of those kept."""
    now, kept = time.time(), {}
    for name in os.listdir(folder):
        try:
            mtime = os.stat(name, dir_fd=folder, follow_symlinks=False).st_mtime
            if (name.startswith(".own-") and mtime < now - 86400) or (name.endswith(suffix) and mtime < now - days * 86400):
                os.unlink(name, dir_fd=folder)
            elif name.endswith(suffix):
                kept[name] = mtime
        except OSError:
            pass
    return kept


_UMASK = os.umask(0)
os.umask(_UMASK)


def share(path):
    """Give files the permissions the process umask allows (mkstemp/mkdtemp default to owner-only)."""
    os.chmod(path, (0o777 if Path(path).is_dir() else 0o666) & ~_UMASK)


def place(path, destination):
    """Put a cached object at destination, as a read-only hard link where possible, else a copy.

    A hard link is the cached object itself, so it's made read-only: editing it
    in place would corrupt the cache. A destination that already holds the same
    bytes is left alone; one holding different bytes is an error, never silently
    replaced. Returns the destination path.
    """
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        if destination.samefile(path) or (destination.stat().st_size == Path(path).stat().st_size
                                          and digest(destination) == digest(path)):
            return destination
        raise FileExistsError(f"{destination} already exists with different contents; "
                              "move it, or choose another name or folder")
    with tempfile.TemporaryDirectory(dir=destination.parent, prefix=".osteosarc-") as temporary:
        staged = Path(temporary) / destination.name
        try:
            os.link(path, staged)
        except OSError:
            shutil.copyfile(path, staged)
        else:
            try:
                os.chmod(staged, stat.S_IMODE(os.stat(staged).st_mode) & ~0o222)
            except OSError:
                pass  # another user's cache object, which we can't write anyway
        os.replace(staged, destination)
    return destination


def default_root():
    """The OpenVax libraries' shared cache, as datacache.get_cache_root gives it:
    OPENVAX_DATA_CACHE when it's set (that folder itself), else the platform's
    "openvax" cache folder (~/Library/Caches/openvax on macOS, ~/.cache/openvax on
    Linux). Vaxrank, Isovar, Topiary and Varcode use the same folder, so published
    test data is downloaded once for all of them. Cache checks OSTEOSARC_CACHE first.
    """
    return Path(datacache.get_cache_root("openvax", "OPENVAX_DATA_CACHE"))


def object_name(sha256, filename):
    """OpenVax content name: the SHA256 followed by the original file's suffixes."""
    return sha256 + "".join(Path(filename).suffixes)


def stable_id(value):
    """Return a deterministic SHA256 identity for a JSON-serializable value."""
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def write_json(path, value):
    """Atomically replace a JSON file on the same filesystem."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(dir=path.parent, prefix=".json-")
    try:
        with os.fdopen(fd, "w") as handle:
            json.dump(value, handle, indent=2, sort_keys=True)
            handle.write("\n")
        share(name)
        os.replace(name, path)
    finally:
        Path(name).unlink(missing_ok=True)


@contextmanager
def file_lock(path):
    """Serialize writers; OS releases the advisory lock after interruption."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


@dataclass(frozen=True)
class Receipt:
    url: str
    sha256: str
    size: int
    filename: str
    retrieved_at: str
    etag: str | None = None
    last_modified: str | None = None
    md5: str | None = None

    def to_dict(self):
        return asdict(self)


class Cache:
    """A shared cache. Construction does no I/O; fetching is always explicit.

    root defaults to OSTEOSARC_CACHE, else the OpenVax shared cache (see the
    module docstring). Content is shared under objects/sha256; receipts,
    snapshots and derived reads are kept under osteosarc/. Existing objects are
    verified on every fetch. Refresh changes the URL's latest receipt but never
    removes old snapshot objects.
    """

    def __init__(self, root=None, *, offline=None, timeout=600):
        self.root = Path(root or datacache.get_cache_root("openvax", "OSTEOSARC_CACHE", "OPENVAX_DATA_CACHE")
                         ).expanduser().resolve()
        self.objects = self.root / "objects" / "sha256"
        self.workspace = self.root / "osteosarc"
        self.offline = is_offline_env() if offline is None else bool(offline)
        self.timeout = timeout
        self._verified, self._pruned = {}, False

    def path(self, receipt, *, verify=True):
        """Resolve a receipt, detecting missing or modified bytes.

        Each object is hashed once per Cache (the snapshot's sources take a few
        hundredths of a second); a rewritten file is hashed again.
        """
        if not isinstance(receipt, Receipt):
            receipt = Receipt(**receipt)
        if (not is_sha256(receipt.sha256)
                or Path(receipt.filename).name != receipt.filename or receipt.filename in ("", ".", "..")):
            raise IntegrityError("Invalid cache receipt path")
        path = self.objects / object_name(receipt.sha256, receipt.filename)
        if not path.is_file():
            raise OfflineError(f"Cached object is missing: {receipt.url}")
        if verify:
            identity = file_identity(path)
            if identity[1] != receipt.size:
                raise IntegrityError(f"Cached object size differs from receipt: {path}")
            key = json.dumps(identity)
            if self._verified.get(key) != receipt.sha256:
                if digest(path) != receipt.sha256:
                    raise IntegrityError(f"Cached object was modified: {path}")
                self._verified[key] = receipt.sha256
        return path

    def file_digest(self, path):
        """SHA256 of a local file, remembered on disk by file identity.

        Local BAMs are large; an unchanged file (same size, mtime and inode) is
        not re-read. Any rewrite changes its identity and forces a new hash.
        """
        return self._remembered_digest(path, file_identity(path))

    def _remembered_digest(self, path, identity):
        """Each user keeps their own records, in a private folder; a damaged one is
        hashed again."""
        name = f"{stable_id(identity)}.json"
        with private_folder(self.workspace / "digests") as folder:
            if folder is not None:
                try:
                    record = json.loads(read_own(folder, name) or "{}")
                    if record.get("identity") == identity and is_sha256(record.get("sha256")):
                        try:
                            os.utime(name, dir_fd=folder)  # used: kept by prune_own
                        except OSError:
                            pass
                        return record["sha256"]
                except (ValueError, AttributeError):
                    pass
            value = digest(path)
            if folder is not None and file_identity(path) == identity:
                record = json.dumps(dict(identity=identity, sha256=value)).encode()
                try:
                    write_own(folder, name, lambda handle: handle.write(record))
                    if not self._pruned:  # once a process is enough
                        self._pruned = True
                        prune_own(folder, ".json", 30)
                except OSError:
                    pass  # a read-only cache: hashed again next time
            return value

    def fetch(self, url, *, refresh=False, sha256=None, md5=None, size=None, max_bytes=None):
        """Download or verify cached bytes, returning their immutable receipt.

        Optional checksums are upstream claims checked against actual bytes;
        ETags are retained as opaque HTTP identities, never treated as MD5s.
        Interrupted downloads are discarded and retried on the next call.
        """
        if urlsplit(url).scheme not in ("https", "http"):
            raise ValueError("Downloads require an HTTP(S) URL; use Cache.import_file for local data")
        if sha256 is not None and not (isinstance(sha256, str) and is_sha256(sha256.lower())):
            raise ValueError("sha256 must be a 64-character hexadecimal digest")
        if refresh and self.offline:
            raise OfflineError("Cannot refresh in offline mode")
        pointer = self.workspace / "urls" / (stable_id(url) + ".json")
        with file_lock(self.workspace / "locks" / (stable_id(url) + ".lock")):
            if pointer.exists() and not refresh:
                receipt = Receipt(**json.loads(pointer.read_text()))
                if receipt.url != url:
                    raise IntegrityError("Cache URL mismatch")
                try:
                    path = self.path(receipt)
                except OfflineError:
                    if self.offline:
                        raise
                    path = None  # the object was pruned; download it again below
                if path is not None:
                    # path() verified sha256; an md5 already checked when the object was stored is not re-read.
                    known_md5 = md5 and receipt.md5 and md5.lower() == receipt.md5.lower()
                    self._validate(path, sha256=None if sha256 == receipt.sha256 else sha256,
                                   md5=None if known_md5 else md5, size=size, max_bytes=max_bytes)
                    return receipt
            # A checksum can identify an object acquired by another OpenVax tool,
            # even when this package has no URL receipt yet.
            filename = Path(unquote(urlsplit(url).path)).name or "index"
            if filename in (".", ".."):
                filename = "index"
            if sha256 is not None and not refresh:
                shared = self.objects / object_name(sha256.lower(), filename)
                if shared.is_file():
                    self._validate(shared, sha256=sha256, md5=md5, size=size, max_bytes=max_bytes)
                    receipt = self._store(shared, url, {}, md5, checksum=sha256.lower())
                    write_json(pointer, receipt.to_dict())
                    return receipt
            if self.offline:
                raise OfflineError(f"Not cached: {url}")
            staging = self.workspace / "staging"
            staging.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=staging) as temporary:
                # Keep the source suffix: datacache interprets removing .gz/.zip
                # from an explicit destination as a decompression request.
                path = Path(temporary) / filename

                def identity():
                    """The object's HTTP identity; with a checksum to vouch for the bytes,
                    a check that fails is no reason to fail the download."""
                    try:
                        return http_identity(url, min(self.timeout, 60), optional=True)
                    except OsteosarcError:
                        if sha256 is None:
                            raise
                        return None
                before = identity()

                def check_size(done, total):
                    if max_bytes is not None and (done > max_bytes or
                                                 (total is not None and total > max_bytes)):
                        raise IntegrityError(f"Download exceeds {max_bytes} bytes: {url}")

                try:
                    # datacache tries a download again after a passing failure itself.
                    datacache.fetch_file(url, destination=path, decompress=False,
                                         expected_sha256=sha256, expected_size=size,
                                         timeout=self.timeout, progress_callback=check_size)
                except datacache.FileValidationError as error:
                    raise IntegrityError(str(error)) from error
                except requests.RequestException as error:
                    raise OsteosarcError(f"Cannot download {url}: {error}") from error
                after = identity()
                if before is not None and after is not None and before != after:
                    raise IntegrityError(f"Remote object changed during download: {url}")
                hashes = digests(path, ("sha256", "md5") if md5 else ("sha256",))
                self._validate(path, sha256=sha256, md5=md5, size=size, max_bytes=max_bytes, hashes=hashes)
                receipt = self._store(path, url, after or {}, md5, move=True, checksum=hashes["sha256"])
            write_json(pointer, receipt.to_dict())
            return receipt

    def import_file(self, path, url, *, sha256=None, md5=None, size=None):
        """Adopt an already downloaded file with its original source URL.

        Does not assert when the upstream object was downloaded. retrieved_at
        records the local import time. Useful for existing project caches.
        """
        with file_lock(self.workspace / "locks" / (stable_id(url) + ".lock")):
            path = Path(path)
            self._validate(path, sha256=sha256, md5=md5, size=size)
            receipt = self._store(path, url, {}, md5)
            write_json(self.workspace / "urls" / (stable_id(url) + ".json"), receipt.to_dict())
            return receipt

    @staticmethod
    def _validate(path, *, sha256=None, md5=None, size=None, max_bytes=None, hashes=None):
        if size is not None and path.stat().st_size != size:
            raise IntegrityError(f"Size mismatch: {path}")
        if max_bytes is not None and path.stat().st_size > max_bytes:
            raise IntegrityError(f"Download exceeds {max_bytes} bytes")
        wanted = {name: value for name, value in (("sha256", sha256), ("md5", md5)) if value is not None}
        if wanted:
            hashes = dict(hashes or {})
            missing = tuple(name for name in wanted if name not in hashes)
            hashes.update(digests(path, missing) if missing else {})
            for algorithm, expected in wanted.items():
                if hashes[algorithm] != expected.lower():
                    raise IntegrityError(f"{algorithm} mismatch: {path}")

    def _store(self, path, url, headers, md5, *, move=False, checksum=None):
        checksum = checksum or digest(path)
        filename = Path(unquote(urlsplit(url).path)).name or "index"
        if filename in (".", ".."):
            filename = "index"
        receipt = Receipt(url, checksum, path.stat().st_size, filename,
                          datetime.now(timezone.utc).isoformat(), headers.get("etag"),
                          headers.get("last-modified"), md5)
        output = self.objects / object_name(checksum, filename)
        output.parent.mkdir(parents=True, exist_ok=True)
        # The object may already be shared by another OpenVax tool; never rewrite valid bytes.
        if output.is_file() and output.stat().st_size == receipt.size and digest(output) == checksum:
            self._verified[json.dumps(file_identity(output))] = checksum
            return receipt
        if move:
            share(path)
            os.replace(path, output)
            self._verified[json.dumps(file_identity(output))] = checksum
            return receipt
        fd, temporary = tempfile.mkstemp(dir=output.parent, prefix=".object-")
        try:
            with os.fdopen(fd, "wb") as handle, path.open("rb") as source:
                shutil.copyfileobj(source, handle)
            self._validate(Path(temporary), sha256=checksum, size=receipt.size)
            share(temporary)
            os.replace(temporary, output)
            self._verified[json.dumps(file_identity(output))] = checksum
        finally:
            Path(temporary).unlink(missing_ok=True)
        return receipt
