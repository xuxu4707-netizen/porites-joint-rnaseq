"""Validation, streaming TSV I/O and immutable, checksummed work units."""

import contextlib
import csv
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import time
import uuid
from pathlib import Path

HERE = Path(__file__).resolve().parent
SPECIES = ("HOST", "SYMB")
csv.field_size_limit(100_000_000)


def require(condition, msg):
    if not condition:
        raise ValueError(str(msg))


def token(s):
    require(
        re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]{0,119}", s),
        f"unsafe identifier: {s!r}",
    )
    return s


def sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def fingerprint(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()


def readjson(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))


def save(p, obj):
    p.write_text(
        json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf8",
    )


def rows(p):
    with Path(p).open(encoding="utf-8-sig", newline="") as f:
        for row in csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            if row and not row[0].startswith("# Program:"):
                yield row


def records(p, header):
    data = rows(p)
    require(next(data, []) == header.split(), f"{p}: expected {header}")
    for r in data:
        require(len(r) == len(header.split()), f"bad row in {p}: {r[:2]}")
        yield r


def write(p, header, data):
    p.parent.mkdir(parents=True, exist_ok=True)
    header = header.split() if isinstance(header, str) else header
    with p.open("w", encoding="utf8", newline="") as f:
        f.write("\t".join(header) + "\n")
        for row in data:
            fields = list(map(str, row))
            require(
                len(fields) == len(header)
                and not any(re.search(r"[\t\r\n]", x) for x in fields),
                f"malformed output: {p}",
            )
            f.write("\t".join(fields) + "\n")


def run(log, args, stdout=None, cwd=None):
    cmd = [str(x) for x in args]
    if cmd[0] == "Rscript" and os.name == "nt":
        cwd = log.parent
        cmd = [os.path.relpath(x, cwd) if isinstance(x, Path) else str(x) for x in args]
    with log.open("ab") as out:
        out.write((json.dumps(cmd, ensure_ascii=False) + "\n").encode())
        out.flush()
        try:
            subprocess.run(cmd, check=True, cwd=cwd, stderr=out, stdout=stdout or out)
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(
                f"{cmd[0]} failed with exit {exc.returncode}; see {log}"
            ) from exc


def versions(tools):
    result = {"python": platform.python_version()}
    for tool in tools:
        flag = "-v" if tool == "featureCounts" else "--version"
        v = (
            subprocess.run(
                [tool, flag],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                check=True,
            )
            .stdout.decode(errors="replace")
            .strip()
        )
        require(v, f"no version: {tool}")
        result[tool] = v.splitlines()[0].strip()
    return result


def code_id():
    return fingerprint(
        {p.name: sha(p) for ext in ("*.py", "*.R") for p in HERE.glob(ext)}
    )


def hashes(folder):
    return {
        p.relative_to(folder).as_posix(): sha(p)
        for p in sorted(folder.rglob("*"))
        if p.is_file() and p != folder / "OK.json"
    }


def verify(folder, key=None):
    meta = readjson(folder / "OK.json")
    require(meta["key"] == fingerprint(meta["inputs"]), "stage metadata mismatch")
    require(
        key is None or meta["key"] == key, f"{folder}: changed inputs; use a new run"
    )
    require(
        meta["files"] and hashes(folder) == meta["files"],
        f"{folder}: checksum/file list mismatch",
    )
    return meta


def stage(folder, inputs, build):
    key = fingerprint(inputs)
    if folder.exists():
        verify(folder, key)
        print("VERIFIED", folder, flush=True)
        return folder
    folder.parent.mkdir(parents=True, exist_ok=True)
    tmp = folder.with_name("." + folder.name + ".partial-" + uuid.uuid4().hex)
    tmp.mkdir()
    print("START", tmp, flush=True)
    build(tmp)
    manifest = hashes(tmp)
    require(manifest, "empty stage")
    save(
        tmp / "OK.json",
        {"key": key, "inputs": inputs, "files": manifest, "finished_utc": time.time()},
    )
    publish_directory(tmp, folder)
    print("PASS", folder, flush=True)
    return folder


def publish_directory(tmp, folder):
    if os.name == "posix":
        for path in [*sorted(tmp.rglob("*"), key=lambda p: -len(p.parts)), tmp]:
            if path.is_file() or path.is_dir():
                fd = os.open(path, os.O_RDONLY)
                try:
                    os.fsync(fd)
                finally:
                    os.close(fd)
    tmp.rename(folder)
    if os.name == "posix":
        fd = os.open(folder.parent, os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)


@contextlib.contextmanager
def lock(root):
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".lock").open("a+b") as f:
        if os.name == "posix":
            import fcntl

            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        else:
            import msvcrt

            f.seek(0)
            msvcrt.locking(f.fileno(), msvcrt.LK_NBLCK, 1)
        yield


def available():
    values = []
    p = Path("/proc/meminfo")
    if p.exists():
        values.append(int(re.search(r"MemAvailable:\s+(\d+)", p.read_text())[1]) * 1024)
    cg = Path("/sys/fs/cgroup")
    for lim, used in [
        ("memory.max", "memory.current"),
        ("memory/memory.limit_in_bytes", "memory/memory.usage_in_bytes"),
    ]:
        if (cg / lim).exists() and (cg / lim).read_text().strip().isdigit():
            inactive = 0
            stat = (cg / used).with_name("memory.stat")
            if stat.is_file():
                stats = stat.read_text()
                m = re.search(
                    r"^total_inactive_file\s+(\d+)", stats, re.MULTILINE
                ) or re.search(r"^inactive_file\s+(\d+)", stats, re.MULTILINE)
                if m:
                    inactive = int(m[1])
            values.append(
                int((cg / lim).read_text())
                - max(0, int((cg / used).read_text()) - inactive)
            )
    return min(values, default=2**62)


def budget(folder, cfg, need=0, extra_disk=0):
    free = shutil.disk_usage(folder).free
    cap = min(available(), int(cfg["memory_gb"] * 2**30)) - int(
        cfg["reserve_gb"] * 2**30
    )
    require(
        free >= cfg["min_free_gb"] * 2**30 + extra_disk, "insufficient disk headroom"
    )
    require(
        cap >= max(need, 512 * 2**20), f"RAM preflight: need {need} bytes, budget {cap}"
    )
    return cap
