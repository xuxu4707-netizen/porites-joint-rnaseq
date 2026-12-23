"""Explicit, non-destructive copy of one work unit to a new mounted directory.
For a cloud remote, use rclone copy + rclone check --download (see DEPLOY.md).
"""

import argparse
import shutil
import uuid
from pathlib import Path

from core import lock, publish_directory, require, sha, token, verify


def copy_unit(src, dest):
    require(
        not dest.exists() and dest.parent.is_dir(),
        "use a fresh path under an existing directory",
    )
    require(not dest.resolve().is_relative_to(src.resolve()), "nested destination")
    require(
        not src.is_symlink() and not any(x.is_symlink() for x in src.rglob("*")),
        "symlinks not supported",
    )
    before = verify(src)
    digest = sha(src / "OK.json")
    temp = dest.with_name("." + dest.name + ".partial-" + uuid.uuid4().hex)
    shutil.copytree(src, temp)
    require(
        verify(temp) == before
        and sha(temp / "OK.json") == digest
        and sha(src / "OK.json") == digest,
        "copy failed validation",
    )
    require(not dest.exists(), "destination already exists")
    publish_directory(temp, dest)
    print("COPY VERIFIED", dest, digest)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument(
        "--unit",
        required=True,
        help="reference, packs/ID, samples/ID/align or deliveries/ID",
    )
    ap.add_argument("--to", type=Path, required=True)
    a = ap.parse_args()
    items = [token(i) for i in a.unit.split("/")]
    require(
        items == ["reference"]
        or (len(items) == 2 and items[0] in ("packs", "deliveries"))
        or (
            len(items) == 3
            and items[0] == "samples"
            and items[2] in ("clean", "align", "counts", "tpm")
        ),
        "invalid unit",
    )
    with lock(a.work):
        copy_unit(a.work.joinpath(*items), a.to)
