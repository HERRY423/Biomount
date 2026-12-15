"""Share immutable payloads within one subscription, standalone workspace or independent handoff."""

import errno
import os
import stat

from .local import _hash
from .snapshots import digest, safe_path

MIN_SIZE = 4096
COPY_ERRORS = {errno.EACCES, errno.EPERM, errno.EXDEV, errno.ENOSYS, errno.EMLINK, errno.ENOTSUP}


class Payloads:
    """Ephemeral index of regular files, never of paths outside the current private tree."""

    def __init__(self, root):
        self.root = root.resolve()
        self.paths = {}

    def remember(self, snapshot):
        for name, meta in snapshot.files.items():
            if meta["size"] >= MIN_SIZE:
                self.paths[meta["sha256"]] = (snapshot.root / name).relative_to(self.root).as_posix()
        if len(snapshot.raw_manifest) >= MIN_SIZE:
            self.paths[digest(snapshot.raw_manifest)] = (snapshot.root / "manifest.json").relative_to(self.root).as_posix()

    def write(self, target, data):
        relative = target.relative_to(self.root).as_posix()
        safe_path(self.root, relative)
        share = os.name == "posix" and len(data) >= MIN_SIZE
        if share:
            sha = digest(data)
            if sha in self.paths:
                source = safe_path(self.root, self.paths[sha])
                # Temporary workspace directories are renamed at publication.
                # Never trust an old index entry or make a user-owned input read-only.
                if source.exists():
                    info = source.stat()
                    if not stat.S_ISREG(info.st_mode) or _hash(source) != "sha256:" + sha:
                        raise ValueError("shared impact payload digest mismatch")
                    if stat.S_IMODE(info.st_mode) == 0o400:
                        try:
                            os.link(source, target, follow_symlinks=False)
                            return
                        except OSError as exc:
                            if exc.errno not in COPY_ERRORS:
                                raise
        with target.open("xb") as handle:
            handle.write(data)
        if share:
            target.chmod(0o400)
            self.paths[sha] = relative
