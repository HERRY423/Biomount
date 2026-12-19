"""Optional local durability for one replica. Reauthenticate every entry after restart."""

from contextlib import contextmanager, closing
from hashlib import sha256
import os
from pathlib import Path
import sqlite3
import stat

from . import a2a_facts as wire, storage

_EMPTY = "0" * 64


def _next(previous, member):
    return sha256(b"biomount/fact-log/1\x00" + bytes.fromhex(previous + member)).hexdigest()


class Journal:
    def __init__(self, path, expected, replay):
        self.path = Path(path).absolute()
        storage._private_output(self.path)
        if (expected is not None and (not isinstance(expected, dict) or set(expected) != {"entries", "head"}
                                     or type(expected["entries"]) is not int or expected["entries"] < 0)):
            raise ValueError("expected a trusted local checkpoint")
        if not self.path.exists() and expected is not None:
            raise ValueError("missing replica journal")
        created = not self.path.exists()
        if created:
            os.close(os.open(self.path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600))
        info = self.path.lstat()
        if (not stat.S_ISREG(info.st_mode) or info.st_nlink != 1
                or os.name != "nt" and (info.st_uid != os.geteuid() or info.st_mode & 0o077)):
            raise ValueError("use a private regular file for the local journal")
        self._identity = info.st_dev, info.st_ino
        self.entries, self.head = 0, _EMPTY
        matched = expected is None or expected == self.checkpoint()
        with self._connect() as db:
            if created:
                db.execute("CREATE TABLE facts (seq INTEGER PRIMARY KEY, member TEXT NOT NULL UNIQUE,"
                           " head TEXT NOT NULL, card BLOB NOT NULL, part BLOB NOT NULL)")
            for n, member, head, card, part in db.execute("SELECT seq,member,head,card,part FROM facts ORDER BY seq"):
                if (n != self.entries + 1 or replay(card, part) != member
                        or head != _next(self.head, member)):
                    raise ValueError("local fact journal changed")
                self.entries, self.head = n, head
                matched |= expected == self.checkpoint()
        if not matched:
            raise ValueError("local fact journal rolled back or diverged")

    @contextmanager
    def _connect(self):
        info = self.path.lstat()
        if (info.st_dev, info.st_ino) != self._identity or not stat.S_ISREG(info.st_mode):
            raise ValueError("replica journal replaced")
        try:
            with closing(sqlite3.connect(self.path.as_uri() + "?mode=rw", uri=True)) as db:
                db.execute("PRAGMA trusted_schema=OFF")
                db.execute("PRAGMA synchronous=FULL")
                with db:
                    db.execute("BEGIN IMMEDIATE")
                    yield db
        except sqlite3.Error as exc:
            raise ValueError("unavailable or malformed replica journal") from exc

    def checkpoint(self):
        return dict(entries=self.entries, head=self.head)

    def append(self, batch):
        seq, head = self.entries, self.head
        with self._connect() as db:
            tail = db.execute("SELECT seq,head FROM facts ORDER BY seq DESC LIMIT 1").fetchone()
            if (tail or (0, _EMPTY)) != (seq, head):
                raise ValueError("journal changed, reopen the replica")
            for member, _, card, part in batch:
                head, seq = _next(head, member), seq + 1
                db.execute("INSERT INTO facts VALUES(?,?,?,?,?)",
                           (seq, member, head, wire.canonical(card), wire.canonical(part)))
        self.entries, self.head = seq, head
