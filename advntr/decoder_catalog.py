"""Prepare the fixed Illumina reference once, leaving read evidence out of the catalog."""
import hashlib
from pathlib import Path
import sqlite3
import sys
import time
import zlib

from pomegranate.hmm import ReadDecoder
from advntr import settings


def identity(db, length):
    # A catalog is specific to the original database bytes, inferred read
    # length and model implementation. Never silently use a different one.
    database = hashlib.sha256(Path(db).read_bytes()).hexdigest()
    return ("read-matcher-v1", database, int(length), float(settings.MAX_ERROR_RATE), sys.byteorder)


def unpack(row):
    return ReadDecoder.from_record(row[:5] + tuple(zlib.decompress(x) for x in row[5:]))


class DecoderCatalog:
    def __init__(self, path, db, length):
        uri = Path(path).resolve().as_uri() + "?mode=ro&immutable=1"
        self.con = sqlite3.connect(uri, uri=True)
        if self.con.execute("SELECT * FROM catalog").fetchone() != identity(db, length):
            self.con.close()
            raise ValueError("Reference matcher catalog does not match the database or read length")

    def close(self):
        self.con.close()

    def __getitem__(self, vid):
        row = self.con.execute("SELECT * FROM decoder WHERE vid=?", (vid,)).fetchone()
        if row is None:
            raise KeyError("No prepared reference matcher for VID {}".format(vid))
        return unpack(row[1:])


def prepare(db, length, path):
    from advntr.models import load_unique_vntrs_data
    from advntr.vntr_finder import VNTRFinder

    # Do not replace a previous build. Its readers use immutable connections.
    with open(path, "xb"):
        pass
    start = time.monotonic()
    con = sqlite3.connect(path)
    with con:
        con.execute("CREATE TABLE catalog(format TEXT, reference TEXT, length INTEGER, error REAL, endian TEXT)")
        con.execute("CREATE TABLE decoder(vid INTEGER PRIMARY KEY, p INTEGER, first INTEGER,"
                    " last INTEGER, finite INTEGER, alphabet TEXT, names BLOB, offsets BLOB,"
                    " parents BLOB, weights BLOB, emissions BLOB)")
        references = load_unique_vntrs_data(db)
        for count, reference in enumerate(references, 1):
            finder = VNTRFinder(reference)
            copies = finder.get_copies_for_hmm(length)
            decoder = finder.build_vntr_matcher_hmm(copies, length).read_decoder()
            row = decoder.record()
            packed = row[:5] + tuple(zlib.compress(x, 1) for x in row[5:])
            con.execute("INSERT INTO decoder VALUES (?,?,?,?,?,?,?,?,?,?,?)", (reference.id,) + packed)
            saved = con.execute("SELECT * FROM decoder WHERE vid=?", (reference.id,)).fetchone()
            if unpack(saved[1:]).record() != row:
                raise ValueError("Reference matcher changed at VID {}".format(reference.id))
            if count % 1000 == 0:
                print("Verified", count, "elapsed", round(time.monotonic()-start, 2), flush=True)
        con.execute("INSERT INTO catalog VALUES (?,?,?,?,?)", identity(db, length))
    con.close()
    print("Verified all", len(references), "elapsed", round(time.monotonic()-start, 2),
          "bytes", Path(path).stat().st_size, flush=True)


if __name__ == "__main__":
    prepare(sys.argv[1], int(sys.argv[2]), sys.argv[3])
