#!/usr/bin/env python
"""Write a bgenix-compatible ``.bgi`` index for a BGEN 1.2 (layout 2) file, without bgenix.

phemulator reads BGEN through pybgen, which needs the SQLite index that ``bgenix -index`` makes.
This script builds the same ``Variant`` table by walking the file, so a BGEN written by PLINK 2
can be used when bgenix is not installed.

    python workflows/bgen_index.py data/1000g/chr22.bgen
"""
import os
import sqlite3
import struct
import sys


def index_bgen(path):
    rows = []
    with open(path, "rb") as fh:
        offset = struct.unpack("<I", fh.read(4))[0]
        header_len, n_variants, n_samples = struct.unpack("<III", fh.read(12))
        fh.seek(4)
        header = fh.read(header_len)
        flags = struct.unpack("<I", header[-4:])[0]
        layout = (flags >> 2) & 0xF
        if layout != 2:
            raise ValueError("only BGEN layout 2 (BGEN 1.2) is supported")
        fh.seek(4 + offset)
        for _ in range(n_variants):
            start = fh.tell()
            (n,) = struct.unpack("<H", fh.read(2)); fh.read(n)             # variant id
            (n,) = struct.unpack("<H", fh.read(2)); rsid = fh.read(n).decode()
            (n,) = struct.unpack("<H", fh.read(2)); chrom = fh.read(n).decode()
            (pos,) = struct.unpack("<I", fh.read(4))
            (k,) = struct.unpack("<H", fh.read(2))
            alleles = []
            for _ in range(k):
                (n,) = struct.unpack("<I", fh.read(4))
                alleles.append(fh.read(n).decode())
            (c,) = struct.unpack("<I", fh.read(4))
            fh.seek(c, 1)
            rows.append((chrom, pos, rsid, k, alleles[0], alleles[1] if k > 1 else None,
                         start, fh.tell() - start))
    return rows


def write_index(path, rows):
    out = path + ".bgi"
    if os.path.exists(out):
        os.remove(out)
    db = sqlite3.connect(out)
    db.execute("CREATE TABLE Variant (chromosome TEXT NOT NULL, position INT NOT NULL, "
               "rsid TEXT NOT NULL, number_of_alleles INT NOT NULL, allele1 TEXT NOT NULL, "
               "allele2 TEXT NULL, file_start_position INT NOT NULL, size_in_bytes INT NOT NULL, "
               "PRIMARY KEY (chromosome, position, rsid, allele1, allele2, file_start_position)) "
               "WITHOUT ROWID")
    db.executemany("INSERT INTO Variant VALUES (?,?,?,?,?,?,?,?)", rows)
    db.commit()
    db.close()
    return out


if __name__ == "__main__":
    for p in sys.argv[1:]:
        print("Wrote", write_index(p, index_bgen(p)))
