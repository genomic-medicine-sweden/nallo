#!/usr/bin/env python3
"""
Join per-sample methylation region values (methbat profile, modkit dmr) with map rows on chrom, start and end.

Values: chrom start end name <value columns>, a header line, other lines starting with # are skipped.
Map: chrom start end <map columns>, a header line.
Output: chrom start end sample_id <value columns> <map columns>, one row per value row and map row at the same
coordinates (empty map columns if there is none), one table for all samples.
"""

import argparse
import re
import sys

__version__ = "1.0.0"


def read_table(path):
    with open(path) as fh:
        rows = [line.rstrip("\r\n").split("\t") for line in fh]
    return [row for row in rows if row[0] == "#chrom" or not row[0].startswith("#")]


def natural(text):
    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", text)]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--map", required=True)
    parser.add_argument("--values", required=True, action="append", metavar="SAMPLE=FILE")
    parser.add_argument("--version", action="version", version=__version__)
    args = parser.parse_args()

    map_header, *map_rows = read_table(args.map)
    genes = {}
    for row in map_rows:
        genes.setdefault(tuple(row[:3]), []).append(row[3:])
    no_gene = [""] * (len(map_header) - 3)

    out = []
    for sample, path in (value.split("=", 1) for value in args.values):
        value_header, *rows = read_table(path)
        for row in rows:
            for gene in genes.get(tuple(row[:3]), [no_gene]):
                out.append([*row[:3], sample, *row[4:], *gene])

    out.sort(key=lambda row: (natural(row[3]), natural(row[0]), int(row[1]), int(row[2])))
    header = ["chrom", "start", "end", "sample_id", *value_header[4:], *map_header[3:]]
    sys.stdout.writelines("\t".join(row) + "\n" for row in [header, *out])


if __name__ == "__main__":
    main()
