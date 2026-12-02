#!/usr/bin/env python3
"""
Add region labels and genes to per-sample methylation region values (methbat profile, modkit dmr).

Regions: chrom start end [cpg_label|region_label]; HGNC:NA labels are dropped.
Genes per label: map rows at the same coordinates with the label's HGNC id,
else all map rows at the coordinates.
Output: chrom start end cpg_label sample_id <value columns> <map columns>, one table for all samples.
"""

import argparse
import re
import sys

__version__ = "1.0.0"

LABEL_COLUMNS = ("cpg_label", "region_label")


def read_rows(path):
    with open(path) as fh:
        return [line.rstrip("\r\n").split("\t") for line in fh]


def read_labels(path):
    rows = read_rows(path)
    label = None
    if rows and rows[0][0] == "chrom":
        label = max((i for i, name in enumerate(rows[0]) if i >= 3 and name in LABEL_COLUMNS), default=None)
        rows = rows[1:]
    labels = {}
    for row in rows:
        name = row[label] if label is not None else ""
        if "HGNC:NA" not in name:
            labels.setdefault((*row[:3], name), None)
    return list(labels)


def read_map(path):
    header, *rows = read_rows(path)
    keep = [i for i, name in enumerate(header) if name not in ("chrom", "start", "end")]
    hgnc = header.index("hgnc_id") if "hgnc_id" in header else None
    genes = {}
    for row in rows:
        gene_id = row[hgnc].removeprefix("HGNC:") if hgnc is not None else ""
        genes.setdefault(tuple(row[:3]), []).append((gene_id, [row[i] for i in keep]))
    return [header[i] for i in keep], genes


def read_values(path):
    rows = [row for row in read_rows(path) if row[0] == "#chrom" or not row[0].startswith("#")]
    rows = [row[:3] + row[4:] for row in rows]
    header, *rows = rows
    values = {}
    for row in rows:
        values.setdefault(tuple(row[:3]), []).append(row[3:])
    return header[3:], values


def natural(text):
    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", text)]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--regions", required=True)
    parser.add_argument("--map", required=True)
    parser.add_argument("--values", required=True, action="append", metavar="SAMPLE=FILE")
    parser.add_argument("--version", action="version", version=__version__)
    args = parser.parse_args()

    labels = read_labels(args.regions)
    map_columns, genes = read_map(args.map)
    no_gene = [""] * len(map_columns)

    value_columns, out = None, []
    for sample, path in (value.split("=", 1) for value in args.values):
        value_columns, values = read_values(path)
        for chrom, start, end, name in labels:
            hgnc = re.search(r"HGNC:([0-9]+)", name)
            hits = [cols for gene_id, cols in genes.get((chrom, start, end), []) if not hgnc or gene_id == hgnc[1]]
            for value in values.get((chrom, start, end), [[""] * len(value_columns)]):
                for gene in hits or [no_gene]:
                    out.append([chrom, start, end, name, sample, *value, *gene])

    header = ["chrom", "start", "end", "cpg_label", "sample_id", *value_columns, *map_columns]
    symbol = header.index("hgnc_symbol")
    out.sort(key=lambda row: (natural(row[4]), natural(row[0]), float(row[1]), natural(row[3]), natural(row[symbol])))
    sys.stdout.writelines("\t".join(row) + "\n" for row in [header, *out])


if __name__ == "__main__":
    main()
