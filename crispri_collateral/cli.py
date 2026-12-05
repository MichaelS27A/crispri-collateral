"""crispri-collateral: flag screen hits that may be driven by a neighbour."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from .core import annotate, read_annotation


def _read(path):
    path = Path(path)
    if path.suffix == ".parquet":
        return pd.read_parquet(path)
    return pd.read_csv(path, sep="," if ".csv" in path.suffixes else "\t")


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="crispri-collateral", description=__doc__)
    p.add_argument("hits", help="table with a gene column")
    p.add_argument("-g", "--genes", required=True, help="reference annotation (GTF or TSV)")
    p.add_argument("-e", "--evidence", help="measured collateral effects per pair per dataset")
    p.add_argument("-s", "--essential", help="essential genes: gene_symbol, scope, essential")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--pairs-out")
    p.add_argument("--cell-line")
    args = p.parse_args(argv)

    hits, pairs = annotate(
        _read(args.hits),
        read_annotation(args.genes),
        evidence=_read(args.evidence) if args.evidence else None,
        essential=_read(args.essential) if args.essential else None,
        cell_line=args.cell_line,
    )

    hits.to_csv(args.out, sep="\t", index=False)
    pairs_out = args.pairs_out or str(Path(args.out).with_suffix("")) + "_pairs.tsv"
    pairs.to_csv(pairs_out, sep="\t", index=False)

    print(f"{args.out}: {len(hits)} hits", file=sys.stderr)
    for flag, n in hits["flag"].value_counts().items():
        print(f"  {flag:<6} {n}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
