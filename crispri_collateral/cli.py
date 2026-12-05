"""crispri-collateral: flag screen hits that may be driven by a neighbour."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from .core import annotate, read_annotation
from .screen import annotate_screen

DATA = Path(__file__).parent / "data"


def _read(path):
    path = Path(path)
    if path.suffix == ".parquet":
        return pd.read_parquet(path)
    return pd.read_csv(path, sep="," if ".csv" in path.suffixes else "\t")


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="crispri-collateral", description=__doc__)
    p.add_argument("hits", help="table with a gene column")
    p.add_argument("-g", "--genes", help="reference annotation (default: bundled GENCODE v43 TSV)")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--screen", help="score measured atlas evidence from this exact screen")
    p.add_argument("--atlas-file", help="screen-mode atlas TSV override")
    mode.add_argument("-e", "--evidence", help="measured collateral effects per pair per dataset")
    p.add_argument("-s", "--essential", help="essential genes: gene_symbol, scope, essential")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--pairs-out")
    p.add_argument("--cell-line")
    args = p.parse_args(argv)

    if args.atlas_file and not args.screen:
        p.error("--atlas-file requires --screen")
    genes = read_annotation(args.genes or DATA / 'gene_tss.tsv.gz')
    hit_list = _read(args.hits)
    if args.screen:
        if args.cell_line and args.cell_line != args.screen:
            p.error("--cell-line and --screen disagree")
        hits, pairs = annotate_screen(hit_list, genes, _read(args.atlas_file or DATA / 'pairs_by_screen.tsv.gz'),
            args.screen, essential=_read(args.essential or DATA / 'common_essential.tsv'),
            aliases=_read(DATA / 'legacy_symbol_map.tsv.gz'))
    else:
        hits, pairs = annotate(hit_list, genes, evidence=_read(args.evidence) if args.evidence else None,
            essential=_read(args.essential) if args.essential else None, cell_line=args.cell_line)

    hits.to_csv(args.out, sep="\t", index=False)
    pairs_out = args.pairs_out or str(Path(args.out).with_suffix("")) + "_pairs.tsv"
    pairs.to_csv(pairs_out, sep="\t", index=False)

    print(f"{args.out}: {len(hits)} hits", file=sys.stderr)
    for flag, n in hits["flag"].value_counts().items():
        print(f"  {flag:<6} {n}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
