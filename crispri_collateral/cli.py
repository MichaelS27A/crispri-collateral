"""crispri-collateral: flag screen hits that may be driven by a neighbour."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from .aggregate import (annotate_reference, attach_dataset_values, prepare_measurements,
                        reference_groups, summarise_measurements)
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
    mode.add_argument("--screen", help="attach measurements from this hit-list screen; flags use the cross-dataset reference")
    p.add_argument("--reference", choices=["all-eight","five-lines"], default="all-eight", help="reference datasets; each T-cell condition is a separate dataset in all-eight (default)")
    p.add_argument("--min-contexts", type=int, default=2, help="minimum reference contexts per metric (default: 2)")
    p.add_argument("--min-target-kd", type=float, default=.5, help="minimum fractional target knockdown for the ratio (default: 0.5)")
    p.add_argument("--same-screen-only", action="store_true", help="diagnostic single-screen contrast mode, without cross-dataset ratio flags")
    p.add_argument("--atlas-file", help="override bundled per-screen atlas measurements")
    mode.add_argument("-e", "--evidence", help="measured collateral effects per pair per dataset")
    p.add_argument("-s", "--essential", help="essential genes: gene_symbol, scope, essential")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--pairs-out")
    p.add_argument("--cell-line")
    args = p.parse_args(argv)

    if args.same_screen_only and not args.screen:
        p.error("--same-screen-only requires --screen")
    if args.evidence and args.atlas_file:
        p.error("--evidence and --atlas-file use different schemas")
    genes = read_annotation(args.genes or DATA / 'gene_tss.tsv.gz')
    hit_list = _read(args.hits)
    if args.evidence:
        hits, pairs = annotate(hit_list, genes, evidence=_read(args.evidence),
            essential=_read(args.essential) if args.essential else None, cell_line=args.cell_line)
    else:
        if args.cell_line and args.screen and args.cell_line != args.screen:
            p.error("--cell-line and --screen disagree")
        atlas = _read(args.atlas_file or DATA / 'pairs_by_screen.tsv.gz')
        essentials = _read(args.essential or DATA / 'common_essential.tsv')
        aliases = _read(DATA / 'legacy_symbol_map.tsv.gz')
        if args.same_screen_only:
            hits, pairs = annotate_screen(hit_list, genes, atlas, args.screen, essentials, aliases)
        else:
            genes, rows = prepare_measurements(genes, atlas, args.min_target_kd)
            groups = reference_groups(args.reference)
            ref = summarise_measurements(rows, groups)
            hits, pairs = annotate_reference(hit_list, genes, ref, min_contexts=args.min_contexts,
                essential=essentials, aliases=aliases, cell_line=args.screen or args.cell_line)
            if args.screen:
                hits, pairs = attach_dataset_values(hits, pairs, rows, args.screen)

    hits.to_csv(args.out, sep="\t", index=False)
    pairs_out = args.pairs_out or str(Path(args.out).with_suffix("")) + "_pairs.tsv"
    pairs.to_csv(pairs_out, sep="\t", index=False)

    print(f"{args.out}: {len(hits)} hits", file=sys.stderr)
    for flag, n in hits["flag"].value_counts().items():
        print(f"  {flag:<6} {n}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
