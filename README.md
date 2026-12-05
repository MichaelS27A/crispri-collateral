# crispri-collateral

Flag hits from a CRISPRi screen whose signal may come from a neighbouring gene.

Takes a hit list, a reference annotation and a table of measured collateral
effects. Neighbours are matched from the annotation, not stored.

The wheel includes the [4 December 2026 reference tables](crispri_collateral/data/README.md) in `crispri_collateral/data/`. No separate download is needed. Run `python -m pip show -f crispri-collateral` to find the installed files. The bundled `gene_tss.tsv.gz` and `common_essential.tsv` can be passed to `--genes` and `--essential`. The CLI does not yet read the bundled atlas evidence: its `--evidence` option expects the separate schema below.

```bash
crispri-collateral hits.tsv \
    -g gencode.gtf.gz \
    -e pair_effects.tsv \
    -s essential_genes.tsv \
    --cell-line K562 \
    -o flagged.tsv
```

```python
from crispri_collateral import annotate, read_annotation
hits, pairs = annotate(hits_df, read_annotation("gencode.gtf.gz"),
                       evidence=effects_df, essential=essential_df, cell_line="K562")
```

## Inputs

| argument | columns |
| --- | --- |
| hits | one of `gene`, `gene_symbol`, `target`, `target_gene`, `symbol` |
| `-g/--genes` | GTF, or TSV with `gene_symbol, chrom, strand, tss` |
| `-e/--evidence` | `target_gene, neighbour_gene, dataset, effect, effect_se` |
| `-s/--essential` | `gene_symbol, scope, essential`; scope is `common` or a cell line |

Pairs are directed: targeting A and measuring B is a different row from
targeting B and measuring A.

## Flags

| flag | fires when |
| --- | --- |
| `black` | consistently co-repressed across datasets at any distance, or an essential neighbour inside the close window |
| `red` | any neighbour inside the close window, on geometry alone |
| `amber` | measured or predicted collateral past the amber threshold, not consistent |
| `green` | evaluable in at least `GREEN_MIN_K` datasets with no collateral effect |
| `grey` | no evidence either way |

An unmeasured pair outside the close window with no model prediction is `grey`.
`grey` outranks `green` when a hit takes the worst flag across its neighbours.
Known issue in this draft: an input gene with no matching pair, including an
unrecognised symbol, is currently returned as `green`. An unrecognised symbol
should be `grey` (`gene_not_found`).
`black` and `red` are not nested, and name the action rather than a severity.

Pooling across datasets is DerSimonian-Laird tau^2 with modified Hartung-Knapp
variance, per pair. Verified against a scalar reference implementation to
within 1e-12; ~1.6s for 200k pairs across 8 datasets.

## Thresholds

The module constants at the top of `core.py` are all PROVISIONAL. Nothing has
been calibrated. The two that matter most are what counts as "consistently
co-repressed" and which essential gene list to use.

## Not done

- Neighbour class is not used. At 0-1 kb most neighbours are shared-locus
  (antisense, readthrough, overlapping models) rather than independent coding
  genes, and those probably should not get the same colour.
- Distances are annotation TSS to annotation TSS. No guide-library input, so
  the real guide anchor is not used.
