# crispri-collateral

Flag hits from human CRISPRi screens for follow-up when a nearby gene may
contribute to the phenotype. The package uses gene positions, neighbour
expression measurements from eight published datasets, and a list of common
essential genes.

## Quick start

From the repository checkout, with Python 3.10 or newer:

```bash
python -m pip install .
```

Put one hit per row in a table with a `gene` column. Use gene symbols or
Ensembl gene IDs. For example:

```text
gene
TP53
CDK9
```

```bash
crispri-collateral hits.tsv -o hit_flags.tsv
```

`hit_flags.tsv` keeps every input row and adds the flag, reason, selected
neighbour (`candidate_neighbour`) and coverage. `hit_flags_pairs.tsv` shows
the evidence for each target–neighbour pair. For a hit list from a reference
screen, add `--screen K562_GWPS_RAW_FULL` (or the corresponding
[screen ID](crispri_collateral/data/README.md#screen-ids)) to include that
screen's measurements alongside the reference results.

## What the colours mean

| Flag | Reason |
| --- | --- |
| Black | A listed essential neighbour is within 1 kb or meets a repression cutoff. |
| Red | A neighbour is within 1 kb or meets a repression cutoff, with no black flag. |
| Amber | A listed essential neighbour is 1–2 kb away, with no black or red flag. |
| Grey | The target cannot be located reliably, or there is too little evidence to assign another flag. |
| Green | A mapped target has no candidate within 50 kb, or has an evaluable pair but no proximity or repression flag. |

The proximity rules use the gap between annotated gene starts. For black and
red flags, `evidence_basis` shows whether the flag comes from proximity,
measured repression, or both. Check `coverage` for green hits: some candidates
may have no measurements.

See the [flagging rules](docs/flagging.md) for the cutoffs, output fields and
reporting denominator, or `crispri-collateral --help` for the CLI options.
