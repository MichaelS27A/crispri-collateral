# crispri-collateral

Give `crispri-collateral` a hit list from a human CRISPRi screen. It shows
which hits have a nearby gene worth checking before you assign the phenotype
to the intended target. It uses gene positions, neighbour expression
measurements from eight published datasets, and a list of common essential
genes. The reference data come with the package.

## Install and run

With Python 3.10 or newer:

```bash
git clone https://github.com/MichaelS27A/crispri-collateral.git
cd crispri-collateral
python -m pip install .
```

Save your hits as `hits.tsv` or `hits.csv` with one row per hit and a `gene`
column. Use gene symbols or Ensembl gene IDs. A minimal `hits.tsv` looks like this:

```text
gene
TP53
CDK9
```

```bash
crispri-collateral hits.tsv -o hit_flags.tsv
```

Open `hit_flags.tsv` first. It keeps every input row and adds a `flag`, a
`reason`, and the neighbour selected for review (`candidate_neighbour`).
For a black or red flag, check `evidence_basis` to see whether it came from
proximity, measured repression, or both. In this example, TP53 is red because
WRAP53 meets a repression cutoff; CDK9 is red because MIR3960 is close.
Open `hit_flags_pairs.tsv` to see the other candidates and the measurements
behind each flag.

## What the colours mean

| Flag | What to look for |
| --- | --- |
| Black | An essential neighbour is within 1 kb or meets a cutoff for measured repression. |
| Red | A neighbour is within 1 kb or meets a repression cutoff, with no black flag. |
| Amber | An essential neighbour is more than 1 kb and up to 2 kb away, with no black or red flag. |
| Grey | The target could not be mapped reliably, or there was too little evidence to assign another flag. |
| Green | No warning from the candidates that could be checked, or no candidate in the lookup window. See `coverage` for missing measurements. |

Proximity is measured between annotated gene starts. The repression cutoffs
use measurements from at least two reference datasets by default. Essentiality
uses the bundled DepMap common essential gene list.

If your hit list comes from a reference screen, add `--screen K562_GWPS_RAW_FULL`
or use the corresponding [screen ID](https://github.com/MichaelS27A/crispri-collateral/blob/main/crispri_collateral/data/README.md#screen-ids)
to include measurements from that screen alongside the cross-dataset results.
See the [flagging rules](https://github.com/MichaelS27A/crispri-collateral/blob/main/docs/flagging.md)
for the exact cutoffs and output columns.
