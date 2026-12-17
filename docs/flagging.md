# How flags are assigned

## Reference measurements

For each directed pair, the package asks what happens to neighbour B when target
A is perturbed. A pair is eligible in a dataset if the atlas marks it measurable
and places the neighbour within 50 kb of the guide. It can meet either cutoff:

| Metric | Calculation | Cutoff on the mean |
| --- | --- | --- |
| Matched contrast (`aggregate_contrast`) | Neighbour log₂ fold change minus the mean for expression-matched genes on other chromosomes in the same perturbation. | ≤ −0.5 log₂ |
| Fractional knockdown ratio (`mean_fractional_kd_ratio`) | Neighbour expression loss divided by target expression loss in the same perturbation: `(1 − 2^lfc_B) / (1 − 2^self_lfc_A)`. | > 0.50 |

The ratio uses fold changes on the pseudobulk CPM + 1 scale. It is computed
before averaging, only where the target is knocked down by at least 50% by
default (`--min-target-kd`). Neighbour upregulation gives a negative ratio.
The matched contrast has no minimum target knockdown.

Each metric needs at least two eligible datasets (`--min-contexts`). The mean
of those measurements must cross the cutoff; individual datasets need not
cross it. The default gives each eligible dataset equal weight: five cell lines
and three T-cell conditions. The T-cell conditions share donors, so this is a
descriptive mean over conditions. Use `--reference five-lines` for the
cell-line-only reference. Missing measurements are omitted from the means.

## Reading the output

The package looks for candidates within either the 50 kb annotated gene-start
window or the 50 kb guide-based atlas window. The proximity cutoffs use the
annotated gene-start gap: ≤1,000 bp for black or red; >1,000 to ≤2,000 bp for
amber. Essentiality and proximity or repression must refer to the same
neighbour for a black flag.

The hit table shows the candidate with the highest flag. Within the same
colour, the package prefers a candidate that meets a repression cutoff, then
the shortest annotated gap, then locus ID. `candidate_neighbour` identifies
that candidate; `driver_gene` is its legacy alias on black, red and amber rows.
`measurement_outcome` records whether the selected pair crossed a cutoff, was
evaluated without crossing, or lacked enough evidence. The pair table gives the
contributing dataset names and counts separately for each metric. Hit coverage
is `complete` only if both metrics could be evaluated for every candidate.

`--screen` adds `screen_` measurements for the specified screen without
replacing the cross-dataset reference. The bundled essentiality list contains
common essentials. To supply a different list, pass `--essential` with
`gene_symbol`, `scope` and `essential` columns. `--cell-line` selects
cell-line-specific entries when present.

## Reporting hit-list fractions

To report the fraction of hits whose neighbours meet a repression cutoff,
count rows with `n_either > 0` and divide by all rows in that hit list,
including hits with incomplete coverage. `n_either` counts qualifying
neighbours, so a row is counted only once even if several neighbours qualify.
Proximity alone contributes to the flag totals but not this fraction. In a
table, label the fraction **“Neighbour meets repression cutoff across datasets
(%)”**.

## Other inputs and modes

- `--genes` takes a GTF with gene IDs or a TSV with `gene_symbol`, `gene_id`,
  `chrom`, `strand` and `tss`. `--atlas-file` takes a table with the bundled
  atlas schema and the named datasets for the selected reference. In Python,
  `prepare_measurements`, `summarise_measurements` and `annotate_reference`
  support custom dataset groups.
- `--same-screen-only` uses a single-screen contrast for diagnostics. It
  requires `--screen` and uses different flagging rules.
- `--evidence` (or `annotate` in Python) pools independent studies. It takes
  one `effect` and positive `effect_se` per directed pair per independent
  `dataset`. It uses DerSimonian–Laird variance and modified Hartung–Knapp
  intervals, without the fractional knockdown ratio. Conditions from shared
  donors are not independent studies.
