# How flags are assigned

This page describes the default command first. The other modes below use
different flag rules.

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
That column name does not establish causation. `measurement_outcome` records
whether the selected pair crossed a cutoff, was evaluated without crossing,
or lacked enough evidence. Blank measurements are missing, not zero.

| Field | How to read it |
| --- | --- |
| `gene_tss_gap_bp` | Gap in base pairs between the two annotated gene starts. This is the distance used for the proximity flag. |
| `aggregate_contrast`, `n_contexts` | Matched contrast in log₂ units and the number of datasets contributing to that mean in the default reference. |
| `mean_fractional_kd_ratio`, `n_ratio_contexts` | Mean ratio of neighbour to target knockdown and the number of contributing datasets in the default reference. |
| `trigger` | Which repression cutoff was met: `absolute`, `relative`, `both`, or `none`. |
| `evidence_basis` | `proximity`, `repression`, `proximity_and_repression`, or `none`. |
| `datasets`, `ratio_datasets` | Comma-separated lists of the datasets used for each metric. These appear in the pair table. |

`coverage` summarises the whole hit, even when the selected pair has no
usable measurement. It is `complete` only when both metrics could be evaluated
for every candidate. It is `partial` when at least one metric could be
evaluated for at least one candidate, but some evidence is missing, and `none`
when there are candidates but neither metric could be evaluated for any of them.
`no_candidates` indicates a mapped locus with no candidates. `unknown_locus`
means there were no candidates and the target's coordinates could not be
established.

Use `--screen` with an exact [screen ID](../README.md#where-the-reference-data-come-from)
to add `screen_` measurements without replacing the cross-dataset reference.
`screen_lfc` and `screen_self_lfc` are the neighbour and target log₂ fold
changes. `screen_status` and `screen_within` show whether the atlas marks the
measurement as usable and within its window. `screen_transcript_distance_bp`
uses the guide anchor and the neighbour's transcript start. It can differ from
`gene_tss_gap_bp`, which is used for the proximity flag.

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
  atlas schema and the named datasets for the selected reference. The
  cross-dataset calculation reads `dataset`, `target`, `target_id`, `gene`,
  `gene_id`, `chrom`, `status`, `measurement_within_50kb`, `trans_matched`,
  `self_lfc`, and `lfc`. Include `transcript_distance_bp` to use `--screen`.
  In Python, `prepare_measurements`, `summarise_measurements` and
  `annotate_reference` support custom dataset groups.
- `--essential` replaces the bundled common essential list. It takes
  `gene_symbol`, `scope`, and Boolean `essential` columns. Use `common` for
  shared entries. `--cell-line` selects overrides if present. In the default
  mode, `--screen` uses its screen ID for this lookup.
- `--same-screen-only` uses a single-screen contrast for diagnostics. It
  requires `--screen` and uses different flagging rules. For example, a
  repression cutoff can give an amber flag without a proximity flag.
- `--evidence` (or `annotate` in Python) pools independent studies. It takes
  `target_gene`, `neighbour_gene`, `dataset`, `effect`, and a positive
  `effect_se`, with one row per directed pair per independent dataset. It
  uses DerSimonian–Laird variance and modified Hartung–Knapp intervals,
  without the fractional knockdown ratio. Conditions from shared donors are
  not independent studies. The Python function also accepts a `kernel` for
  optional modelled evidence where there are no pooled measurements. The
  default CLI run does not use a model.

## Reference sources

- Replogle JM et al. [Mapping information-rich genotype-phenotype landscapes with genome-scale Perturb-seq](https://doi.org/10.1016/j.cell.2022.05.013). *Cell* (2022). K562 and RPE1 are available through the [study's data browser](https://gwps.wi.mit.edu/).
- Huang AC et al. [X-Atlas/Orion: Genome-wide Perturb-seq Datasets via a Scalable Fix-Cryopreserve Platform for Training Dose-Dependent Biological Foundation Models](https://doi.org/10.1101/2025.06.11.659105). *bioRxiv* (2025). HCT116 and HEK293T are available on [figshare](https://doi.org/10.25452/figshare.plus.29190726).
- Nourreddine S et al. [A genome-scale CRISPRi perturbation atlas of human induced pluripotent stem cells](https://doi.org/10.1038/s41587-026-03199-w). *Nature Biotechnology* (2026). KOLF2.1J data are available on [figshare](https://doi.org/10.25452/figshare.plus.27261219).
- Zhu R et al. [Genome-scale perturb-seq in primary human CD4+ T cells maps context-specific regulators of T cell programs and human immune traits](https://doi.org/10.1016/j.cell.2026.08.002). *Cell* (2026). Data from resting, 8 h, and 48 h conditions are available through [CZI Virtual Cell Models](https://virtualcellmodels.cziscience.com/dataset/genome-scale-tcell-perturb-seq).
- Broad DepMap. [DepMap 24Q4 Public](https://doi.org/10.25452/figshare.plus.27993248.v1). The bundled common essential list uses `CRISPRInferredCommonEssentials.csv` (CC BY 4.0).
- [GENCODE release 43](https://www.gencodegenes.org/human/release_43.html) provides the human GRCh38 annotation. The coordinates in the packaged annotation are 1-based.

`pairs_by_screen.tsv.gz` is the CLI's reference. Pairs are directional: what
happens to B when A is perturbed is a different record from what happens to A
when B is perturbed. The default CLI computes its own summary across eligible
datasets. `pairs_aggregate.tsv.gz` is a separate summary of the five cell-line
screens and is not read by the default command.
