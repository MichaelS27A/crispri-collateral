# crispri-collateral

Flag human CRISPRi screen hits for follow-up when a neighbouring gene could contribute to the phenotype. A proximity flag or observed change in a neighbour does not identify the cause of the phenotype.

```bash
crispri-collateral hits.tsv --screen K562_GWPS_RAW_FULL -o hit_flags.tsv --pairs-out pairs.tsv.gz
```

The input needs a `gene`, `gene_symbol`, `target`, `target_gene`, or `symbol` column. The package includes the [reference tables](crispri_collateral/data/README.md), resolves unique current/historical symbols and locus IDs, and preserves each input identifier. The default uses a cross-dataset reference even when `--screen` is specified. `--screen` adds the measurements for that screen to the outputs. `--same-screen-only` is a separate diagnostic contrast mode. `--cell-line` can select a cell-line-specific essentiality override when supplied in `--essential`; the bundled list contains common essentials only.

## Two measurements per directed pair

For A → B, calculate two quantities in each eligible dataset after targeting A:

1. **Absolute criterion:** the log₂ expression change of neighbour B minus the mean log₂ change of expression-matched genes on other chromosomes in that perturbation (`trans_matched`). A mean **≤ −0.5 log₂** meets this criterion. “Absolute” here means an effect in log₂ units rather than an effect divided by target knockdown; positive changes never qualify.
2. **Relative criterion:** `fractional_kd_ratio = (1 − 2^lfc_B) / (1 − 2^self_lfc_A)`, using B's and A's control-relative LFCs **from the same A perturbation in the same dataset**. These LFCs are based on pseudobulk CPM + 1, so the fractions are expression losses on that scale. Neighbour upregulation gives a negative ratio; there is no absolute value or clipping. Zero or increased target expression cannot supply a KD denominator. A mean ratio **> 0.50** meets this criterion; exactly 0.50 does not. A ratio of log₂ changes answers a different question and is not used for this flag.

Calculate ratios before averaging; do not divide the average neighbour KD by the average target KD. In both branches, use only `status=measurable` and the upstream 50 kb measurement window. `--min-target-kd` applies only to the ratio: it controls how much target expression must have fallen before using a division that could otherwise be unstable. A weak target perturbation can still contribute its valid absolute contrast. `--min-contexts` applies to each criterion separately. By default **all eight datasets contribute separately and equally**: K562, RPE1, HCT116, HEK293T, KOLF2.1J, and resting, 8-hour and 48-hour T cells. Do not collapse the three T-cell conditions. There must be at least two contributing datasets per criterion; only ratios require at least 50% target KD. The T-cell conditions share donors, so this is a descriptive mean over conditions, not evidence of eight independent replications. `--reference five-lines` restricts the analysis to the five cell lines for comparison. Missing values are never zeros. Flags derived from the same atlas are descriptive and are not independent validation of these hit calls.

## Colours and coverage

- **Black:** a listed essential neighbour has an annotated gene-TSS gap ≤1,000 bp **or that same neighbour** meets either repression criterion in the atlas window. Essentiality of one gene cannot promote a measurement of another to black.
- **Red:** without a black pair, a neighbour has a gene-TSS gap ≤1,000 bp or meets either repression criterion.
- **Amber (orange):** without a black/red pair, a listed essential neighbour has a gene-TSS gap >1,000 and ≤2,000 bp. Used even if available measurements are below threshold. The 2 kb cutoff is a review policy, not a calibrated biological boundary. Other essential candidates are reported throughout the 50 kb search window.
- **Green, `no_neighbour_in_window`:** the target maps to a known locus and has no candidate in the union of the annotated gene-TSS and atlas guide-based 50 kb windows.
- **Green, `no_threshold_crossed_in_evaluable_pairs`:** at least one pair has sufficient data for at least one metric, and no evaluable metric of any candidate crosses its cutoff. It does not mean all neighbours or both metrics were measured. Check `n_candidates`, `n_evaluable`, `n_contrast_evaluable`, and `n_ratio_evaluable`. No confidence interval or absence claim is implied.
- **Grey:** no pair has enough data for either metric, or mapping/geometry is insufficient. A gene that cannot be uniquely located is not an isolated locus.

Each row of the pair output retains the contributing dataset counts and names **for each metric**. For the candidate shown on the hit row, the `screen_` fields (when requested) are measurements from that hit-list screen, not the aggregates used to set its colour. At equal colour a threshold-crossing neighbour takes priority, then the smallest annotated TSS gap, then locus ID. `driver_gene` names the neighbour responsible for a warning, not a proven driver of the phenotype. Its `evidence_basis` says whether proximity, repression or both independently support its colour; `measurement_outcome` distinguishes a crossing, an assessed non-crossing, and insufficient data. `trigger` names the qualifying metric. `n_either` counts all threshold-crossing neighbours, including those not selected. Hit-level `coverage` is complete only when both metrics were assessable for every candidate. Partial coverage, especially for green hits, is explicit. `nearest_essential_gene` and `nearest_essential_tss_gap_bp` describe the nearest listed essential with a known gene-TSS gap. The pair table includes every essential candidate, even if known only from the guide window and lacking a gene-TSS gap.

These colours apply to the default atlas mode. The separate `--same-screen-only` diagnostic and `--evidence` independent-study pooling modes retain their own rules and should not be combined with these counts.

## Other inputs

The aggregate CLI expects an atlas with the bundled schema and the named reference datasets. `--atlas-file` overrides the reference measurements; `--genes` accepts a GTF with gene IDs or TSV with `gene_symbol, gene_id, chrom, strand, tss`. The Python functions `prepare_measurements`, `summarise_measurements`, and `annotate_reference` permit custom dataset groups. The independent-study pooling interface (`--evidence`, or `annotate` in Python) remains separate. It uses one valid `effect` and positive `effect_se` per directed pair per independent `dataset`, DerSimonian–Laird variance and modified Hartung–Knapp intervals; it has no per-perturbation KD ratio. Do not pass repeated conditions from the same donors as independent studies.
