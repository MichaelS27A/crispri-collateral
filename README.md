# crispri-collateral

Flag human CRISPRi screen hits for follow-up when a neighbouring gene could contribute to the phenotype. The package reports proximity and repression evidence separately. A flag does not identify the cause of a phenotype.

## Annotating hits from an atlas screen

```bash
crispri-collateral hits.tsv --screen K562_GWPS_RAW_FULL -o hit_flags.tsv --pairs-out pair_details.tsv.gz
```

The hit table needs a `gene`, `gene_symbol`, `target`, `target_gene`, or `symbol` column. The package includes the [4 December reference tables](crispri_collateral/data/README.md); no separate download is needed. The screen must be `K562_GWPS_RAW_FULL`, `RPE1_RAW_FULL`, `HCT116`, `HEK293T`, `STEMCELL` (KOLF2.1J), `TCELL_Rest`, `TCELL_Stim8hr`, or `TCELL_Stim48hr` for the bundled atlas. Use `--atlas-file` with `--screen` to supply an identically structured table. The Python entry point is `annotate_screen`.

Screen mode retains every input row and the original identifier. It resolves gene IDs and unique case-insensitive current or historical symbols. Ambiguous identifiers are not assigned a locus. Candidates include annotated genes within 50 kb of the target's gene TSS **and** directed pairs inside the selected screen's upstream 50 kb guide window (gene or transcript TSS). A guide-proximal pair can enter even when gene-TSS geometry alone would miss it. Only `status=measurable`, `measurement_within_50kb=True`, and a finite matched contrast can supply repression evidence. The effect is the neighbour log₂ fold change minus the expression-matched distant-gene reference. Other screens' effects do not classify the selected screen.

| Colour | Rule in screen mode, in priority order |
|---|---|
| Black | Common-essential neighbour within a 1 kb **gene-TSS** gap (or cell-line override if supplied). |
| Red | Other neighbour within that 1 kb gap. Neither proximity colour requires expression or a measured effect. |
| Amber (orange) | Eligible same-screen contrast ≤ −0.50 log₂. A descriptive effect-size threshold, not a significance or recurrence call. |
| Grey | Missing, incomplete or inconclusive evidence; inspect `reason` and `identifier_status`. An unknown, ambiguous, or unlocated gene is grey. |
| Green | A mapped target with no candidate neighbour within the 50 kb window is automatically green (`no_neighbour_in_window`). For a target with candidates, the interval-based screen mode requires adequate independent coverage and a 95% lower bound above −0.50 for every candidate. |

For **optional** same-screen green assessment, a custom atlas may supply `contrast_ci95_low`, `contrast_ci95_high`, and `n_independent_replicates`. Supply biologically appropriate replicate-based two-sided 95% intervals for the *same matched contrast*, with at least three independent biological replicates, not cells. The bundled atlas lacks such intervals, so it cannot establish interval-based green for targets with candidate neighbours. Conditional counting variance with controls fixed, a reference-distribution SD, and a nonsignificant p-value are not substitutes. A hit-level green describes the evaluated candidate set, not genome-wide absence of collateral effects.

`candidate_neighbour` is a follow-up candidate. A hit receives its highest-priority pair flag; grey takes precedence over green. Among ties the most negative eligible contrast is shown first, then the shorter gene-TSS gap, then locus ID. `n_candidates`, `n_measurable`, and `n_meeting_repression_threshold` include all candidate pairs, even if a black or red flag takes precedence. The pair table retains each neighbour, its status, both distance definitions, raw and matched effects, overlap annotations, and the reason for its flag. Inspect other screens separately when asking about replication.

## Other screens and independent pooled evidence

Without `--screen` the original annotation/pooled-evidence mode is available. `-g/--genes` accepts a GTF or a TSV with `gene_symbol, chrom, strand, tss`; the bundled annotation is the default. `--essential` accepts `gene_symbol, scope, essential`, where scope is `common` or the value of `--cell-line`. `--evidence` expects `target_gene, neighbour_gene, dataset, effect, effect_se`: one valid effect and positive SE per directed pair per independent dataset. Do not pass repeated conditions from the same donors as independent studies. Do not pass the bundled screen table to this pooling interface. The Python entry point is `annotate`.

Pooling uses DerSimonian–Laird between-study variance and modified Hartung–Knapp intervals. Strong, consistent pooled repression can give black; pooled or predicted effects ≤ −0.50 can give amber. Green requires at least three valid independent datasets and a pooled 95% lower confidence limit above −0.50, and every candidate must meet the green rule. A mapped gene with no neighbour is automatically green. An unresolved or ambiguous identifier is grey. All thresholds remain provisional.
