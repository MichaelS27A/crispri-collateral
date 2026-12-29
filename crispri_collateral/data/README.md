# Reference data

| File | Rows | Contents |
| --- | ---: | --- |
| [pairs_by_screen.tsv.gz](pairs_by_screen.tsv.gz) | 346,003 | One directed target–neighbour pair per screen, including unevaluable pairs. This is the default input for the CLI. |
| [pairs_aggregate.tsv.gz](pairs_aggregate.tsv.gz) | 51,371 | Upstream summary for the five cell lines. Includes mean and median matched contrasts, `n_screens` and recurrence results. |
| [repeated_contrast_candidates.tsv.gz](repeated_contrast_candidates.tsv.gz) | 2,457 | Upstream shortlist with matched contrast ≤−0.25 log₂ in at least two eligible cell-line screens. No pairs passed the upstream BH or BY recurrence tests. |
| [gene_tss.tsv.gz](gene_tss.tsv.gz) | 62,703 | GENCODE gene IDs, symbols, biotypes and strand-specific gene starts on chr1–22, X, Y and M. |
| [distinct_tss.tsv.gz](distinct_tss.tsv.gz) | 219,919 | Distinct transcript starts per gene. |
| [transcripts.tsv.gz](transcripts.tsv.gz) | 252,913 | Transcript IDs and starts, with MANE Select and Ensembl canonical flags. |
| [common_essential.tsv](common_essential.tsv) | 1,523 | DepMap 24Q4 common essentials. Cell-line-specific calls are not included. |
| [legacy_symbol_map.tsv.gz](legacy_symbol_map.tsv.gz) | | Historical symbol mappings, including ambiguous entries. |
| [no_direct_v43_id.tsv](no_direct_v43_id.tsv) | 464 | Atlas IDs without a direct GENCODE v43 match, out of 24,039 distinct IDs. These IDs may still have measurements. |

## Screen IDs

Use these IDs with `--screen`:

| Screen | ID |
| --- | --- |
| K562 | `K562_GWPS_RAW_FULL` |
| RPE1 | `RPE1_RAW_FULL` |
| HCT116 | `HCT116` |
| HEK293T | `HEK293T` |
| KOLF2.1J | `STEMCELL` |
| T cells, resting | `TCELL_Rest` |
| T cells, 8 h | `TCELL_Stim8hr` |
| T cells, 48 h | `TCELL_Stim48hr` |

## Columns and coordinates

In the per-screen table, `target` is the perturbed gene and `gene` is its
neighbour. `self_lfc` and `lfc` are their respective log₂ fold changes.
`trans_matched` is the neighbour LFC minus the expression-matched reference
on other chromosomes. Eligibility is set by `status` and
`measurement_within_50kb`, even if a row contains numeric estimates.

Coordinates are GRCh38, 1-based inclusive. Gene annotation uses the
strand-specific 5′ boundary. `transcript_distance_bp` measures from the
guide anchor to the neighbour's transcript start; `transcript_start_gap_bp`
is the closest annotated transcript start-to-start gap between the two genes.
In the transcript table, `tss_1based` is the transcription start.

## Sources

- Pair tables were prepared on 4 December 2026 from our analysis of the eight
  reference datasets. The per-screen table preserves all rows and selected
  columns of the full measurement table (original SHA-256:
  `42a1280ea88dcc75758d8d4cef3afa05d821ad57fa03db7b18b2cef482f089c0`).
- Coordinates: [GENCODE v43](https://www.gencodegenes.org/human/release_43.html)
  (Ensembl 109).
- Common essentials: Broad Institute [DepMap 24Q4](https://doi.org/10.25452/figshare.plus.27993248.v1),
  [CRISPRInferredCommonEssentials.csv](https://ndownloader.figshare.com/files/51064916),
  CC BY 4.0. The table preserves publisher symbols and Entrez IDs.

## Licenses

`pairs_by_screen.tsv.gz`, `pairs_aggregate.tsv.gz` and
`repeated_contrast_candidates.tsv.gz` are licensed under
[CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/) and are for
non-commercial use only. The other tables keep their source terms. Credits,
modifications and notices are in `LICENSE-DATA`, at the repository root and in
the installed package metadata.

To verify the packaged files, run `sha256sum -c SHA256SUMS` in this directory.
