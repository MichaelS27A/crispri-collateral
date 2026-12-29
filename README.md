# crispri-collateral

`crispri-collateral` flags hits from human CRISPRi screens that could be
explained by repression of a neighbouring gene.

## Why check neighbours?

CRISPRi can reduce expression of genes near the intended target, a phenomenon
called cis-spillover. If a neighbour also affects your readout, you can get a
screen hit and draw the wrong conclusion about which gene caused it. This
package gives you a way to check that possibility before choosing which hits to
follow up. It uses annotated gene starts, measured expression changes from
eight reference datasets, and a list of common essential genes.

## Install and run

Use Python 3.10 or newer. Install the wheel from the [GitHub release](https://github.com/MichaelS27A/crispri-collateral/releases/tag/v0.1.1):

```bash
python -m pip install "https://github.com/MichaelS27A/crispri-collateral/releases/download/v0.1.1/crispri_collateral-0.1.1-py3-none-any.whl"
```

From a local checkout, run `python -m pip install .`.

The reference tables come with the package. You don't need to download
the original screens to run it.

**The default reference tables are for non-commercial use only**
([CC BY-NC-SA 4.0](LICENSE-DATA)). The code is MIT-licensed.

### Quick start

Save your hits as `hits.tsv` or `hits.csv` with one row per hit and a `gene`
column. Use human gene symbols or Ensembl gene IDs. Save this example as
`hits.tsv`; the last entry intentionally does not map to a gene:

```text
gene
TP53
CDK9
GAPDH
NOT_A_GENE
```

```bash
crispri-collateral hits.tsv -o hit_flags.tsv
```

Open `hit_flags.tsv` first. Here are the four rows, with the output trimmed
to six columns:

| `gene` | `flag` | `reason` | `candidate_neighbour` | `evidence_basis` | `coverage` |
| --- | --- | --- | --- | --- | --- |
| TP53 | red | `repressed_neighbour` | WRAP53 | repression | partial |
| CDK9 | red | `close_neighbour` | MIR3960 | proximity | partial |
| GAPDH | green | `no_threshold_crossed_in_evaluable_pairs` | NOP2 | none | partial |
| NOT_A_GENE | grey | `gene_not_found` | | none | unknown_locus |

The two red hits show why `evidence_basis` is useful. WRAP53 met a repression
cutoff in the reference. MIR3960 triggered the proximity rule.
Open `hit_flags_pairs.tsv` to see the other candidates.

## What the colours mean

![Quick start: 2 red, 1 grey, 1 green. Illustrative list: 3 black, 5 red, 3 amber, 3 grey, 6 green.](docs/hit-list-flags.svg)

Each bar represents one hit list. **Width shows the share of hits** in each
colour. The numbers inside the bar are counts. Each row of `hit_flags.tsv`
counts once, even when several neighbours could explain the hit.

The vertical line marks the end of **black + red**. In the quick start, both
red hits together make up 2 of 4 hits (50%). The second bar uses made-up
counts to show all five colours: 3 black plus 5 red gives 8 of 20 hits (40%).
Proximity alone can trigger either colour, so this percentage doesn't tell
you how often a neighbour was measurably repressed.

| Flag | Why it appears | What to do |
| --- | --- | --- |
| Black | A common essential neighbour is within 1 kb or meets a measured repression cutoff. | Check that neighbour before attributing the phenotype to the target. |
| Red | A neighbour is within 1 kb or meets a measured repression cutoff, with no black flag. | Check `evidence_basis` to see what triggered the flag. |
| Amber | A common essential neighbour is more than 1 kb and up to 2 kb away, with no black or red flag. | Keep that neighbour in mind when planning follow-up. |
| Grey | The target could not be mapped reliably, or no candidate had enough evidence to assign another flag. | Check the gene ID, `reason`, and `coverage`. |
| Green | A mapped target has no candidate in the lookup window, or at least one pair could be evaluated and no warning rule was met. | Check `reason` and `coverage` before treating the hit as clear. |

Green with `reason=no_neighbour_in_window` means the lookup found no candidate.
Green with `reason=no_threshold_crossed_in_evaluable_pairs` means the checked
measurements did not trigger a flag. In the second case, `coverage=partial`
means some candidate measurements were missing or could not be evaluated.

The proximity rule uses the gap between annotated gene starts. The repression
rules use measurements from at least two eligible reference datasets by
default. See the [flagging guide](docs/flagging.md) for the exact cutoffs.

## Input and output

The default command accepts a TSV or CSV with a text `gene` column. Keep one
row per hit. You can include other columns, such as a score or adjusted
p-value; the hit table keeps them.

| File | What's in it |
| --- | --- |
| `hit_flags.tsv` | One row per input hit. Adds the selected neighbour, its flag, the reason, and a coverage summary for the hit. |
| `hit_flags_pairs.tsv` | One row per directed target–neighbour candidate. Includes the gene IDs, `gene_tss_gap_bp` (distance in base pairs), `essential` (true or false), and the reference repression measurements and their dataset counts. |

If your hits come from one of the reference screens, you can add its
measurements to both tables:

```bash
crispri-collateral hits.tsv --screen K562_GWPS_RAW_FULL -o k562_flags.tsv
```

Use the exact ID from the table below. `--screen` adds columns such as
`screen_lfc` (neighbour log₂ fold change), `screen_self_lfc` (target log₂ fold
change), and `screen_transcript_distance_bp` (guide to neighbour transcript
start). The default flags still use the cross-dataset reference. If your screen
isn't listed, leave `--screen` out.

## Where the reference data come from

The main reference is a bundled table of measured target–neighbour pairs, with
distances and fold changes for each dataset where available. The CLI computes
the cross-dataset summaries from this table. A separate five-cell-line summary
is bundled for reference. The three T-cell conditions share donors; they are
not three independent studies.

| Dataset | Screen ID | Original study | Data portal |
| --- | --- | --- | --- |
| K562 | `K562_GWPS_RAW_FULL` | [Replogle et al., *Cell* (2022)][replogle] | [Perturb-seq browser][gwps-data] |
| RPE1 | `RPE1_RAW_FULL` | [Replogle et al., *Cell* (2022)][replogle] | [Perturb-seq browser][gwps-data] |
| HCT116 | `HCT116` | [Huang et al., *bioRxiv* (2025)][huang] | [X-Atlas/Orion on figshare][orion-data] |
| HEK293T | `HEK293T` | [Huang et al., *bioRxiv* (2025)][huang] | [X-Atlas/Orion on figshare][orion-data] |
| KOLF2.1J | `STEMCELL` | [Nourreddine et al., *Nature Biotechnology* (2026)][nourreddine] | [KOLF2.1J on figshare][kolf-data] |
| Primary CD4+ T cells, resting | `TCELL_Rest` | [Zhu et al., *Cell* (2026)][zhu] | [CZI Virtual Cell Models][tcell-data] |
| Primary CD4+ T cells, 8 h after stimulation | `TCELL_Stim8hr` | [Zhu et al., *Cell* (2026)][zhu] | [CZI Virtual Cell Models][tcell-data] |
| Primary CD4+ T cells, 48 h after stimulation | `TCELL_Stim48hr` | [Zhu et al., *Cell* (2026)][zhu] | [CZI Virtual Cell Models][tcell-data] |

Gene starts come from [GENCODE v43 for GRCh38][gencode]. The common essentials
are from [Broad DepMap's 24Q4 public release][depmap] (CC BY 4.0).
See the [full citations and table notes](docs/flagging.md#reference-sources).

We will expand the reference as new genome-wide CRISPRi Perturb-seq datasets
become publicly available.

## Limitations

A flag is a reason to check, not proof that the neighbour caused the phenotype
or that your guide had an off-target effect. Gene-start distance is a proxy for
where a guide acts. The default flags do not use the binding sites of the guides
in your hit list. The reference measurements come from other experiments and
may not carry over to your cells or assay. The package does not correct or
deconvolve your measured effects.

## Citation and license

Cite the [GitHub release](https://github.com/MichaelS27A/crispri-collateral/releases)
or commit you used, and the preprint:

> Schoeber MA, Villanueva A, Anagho-Mattanovich M, Thatikonda V, Leippe P,
> Rendeiro AF, Superti-Furga G. Systematic collateral repression challenges
> gene-level interpretation of CRISPRi screens. *bioRxiv* (2026).
> https://doi.org/10.64898/2026.12.23.776411

Please also cite the original studies for any reference
datasets you discuss.

The code and the bundled data have different licenses:

| Part | License |
| --- | --- |
| Package code | [MIT](LICENSE) |
| `pairs_by_screen`, `pairs_aggregate`, `repeated_contrast_candidates` | [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/): non-commercial use only, with credit, and adaptations shared under the same license |
| DepMap common essential list | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| GENCODE-derived tables | GENCODE open-access data; see the source terms |

The default command reads `pairs_by_screen`, so the default reference is for
non-commercial use only. The pair tables have this license because they include
values derived from X-Atlas/Orion (HCT116 and HEK293T). We modified the source
data. See [LICENSE-DATA](LICENSE-DATA) for credits, source licenses and notices.

## Maintainer

Michael A. Schoeber · [mschoeber@cemm.oeaw.ac.at](mailto:mschoeber@cemm.oeaw.ac.at)

For questions, bug reports, or suggestions for new datasets, open a
[GitHub issue](https://github.com/MichaelS27A/crispri-collateral/issues).

[replogle]: https://doi.org/10.1016/j.cell.2022.05.013
[huang]: https://doi.org/10.1101/2025.06.11.659105
[nourreddine]: https://doi.org/10.1038/s41587-026-03199-w
[zhu]: https://doi.org/10.1016/j.cell.2026.08.002
[gwps-data]: https://gwps.wi.mit.edu/
[orion-data]: https://doi.org/10.25452/figshare.plus.29190726
[kolf-data]: https://doi.org/10.25452/figshare.plus.27261219
[tcell-data]: https://virtualcellmodels.cziscience.com/dataset/genome-scale-tcell-perturb-seq
[gencode]: https://www.gencodegenes.org/human/release_43.html
[depmap]: https://doi.org/10.25452/figshare.plus.27993248.v1
