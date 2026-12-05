"""Describe neighbour repression across datasets, with and without scaling to target KD."""
import numpy as np
import pandas as pd

from .core import ACTION, AMBER_EFFECT, CLOSE_BP, essential_set
from .screen import _bool, _candidate_inventory, _normalise_loci

KEY = ['target_id', 'gene_id']
CELL_LINES = ('K562_GWPS_RAW_FULL', 'RPE1_RAW_FULL', 'HCT116', 'HEK293T', 'STEMCELL')
TCELL = ('TCELL_Rest', 'TCELL_Stim8hr', 'TCELL_Stim48hr')
RATIO_CUTOFF = 0.5
ESSENTIAL_CAUTION_BP = 2_000


def reference_groups(reference='all-eight'):
    """Each included dataset has its own vote, including all three T-cell conditions."""
    if reference not in {'all-eight','five-lines'}:
        raise ValueError('reference must be all-eight or five-lines')
    names = CELL_LINES + TCELL if reference == 'all-eight' else CELL_LINES
    return {name: name for name in names}


def prepare_measurements(genes, atlas, min_target_kd):
    """Compute the denominator in the very same target perturbation and dataset."""
    if not 0 <= min_target_kd < 1:
        raise ValueError('min_target_kd must be a fraction in [0, 1)')
    genes, rows = _normalise_loci(genes, atlas)
    if rows.duplicated(KEY + ['dataset']).any():
        raise ValueError('Multiple measurements of a directed pair in one dataset')
    rows['within'] = _bool(rows.measurement_within_50kb)
    valid = rows.within & rows.status.eq('measurable')
    delta, on, off = (pd.to_numeric(rows[c], errors='raise') for c in ('trans_matched', 'self_lfc', 'lfc'))
    rows['eligible_contrast'] = delta.where(valid & np.isfinite(delta))
    # Fold changes in the source atlas use pseudobulk CPM + 1. A repressed
    # neighbour gives a positive fractional loss; upregulation remains negative.
    target_loss = -np.expm1(np.log(2) * on.where(valid & np.isfinite(on)))
    neighbour_loss = -np.expm1(np.log(2) * off.where(valid & np.isfinite(off)))
    rows['target_fraction_loss'] = target_loss
    rows['neighbour_fraction_loss'] = neighbour_loss
    denominator = target_loss.where(np.isfinite(target_loss) & target_loss.gt(0))
    rows['fractional_kd_ratio'] = neighbour_loss.div(denominator)
    rows['signed_matched_log2_ratio'] = rows.eligible_contrast.div((-on).where(denominator.notna()))
    use_ratio = np.isfinite(rows.fractional_kd_ratio) & target_loss.ge(min_target_kd)
    rows['eligible_kd_ratio'] = rows.fractional_kd_ratio.where(use_ratio)
    rows['ratio_status'] = np.select([~valid, ~np.isfinite(target_loss) | ~np.isfinite(neighbour_loss),
                                      target_loss.le(0), ~use_ratio],
                                     ['ineligible_atlas_pair','missing_lfc','target_not_knocked_down',
                                      'weak_target_kd'], default='eligible')
    return genes, rows


def _average(rows, value, out, prefix):
    measured = rows.dropna(subset=[value])
    # Preserve the distinction between e.g. three T-cell conditions and one
    # independent biological context; do not treat missing effects as zeros.
    by_context = measured.groupby(KEY + ['context'], sort=False)[value].mean()
    values = by_context.groupby(level=KEY).agg(['mean','size']).rename(
        columns={'mean':out, 'size':f'n_{prefix}contexts'})
    datasets = measured.groupby(KEY, sort=False).dataset.agg(['size', ','.join]).rename(
        columns={'size':f'n_{prefix}datasets', 'join':f'{prefix}datasets'})
    return values.join(datasets)


def summarise_measurements(rows, dataset_groups):
    if not dataset_groups or (set(dataset_groups) - set(rows.dataset)):
        raise ValueError('Provide nonempty dataset groups from the atlas')
    # Include positions from all libraries in the inventory, even when a screen
    # is not part of the evidence reference. No-neighbour green needs geometry.
    ref = rows.groupby(KEY,sort=False).agg(target=('target','first'), gene=('gene','first'),
              chrom=('chrom','first'), measurement_within_50kb=('within','any'))
    subset = rows.loc[rows.dataset.isin(dataset_groups)].assign(context=lambda x:x.dataset.map(dataset_groups))
    ref = ref.join(_average(subset,'eligible_contrast','aggregate_contrast',''))
    ref = ref.join(_average(subset,'eligible_kd_ratio','mean_fractional_kd_ratio','ratio_'))
    for col in ('n_contexts','n_datasets','n_ratio_contexts','n_ratio_datasets'):
        ref[col] = ref[col].fillna(0).astype(int)
    return ref.reset_index()


def pair_reference(genes, atlas, dataset_groups, min_target_kd=0.5):
    genes, measurements = prepare_measurements(genes, atlas, min_target_kd)
    return genes, summarise_measurements(measurements, dataset_groups)


def annotate_reference(hits, genes, reference, *, min_contexts, essential=None, aliases=None,
                       gene_column=None, cell_line=None):
    """Flag hits using a shared reference. Green is descriptive of evaluated pairs."""
    if not isinstance(min_contexts, int) or min_contexts < 2:
        raise ValueError('At least two contexts are needed for an across-dataset flag')
    summary, pairs, g = _candidate_inventory(hits, genes, reference, aliases, gene_column)
    pairs['target_gene'] = pairs.target_id.map(g.gene_symbol).combine_first(pairs.target)
    pairs['neighbour_gene'] = pairs.gene_id.map(g.gene_symbol).combine_first(pairs.gene)
    pairs['essential'] = pairs.neighbour_gene.isin(essential_set(essential, cell_line))
    for c in ['n_contexts','n_ratio_contexts','n_datasets','n_ratio_datasets']:
        pairs[c] = pairs[c].fillna(0).astype(int)
    ac = pairs.n_contexts.ge(min_contexts) & np.isfinite(pairs.aggregate_contrast)
    rc = pairs.n_ratio_contexts.ge(min_contexts) & np.isfinite(pairs.mean_fractional_kd_ratio)
    absolute = ac & pairs.aggregate_contrast.le(AMBER_EFFECT)
    relative = rc & pairs.mean_fractional_kd_ratio.gt(RATIO_CUTOFF)
    close = pairs.gene_tss_gap_bp.le(CLOSE_BP)
    pairs = pairs.assign(contrast_evaluable=ac, ratio_evaluable=rc, any_evaluable=ac|rc,
                         meets_absolute=absolute, meets_relative=relative, meets_either=absolute|relative)
    pairs['trigger'] = np.select([absolute&relative, absolute, relative], ['both','absolute','relative'], default='none')
    measured = pairs.meets_either
    warning = close | measured
    caution = pairs.essential & pairs.gene_tss_gap_bp.le(ESSENTIAL_CAUTION_BP)
    pairs['flag'] = np.select([pairs.essential & warning, warning, caution, ac | rc],
                              ['black','red','amber','green'], default='grey')
    pairs['reason'] = np.select([close & pairs.essential, measured & pairs.essential, close, measured, caution, ac | rc],
        ['close_common_essential','repressed_essential','close_neighbour','repressed_neighbour','near_essential',
         'no_threshold_crossed_in_evaluable_pairs'],default='insufficient_cross_dataset_coverage')
    # Only evidence independently sufficient for this pair's assigned colour counts.
    # At 1.5 kb, for example, black requires measured repression of this essential gene.
    pairs['evidence_basis'] = np.select([close & measured, measured, close | caution],
                                       ['proximity_and_repression','repression','proximity'], default='none')
    pairs['measurement_outcome'] = np.select([measured, ac | rc], ['crossed','not_crossed'], default='not_evaluable')
    # After ruling out higher-priority flags, a measured non-crossing pair may
    # support descriptive green even with partial coverage; retain denominators.
    pairs['rank'] = pairs.flag.map({'black':4,'red':3,'amber':2,'green':1,'grey':0})
    ordered = pairs.sort_values(['rank','meets_either','gene_tss_gap_bp','gene_id'],
                                ascending=[False,False,True,True],na_position='last')
    best = ordered.drop_duplicates('target_id').set_index('target_id')
    for dest, src in [('candidate_neighbour','neighbour_gene'),('candidate_neighbour_id','gene_id'),
                      *[(c,c) for c in ('flag','reason','trigger','evidence_basis','measurement_outcome','essential','gene_tss_gap_bp','aggregate_contrast',
                           'mean_fractional_kd_ratio','n_contexts','n_ratio_contexts')]]:
        summary[dest] = summary.resolved_target_id.map(best[src])
    counts = pairs.groupby('target_id').agg(n_candidates=('gene_id','size'), n_evaluable=('any_evaluable','sum'),
        n_essential_candidates=('essential','sum'),
        n_contrast_evaluable=('contrast_evaluable','sum'), n_ratio_evaluable=('ratio_evaluable','sum'),
        n_absolute=('meets_absolute','sum'), n_relative=('meets_relative','sum'), n_either=('meets_either','sum'))
    for c in counts:
        summary[c] = summary.resolved_target_id.map(counts[c]).fillna(0).astype(int)
    nearest = pairs.loc[pairs.essential & pairs.gene_tss_gap_bp.notna()].sort_values(
        ['gene_tss_gap_bp','gene_id']).drop_duplicates('target_id').set_index('target_id')
    for dest,src in [('nearest_essential_gene','neighbour_gene'),('nearest_essential_tss_gap_bp','gene_tss_gap_bp')]:
        summary[dest] = summary.resolved_target_id.map(nearest[src])
    missing = summary.flag.isna()
    mapped = summary.resolved_target_id.isin(g.index[g.chrom.notna() & pd.to_numeric(g.tss, errors='coerce').notna()])
    summary['flag'] = summary.flag.astype('object'); summary['reason'] = summary.reason.astype('object')
    summary.loc[missing,'flag'] = np.where(mapped[missing], 'green', 'grey')
    summary.loc[missing,'reason'] = np.where(mapped[missing], 'no_neighbour_in_window',
        np.where(summary.loc[missing,'resolved_target_id'].isna(),summary.loc[missing,'identifier_status'],'incomplete_target_annotation'))
    incomplete = ~mapped & summary.resolved_target_id.notna() & summary.flag.eq('green')
    summary.loc[incomplete, ['flag','reason']] = ['grey','incomplete_target_annotation']
    summary['evidence_basis'] = summary.evidence_basis.fillna('none')
    summary['measurement_outcome'] = summary.measurement_outcome.fillna('not_applicable')
    summary['driver_gene'] = summary.candidate_neighbour.where(summary.flag.isin(['black','red','amber']))
    summary['coverage'] = np.select(
        [summary.reason.eq('no_neighbour_in_window'), summary.n_candidates.eq(0) & ~mapped,
         summary.n_evaluable.eq(0), summary.n_contrast_evaluable.eq(summary.n_candidates) &
         summary.n_ratio_evaluable.eq(summary.n_candidates)],
        ['no_candidates','unknown_locus','none','complete'], default='partial')
    summary['action'] = summary.flag.map(ACTION)
    return summary, ordered.drop(columns=['rank','within'])


def attach_dataset_values(summary, pairs, rows, screen):
    """Attach the local measurements for inspection without changing any flag."""
    if screen not in set(rows.dataset):
        raise ValueError(f'Unknown atlas screen: {screen}')
    names = ['status','within','lfc','self_lfc','trans_matched','transcript_distance_bp',
             'target_fraction_loss','neighbour_fraction_loss','fractional_kd_ratio','signed_matched_log2_ratio','ratio_status']
    local = rows.loc[rows.dataset.eq(screen), KEY + names].rename(columns={c:'screen_'+c for c in names})
    pairs = pairs.merge(local, on=KEY, how='left', validate='one_to_one')
    hit_keys = {'target_id':'resolved_target_id', 'gene_id':'candidate_neighbour_id'}
    summary = summary.merge(local.rename(columns=hit_keys), on=list(hit_keys.values()),
                            how='left', validate='many_to_one')
    summary['screen'] = screen
    pairs['screen'] = screen
    return summary, pairs
