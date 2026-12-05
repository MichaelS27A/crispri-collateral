"""Join measured screen contrasts to candidate pairs before ranking flags."""
from collections import defaultdict
import re

import numpy as np
import pandas as pd

from .core import (ACTION, AMBER_EFFECT, CLOSE_BP, GREEN_MIN_K, SEVERITY,
                   essential_set, neighbour_pairs)


def _id(value):
    return re.sub(r'\.\d+(?=_PAR_Y$|$)', '', str(value).strip())


def _bool(series):
    values = series.astype('string').str.lower()
    if not values.dropna().isin(['true', 'false', '0', '1']).all():
        raise ValueError(f'Invalid boolean value in {series.name}')
    return values.isin(['true', '1'])


def _normalise_loci(genes, rows):
    """Keep PAR copies distinct before grouping or resolving identifiers."""
    genes = genes.copy()
    if 'gene_id' not in genes:
        raise ValueError('Screen mode requires gene_id in the gene annotation')
    if genes.gene_id.isna().any():
        raise ValueError('Missing gene ID in annotation')
    genes['gid'] = genes.gene_id.map(_id)
    if genes.gid.duplicated().any():
        raise ValueError('Annotation contains duplicate gene loci')
    g = genes.set_index('gid')
    a = rows.copy()
    for key in ['target_id', 'gene_id']:
        if a[key].isna().any():
            raise ValueError(f'Missing atlas {key}')
        a[key] = a[key].map(_id)
        # GENCODE represents the Y pseudoautosomal copy separately.
        y_copy = a[key] + '_PAR_Y'
        use_y = y_copy.isin(g.index) & a.chrom.astype(str).isin(['Y', 'chrY'])
        a.loc[use_y, key] = y_copy[use_y]
    return genes, a


def _candidate_inventory(hits, genes, a, aliases=None, gene_column=None):
    """Map input labels and join annotation and atlas candidates by directed locus ID."""
    col = gene_column or next((c for c in ('gene', 'gene_symbol', 'target', 'target_gene', 'symbol') if c in hits), None)
    if col is None:
        raise ValueError('No target gene column in hit list')
    g = genes.set_index('gid')
    if a.duplicated(['target_id','gene_id']).any():
        raise ValueError('Duplicate directed locus pair in atlas inventory')
    ids = defaultdict(set)
    def register(label, gid):
        if pd.notna(label) and pd.notna(gid):
            ids[str(label).strip().casefold()].add(gid)
    for row in genes.itertuples():
        register(row.gene_symbol, row.gid)
    for symbol, key in [('target','target_id'), ('gene','gene_id')]:
        for name, gid in a[[symbol,key]].drop_duplicates().itertuples(index=False, name=None):
            register(name, gid)
    ambiguous_aliases = set()
    if aliases is not None:
        for r in aliases.itertuples():
            if r.mapping_method == 'ambiguous_legacy_symbol':
                ambiguous_aliases.add(str(r.legacy_symbol).strip().casefold())
            elif pd.notna(r.v43_gene_id):
                register(r.legacy_symbol, _id(r.v43_gene_id))
    known = set(g.index) | set(a.target_id) | set(a.gene_id)
    def resolve(raw):
        s = str(raw).strip()
        if _id(s) in known:
            return _id(s), 'resolved_id'
        matches = ids.get(s.casefold(), set())
        if len(matches) > 1 or s.casefold() in ambiguous_aliases:
            return None, 'ambiguous_identifier'
        if not matches:
            return None, 'gene_not_found'
        gid = next(iter(matches))
        return gid, 'resolved_symbol' if gid in g.index else 'atlas_only_identifier'
    summary = hits.copy()
    resolved = {v:resolve(v) for v in hits[col].unique()}
    summary['resolved_target_id'] = hits[col].map({v:r[0] for v,r in resolved.items()})
    summary['identifier_status'] = hits[col].map({v:r[1] for v,r in resolved.items()})
    wanted = set(summary.resolved_target_id.dropna())
    geo = neighbour_pairs(genes.assign(gene_symbol=genes.gid)).rename(columns={
        'target_gene':'target_id','neighbour_gene':'gene_id','distance_bp':'gene_tss_gap_bp'})
    geo = geo.loc[geo.target_id.isin(wanted)]
    key = ['target_id','gene_id']
    a = a[a.target_id.isin(wanted) & a.target_id.ne(a.gene_id)].copy()
    a['within'] = _bool(a.measurement_within_50kb)
    # An outside-window atlas row may document a known geometry pair, but must
    # never introduce a new candidate or qualify that contrast for an orange call.
    candidates = pd.concat([geo[key],a.loc[a.within,key]]).drop_duplicates()
    pairs = candidates.merge(geo, how='left', on=key, validate='one_to_one').merge(
        a, how='left', on=key, validate='one_to_one', suffixes=('_annotation','_atlas'))
    return summary, pairs, g


def annotate_screen(hits, genes, atlas, screen, essential=None, aliases=None, gene_column=None):
    """One row per input and per directed candidate using only the selected screen."""
    if screen not in set(atlas.dataset):
        raise ValueError(f'Unknown atlas screen: {screen}')
    genes, a = _normalise_loci(genes, atlas.loc[atlas.dataset.eq(screen)])
    summary, pairs, g = _candidate_inventory(hits, genes, a, aliases, gene_column)
    pairs['screen'] = screen
    pairs['target_gene'] = pairs.target_id.map(g.gene_symbol).combine_first(pairs.target)
    pairs['neighbour_gene'] = pairs.gene_id.map(g.gene_symbol).combine_first(pairs.gene)
    pairs['essential'] = pairs.neighbour_gene.isin(essential_set(essential, screen))
    observed = pd.to_numeric(pairs.trans_matched, errors='raise')
    eligible = pairs.status.eq('measurable') & pairs.within.eq(True) & np.isfinite(observed)
    pairs['screen_contrast'] = observed.where(eligible)
    pairs['screen_measurable'] = eligible
    close = pairs.gene_tss_gap_bp.le(CLOSE_BP)
    orange = eligible & observed.le(AMBER_EFFECT)
    # Optional independent biological replicate information. The shipped atlas
    # has none. A conditional counting variance or a null SD is not a CI here.
    green = pd.Series(False, index=pairs.index)
    ci_cols = {'contrast_ci95_low','contrast_ci95_high','n_independent_replicates'}
    if ci_cols.intersection(a.columns):
        if not ci_cols.issubset(a.columns):
            raise ValueError(f'Screen intervals require all fields: {sorted(ci_cols)}')
        lo, hi, n = (pd.to_numeric(pairs[c],errors='raise') for c in
                     ('contrast_ci95_low','contrast_ci95_high','n_independent_replicates'))
        valid = np.isfinite(lo) & np.isfinite(hi) & np.isfinite(n) & lo.le(observed) & hi.ge(observed) & n.ge(GREEN_MIN_K) & n.mod(1).eq(0)
        green = eligible & valid & lo.gt(AMBER_EFFECT)
    pairs['flag'] = np.select([close & pairs.essential, close, orange, green],
                              ['black','red','amber','green'], default='grey')
    pairs['reason'] = np.select([close & pairs.essential, close, orange, green, eligible],
        ['close_common_essential','close_neighbour','same_screen_repression','screen_interval_excludes_repression','repression_not_ruled_out'],
        default='no_eligible_screen_measurement')
    # Keep evidence visible even if a red/black geometry flag outranks amber.
    pairs['meets_screen_repression_threshold'] = orange
    pairs['rank'] = pairs.flag.map(SEVERITY)
    ordered = pairs.sort_values(['rank','screen_contrast','gene_tss_gap_bp','gene_id'],
                                ascending=[False,True,True,True],na_position='last')
    best = ordered.drop_duplicates('target_id').set_index('target_id')
    for dst,src in [('flag','flag'),('reason','reason'),('candidate_neighbour','neighbour_gene'),('candidate_neighbour_id','gene_id'),('gene_tss_gap_bp','gene_tss_gap_bp'),('guide_to_transcript_tss_bp','transcript_distance_bp'),('screen_contrast','screen_contrast')]:
        summary[dst] = summary.resolved_target_id.map(best[src])
    counts = pairs.groupby('target_id').agg(n_candidates=('gene_id','size'),n_measurable=('screen_measurable','sum'),n_meeting_repression_threshold=('meets_screen_repression_threshold','sum'))
    for column in counts:
        summary[column] = summary.resolved_target_id.map(counts[column]).fillna(0).astype(int)
    summary['reason'] = summary.reason.astype('object')
    summary['flag'] = summary.flag.astype('object')
    missing = summary.flag.isna()
    summary.loc[missing,'reason'] = np.where(summary.loc[missing,'resolved_target_id'].isna(),
        summary.loc[missing,'identifier_status'], 'no_neighbour_in_window')
    summary.loc[missing,'flag'] = 'grey'
    mapped = g.index[g.chrom.notna() & pd.to_numeric(g.tss, errors='coerce').notna()]
    summary.loc[missing & summary.resolved_target_id.isin(mapped), 'flag'] = 'green'
    unknown_geometry = ~summary.resolved_target_id.isin(mapped) & summary.resolved_target_id.notna()
    summary.loc[unknown_geometry & (missing | summary.flag.eq('green')), ['flag','reason']] = ['grey','incomplete_target_annotation']
    summary['action'] = summary.flag.map(ACTION)
    summary['screen'] = screen
    return summary, ordered.drop(columns=['rank','within'])
