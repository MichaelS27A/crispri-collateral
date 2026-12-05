"""Across-dataset reference for a directed target–neighbour pair."""
import numpy as np
import pandas as pd

from .screen import _bool, _normalise_loci

KEY = ['target_id', 'gene_id']


def pair_reference(genes, atlas, dataset_groups):
    """Mean of available group means; each dataset contributes at most once per pair.

    dataset_groups maps selected source dataset names to contexts. Datasets with
    the same context receive equal weight within it. Absent measurements remain
    absent. The candidate inventory is retained independently of evaluability.
    """
    if not dataset_groups or (set(dataset_groups) - set(atlas.dataset)):
        raise ValueError('Provide nonempty dataset groups from the atlas')
    genes, rows = _normalise_loci(genes, atlas.loc[atlas.dataset.isin(dataset_groups)])
    if rows.duplicated(KEY + ['dataset']).any():
        raise ValueError('Multiple measurements of a directed pair in one dataset')
    rows['within'] = _bool(rows.measurement_within_50kb)
    rows['value'] = pd.to_numeric(rows.trans_matched, errors='raise')
    rows['context'] = rows.dataset.map(dataset_groups)
    group = rows.groupby(KEY, sort=False)
    ref = group.agg(target=('target','first'), gene=('gene','first'), chrom=('chrom','first'),
                    measurement_within_50kb=('within','any'))
    measured = rows.loc[rows.within & rows.status.eq('measurable') & np.isfinite(rows.value)]
    contexts = measured.groupby(KEY + ['context'], sort=False).value.mean()
    means = contexts.groupby(level=KEY).agg(['mean','size']).rename(columns={'mean':'aggregate_contrast','size':'n_contexts'})
    ref = ref.join(means).join(measured.groupby(KEY).dataset.agg(['size', ','.join]).rename(columns={'size':'n_datasets', 'join':'datasets'}))
    ref['n_contexts'] = ref.n_contexts.fillna(0).astype(int)
    ref['n_datasets'] = ref.n_datasets.fillna(0).astype(int)
    return genes, ref.reset_index()
