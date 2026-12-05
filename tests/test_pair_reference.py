import pandas as pd
import pytest
from crispri_collateral.aggregate import pair_reference


def test_averages_datasets_within_context_before_averaging_contexts():
    genes = pd.DataFrame({'gene_symbol':['A','B'], 'gene_id':['A.1','B.2'], 'chrom':['1','1']})
    atlas = pd.DataFrame({'target_id':['A']*5,'gene_id':['B']*5,'target':['A']*5,'gene':['B']*5,
                          'chrom':['1']*5,'dataset':['X','T1','T2','M','Y'],
                          'status':['measurable']*3 + ['not_measurable','measurable'],
                          'measurement_within_50kb':[True,True,True,True,False],
                          'trans_matched':[-1., .2, -.2, -9., -8.]})
    groups = {'X':'X','T1':'T','T2':'T','M':'M','Y':'Y'}
    _, ref = pair_reference(genes,atlas,groups)
    row = ref.iloc[0]
    assert row.n_contexts == 2 and row.n_datasets == 3
    assert row.aggregate_contrast == pytest.approx(-.5)
    assert set(row.datasets.split(',')) == {'X','T1','T2'}
    with pytest.raises(ValueError, match='Multiple measurements'):
        pair_reference(genes,pd.concat([atlas,atlas.iloc[:1]]),groups)
