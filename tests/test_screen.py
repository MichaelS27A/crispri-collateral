import numpy as np
import pandas as pd
import pytest

from crispri_collateral import annotate_screen, pool, annotate


def setup_data():
    genes = pd.DataFrame({'gene_symbol':['C1orfX','Adjacent','Distal','NoPair','AtlasOnlyGap'],
        'gene_id':['A.2','B.1','C.1','L.1','D.1'], 'chrom':['1','1','1','2','1'],
        'strand':['+']*5, 'tss':[10000,10500,22000,40,90000]})
    atlas = pd.DataFrame([
        ('S','C1ORFX','DISTAL','A','C','measurable',True,-.50,9000),
        ('S','C1ORFX','Adjacent','A','B','not_expressed',True,-2.,400),
        ('S','C1ORFX','AtlasOnlyGap','A','D','measurable',True,-.70,3000),
        ('OTHER','C1ORFX','DISTAL','A','C','measurable',True,2.,8000)],
        columns=['dataset','target','gene','target_id','gene_id','status','measurement_within_50kb','trans_matched','transcript_distance_bp'])
    atlas['chrom'] = '1'
    return genes, atlas


def test_all_candidates_one_screen_and_higher_priority_geometry():
    g,a=setup_data(); hits=pd.DataFrame({'target':['c1orfx','A.2','missing','NoPair']})
    h,p=annotate_screen(hits,g,a,'S'); assert list(h.target)==list(hits.target)
    assert list(h.flag)==['red','red','grey','green']
    assert list(h.reason[-2:])==['gene_not_found','no_neighbour_in_window']
    assert list(h.n_meeting_repression_threshold)==[2,2,0,0]
    p=p.set_index('gene_id'); assert p.loc['C','flag']=='amber' and p.loc['D','flag']=='amber'
    assert pd.isna(p.loc['D','gene_tss_gap_bp']) and not p.loc['B','screen_measurable']
    assert len(p)==3


def test_intervals_required_and_all_neighbours_must_be_covered():
    g,a=setup_data();g=g[g.gene_id.isin(['A.2','C.1','D.1'])];a=a[a.gene_id!='B'].copy()
    a['trans_matched']=.02;a['contrast_ci95_low']=-.04;a['contrast_ci95_high']=.09;a['n_independent_replicates']=3
    hits=pd.DataFrame({'target':['C1orfX']})
    assert annotate_screen(hits,g,a,'S')[0].flag.iat[0]=='green'
    a.loc[a.gene_id=='D','contrast_ci95_low']=-.5
    assert annotate_screen(hits,g,a,'S')[0].flag.iat[0]=='grey'
    a.loc[a.dataset=='S','trans_matched']=-.6
    assert annotate_screen(hits,g,a,'S')[0].flag.iat[0]=='amber'
    a['measurement_within_50kb']=False
    assert annotate_screen(hits,g,a,'S')[0].flag.iat[0]=='grey'


def test_legacy_alias_and_ambiguous_loci():
    g,a=setup_data(); g=pd.concat([g,g.iloc[:1].assign(gene_id='OTHER_LOCUS',chrom='3')]);
    aliases=pd.DataFrame([['old_name','stable_gene_id','C.1'],['ambig_old','ambiguous_legacy_symbol',None]],columns=['legacy_symbol','mapping_method','v43_gene_id'])
    h,_=annotate_screen(pd.DataFrame({'gene':['C1orfX','old_name','ambig_old']}),g,a,'S',aliases=aliases)
    assert h.identifier_status.tolist()==['ambiguous_identifier','resolved_symbol','ambiguous_identifier']
    assert h.resolved_target_id.iat[1]=='C'


def test_wrong_screen_and_duplicate_pairs_are_rejected():
    g,a=setup_data(); h=pd.DataFrame({'target':['C1orfX']})
    with pytest.raises(ValueError,match='Unknown atlas screen'):annotate_screen(h,g,a,'typo')
    with pytest.raises(ValueError,match='Duplicate directed'):annotate_screen(h,g,pd.concat([a,a.iloc[:1]]),'S')


def test_pooled_green_requires_precision_and_counts_only_valid_datasets():
    g,a=setup_data();g=g[g.gene_id.isin(['A.2','C.1'])];hits=pd.DataFrame({'target':['C1orfX','unknown']})
    e=pd.DataFrame({'target_gene':['C1orfX']*4,'neighbour_gene':['Distal']*4,'dataset':list('wxyz'), 'effect':[0,0,0,-1.], 'effect_se':[1.,1.,1.,np.nan]})
    result=pool(e).iloc[0]; assert result.k==3 and result.n_below==0
    h,_=annotate(hits,g,e); assert list(h.flag)==['grey','grey'] and h.reason.iat[1]=='gene_not_found'
    with pytest.raises(ValueError,match='independent dataset'): pool(pd.concat([e,e.iloc[:1]]))
