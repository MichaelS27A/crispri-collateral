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
    atlas['self_lfc'] = -1.5
    atlas['lfc'] = atlas.trans_matched
    groups = {'X':'X','T1':'T','T2':'T','M':'M','Y':'Y'}
    _, ref = pair_reference(genes,atlas,groups)
    row = ref.iloc[0]
    assert row.n_contexts == 2 and row.n_datasets == 3
    assert row.aggregate_contrast == pytest.approx(-.5)
    assert set(row.datasets.split(',')) == {'X','T1','T2'}
    with pytest.raises(ValueError, match='Multiple measurements'):
        pair_reference(genes,pd.concat([atlas,atlas.iloc[:1]]),groups)


def test_ratio_is_mean_of_fractional_kd_ratios_not_ratio_of_means():
    import numpy as np
    from crispri_collateral.aggregate import prepare_measurements, summarise_measurements
    genes = pd.DataFrame({'gene_symbol':['A','B'], 'gene_id':['A','B'], 'chrom':['1','1']})
    targets = [.5,.875,.02,0.,-.1]; neighbours = [.40,.35,.60,.60,.60]
    a = pd.DataFrame({'dataset':list('VWXYZ'),'target_id':'A','gene_id':'B','target':'A','gene':'B','chrom':'1',
        'status':'measurable','measurement_within_50kb':True,'self_lfc':np.log2(1-np.array(targets)),
        'lfc':np.log2(1-np.array(neighbours)),'trans_matched':[-.1,-.3,-1.,-.6,-.7]})
    _, rows=prepare_measurements(genes,a,.5)
    assert rows.ratio_status.tolist()==['eligible','eligible','weak_target_kd','target_not_knocked_down','target_not_knocked_down']
    r=summarise_measurements(rows,{s:s for s in a.dataset}).iloc[0]
    assert r.mean_fractional_kd_ratio==pytest.approx((.8+.4)/2)
    assert r.aggregate_contrast==pytest.approx(-.54)
    assert (r.n_contexts,r.n_ratio_contexts)==(5,2)


def test_or_rule_boundaries_and_partial_coverage_green():
    from crispri_collateral.aggregate import annotate_reference
    targets=['abs','rel','both','equal','missing_data','close','lonely']; pairs=targets[:-1]
    genes=pd.DataFrame([(t,t,t,100_000,'+') for t in targets]+[(t+'_n',t+'_n',t,100_000+(700 if t=='close' else 10000),'-') for t in pairs]+[('unmeasured','unmeasured','equal',119000,'-')],columns=['gene_symbol','gid','chrom','tss','strand'])
    ref=pd.DataFrame({'target_id':pairs,'gene_id':[t+'_n' for t in pairs],'target':pairs,'gene':[t+'_n' for t in pairs],
        'chrom':pairs,'measurement_within_50kb':True,'n_contexts':[2,2,2,2,1,2],'n_datasets':[2,2,2,2,1,2],
        'n_ratio_contexts':[1,2,2,2,1,2],'n_ratio_datasets':[1,2,2,2,1,2],
        'aggregate_contrast':[-.5,-.1,-.6,-.49,-1.,-.6],'mean_fractional_kd_ratio':[.8,.51,.7,.5,.8,.7]})
    hits=pd.DataFrame({'target':targets+['bad']}); h,p=annotate_reference(hits,genes,ref,min_contexts=2)
    assert h.flag.tolist()==['red','red','red','green','grey','red','green','grey']
    assert h.trigger.iloc[:4].tolist()==['absolute','relative','both','none']
    assert h.n_candidates.iloc[3]==2 and h.n_evaluable.iloc[3]==1
    assert h.n_either.iloc[5]==1
    assert h.reason.iloc[-2:].tolist()==['no_neighbour_in_window','gene_not_found']
    assert h.coverage.iloc[3]=='partial'
    assert h.coverage.iloc[-2:].tolist()==['no_candidates','unknown_locus']


def test_same_neighbour_provenance_and_distance_boundaries():
    from crispri_collateral.aggregate import annotate_reference
    # Distant measured neighbour and unmeasured essential must stay separate.
    examples={'split':[('E',1800,None),('N',8000,-.6)],'inner':[('E',1000,None)],
              'outer':[('E',2000,-.1)],'out':[('E',2001,-.1)],
              'two':[('E',500,None),('E2',30000,-.6)],'both':[('E',900,-.5)],
              'far':[('E',50000,-.6)],'too_far':[('E',50001,-.6)],
              'missing':[('E',1001,None)],'other_close':[('N',1000,None)]}
    genes=[]; rows=[]; ess=[]
    for target,values in examples.items():
        genes.append((target,target,target,1,'+'))
        for name,gap,effect in values:
            gene=target+'_'+name
            genes.append((gene,gene,target,gap+1,'-'))
            if name.startswith('E'): ess.append(gene)
            if effect is not None:
                rows.append((target,gene,target,gene,target,gap<=50000,2,2,0,0,effect,float('nan')))
    genes=pd.DataFrame(genes,columns=['gene_symbol','gid','chrom','tss','strand'])
    ref=pd.DataFrame(rows,columns=['target_id','gene_id','target','gene','chrom','measurement_within_50kb',
                                   'n_contexts','n_datasets','n_ratio_contexts','n_ratio_datasets',
                                   'aggregate_contrast','mean_fractional_kd_ratio'])
    h,_=annotate_reference(pd.DataFrame({'target':list(examples)}),genes,ref,min_contexts=2,
                          essential=pd.DataFrame({'gene_symbol':ess,'scope':'common','essential':True}))
    h=h.set_index('target')
    assert h.flag.to_dict()==dict(split='red',inner='black',outer='amber',out='green',two='black',
                                  both='black',far='black',too_far='green',missing='amber',other_close='red')
    assert h.loc['split','driver_gene']=='split_N' and h.loc['split','nearest_essential_gene']=='split_E'
    assert h.loc['two','driver_gene']=='two_E2' and h.loc['two','evidence_basis']=='repression'
    assert h.loc['inner','evidence_basis']=='proximity' and h.loc['both','evidence_basis']=='proximity_and_repression'
    assert h.loc['outer','measurement_outcome']=='not_crossed' and h.loc['missing','measurement_outcome']=='not_evaluable'
    assert h.loc['inner','coverage']=='none' and pd.isna(h.loc['out','driver_gene'])


def test_attaching_screen_context_preserves_input_target_id_and_flags():
    from crispri_collateral.aggregate import attach_dataset_values
    s=pd.DataFrame({'target_id':['original'],'resolved_target_id':['A'],'candidate_neighbour_id':['B'],'flag':['amber']})
    p=pd.DataFrame({'target_id':['A'],'gene_id':['B']})
    m=p.assign(dataset='X',status='measurable',within=True,lfc=-.6,self_lfc=-1.1,trans_matched=-.7,
               transcript_distance_bp=5000,target_fraction_loss=.54,neighbour_fraction_loss=.34,
               fractional_kd_ratio=.63,signed_matched_log2_ratio=-.64,ratio_status='eligible')
    h,_=attach_dataset_values(s,p,m,'X'); assert h.target_id.iat[0]=='original'
    assert h.flag.iat[0]=='amber' and h.screen_fractional_kd_ratio.iat[0]==.63


def test_default_reference_counts_three_t_cell_conditions_separately():
    from crispri_collateral.aggregate import reference_groups
    groups=reference_groups(); assert len(groups)==len(set(groups.values()))==8
    assert all(groups[s]==s for s in ['TCELL_Rest','TCELL_Stim8hr','TCELL_Stim48hr'])
    assert len(reference_groups('five-lines'))==5
