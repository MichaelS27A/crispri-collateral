import pandas as pd
from crispri_collateral import annotate, annotate_screen


def test_no_neighbour_requires_known_coordinates_in_both_paths():
    genes = pd.DataFrame({'gene_symbol':['MAPPED','NO_COORD'], 'gene_id':['E1','E2'],
                          'chrom':['1', None], 'strand':['+', '+'], 'tss':[1000, None]})
    hits = pd.DataFrame({'target':['MAPPED','NO_COORD','UNKNOWN']})
    atlas = pd.DataFrame([{'dataset':'Ref','target':'Other','target_id':'X','gene':'Else',
                           'gene_id':'Y','chrom':'2','measurement_within_50kb':True,
                           'status':'measurable','trans_matched':-1.,'transcript_distance_bp':20000}])
    for flags,_ in (annotate(hits, genes), annotate_screen(hits, genes, atlas, 'Ref')):
        assert flags.flag.tolist() == ['green','grey','grey']
        assert flags.reason.tolist() == ['no_neighbour_in_window','incomplete_target_annotation','gene_not_found']
