"""Apply a multi-context reference to the original energy and Mixscape hit lists.

Kept as a record of the analysis. The frozen input hit lists are not in this repository.
"""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from crispri_collateral import __version__
from crispri_collateral.aggregate import (CLOSE_BP, ESSENTIAL_CAUTION_BP, annotate_reference, attach_dataset_values, prepare_measurements,
                                         reference_groups, summarise_measurements)
from crispri_collateral.cli import DATA, _read
from rerun_screen_hits import COLOURS, METHODS, digest


def run(source, prior, dest, reference, min_target_kd, min_contexts):
    source, prior = source.resolve(), prior.resolve()
    inputs = dict(line.split('  ',1)[::-1] for line in (source/'checks/output_sha256.txt').read_text().splitlines())
    old = json.loads((prior/'receipt.json').read_text()); groups = reference_groups(reference)
    atlas = _read(DATA/'pairs_by_screen.tsv.gz'); screens = sorted(atlas.dataset.unique())
    genes, rows = prepare_measurements(_read(DATA/'gene_tss.tsv.gz'), atlas, min_target_kd)
    ref = summarise_measurements(rows, groups)
    rows['reference_context'] = rows.dataset.map(groups)
    frozen = {}; prior_flags = {}; hashes = {}
    for ds in screens:
        for m in METHODS:
            src=f'{ds}/{m}/hits.tsv'; prev=f'{ds}/{m}_hits.tsv.gz'
            for path, expected in [(source/src,inputs[src]), (prior/prev,old['outputs'][prev])]:
                h=digest(path)
                if h!=expected: raise ValueError(f'Frozen source changed: {path}')
                hashes[str(path)]=h
            frozen[ds,m]=_read(source/src)
            last = _read(prior/prev)
            if 'original_geometry_flag' in last:
                previous = last[['target','flag','previous_screen_flag','original_geometry_flag']]
            else:
                previous = last[['target','flag','previous_flag']].rename(columns={'previous_flag':'original_geometry_flag'})
                previous = previous.assign(previous_screen_flag=previous.flag)
            prior_flags[ds,m] = previous.rename(columns={'flag':'previous_flag'})
    unique=pd.concat([f[['target']] for f in frozen.values()],ignore_index=True).drop_duplicates()
    h,p=annotate_reference(unique,genes,ref,min_contexts=min_contexts,
                           essential=_read(DATA/'common_essential.tsv'),aliases=_read(DATA/'legacy_symbol_map.tsv.gz'))
    dest.mkdir(parents=True,exist_ok=False)
    rows.to_csv(dest/'per_dataset_pair_ratios.tsv.gz',sep='\t',index=False)
    ref.to_csv(dest/'pair_reference.tsv.gz',sep='\t',index=False)
    all_hits=[]; stats=[]
    for ds in screens:
        folder=dest/ds; folder.mkdir()
        names=set().union(*(set(frozen[ds,m].target) for m in METHODS)); subset=h[h.target.isin(names)]
        by_screen,pairs=attach_dataset_values(subset,p[p.target_id.isin(subset.resolved_target_id.dropna())],rows,ds)
        pairs.to_csv(folder/'all_candidate_pairs.tsv.gz',sep='\t',index=False)
        for m in METHODS:
            f=frozen[ds,m]; flags=f.merge(by_screen,on='target',how='left',validate='one_to_one').merge(
                prior_flags[ds,m],on='target',how='left',validate='one_to_one')
            if not flags.target.equals(f.target) or not flags.flag.isin(COLOURS).all() or flags.previous_flag.isna().any():
                raise ValueError(f'Missing or reordered hits: {ds}/{m}')
            flags.insert(0,'hit_list',m); flags.to_csv(folder/f'{m}_hits.tsv.gz',sep='\t',index=False)
            all_hits.append(flags); co=flags.flag.value_counts(); a=flags.n_absolute.gt(0); r=flags.n_relative.gt(0)
            stats.append(dict(screen=ds,hit_list=m,hits=len(flags),**{c:int(co.get(c,0)) for c in COLOURS},
                absolute_only=int((a & ~r).sum()),relative_only=int((r & ~a).sum()),both_metrics=int((a & r).sum()),
                any_criterion=int((a|r).sum()),green_no_neighbour=int(flags.reason.eq('no_neighbour_in_window').sum())))
        print('Verified',ds,flush=True)
    table=pd.concat(all_hits,ignore_index=True);table.to_csv(dest/'all_hit_reviews.tsv.gz',sep='\t',index=False)
    stats = pd.DataFrame(stats)
    stats.to_csv(dest/'screen_summary.tsv',sep='\t',index=False)
    stats.drop(columns='screen').groupby('hit_list').sum().to_csv(dest/'method_summary.tsv',sep='\t')
    table.groupby(['hit_list','flag','reason']).size().to_csv(dest/'flag_reasons.tsv',sep='\t',header=['n'])
    table.groupby(['screen','hit_list','flag','evidence_basis','measurement_outcome']).size().to_csv(dest/'flag_basis.tsv',sep='\t',header=['n'])
    table.groupby(['screen','hit_list','previous_flag','flag']).size().to_csv(dest/'flag_transitions.tsv',sep='\t',header=['n'])
    (dest/'receipt.json').write_text(json.dumps(dict(package_version=__version__,
        commit=subprocess.check_output(['git','-C',str(ROOT),'rev-parse','HEAD'],text=True).strip(),
        groups=groups, min_target_fractional_kd_for_ratio=min_target_kd,minimum_contexts_per_metric=min_contexts,
        absolute_cutoff='mean matched contrast <= -0.5',relative_cutoff='mean of within-perturbation fractional KD ratios > 0.5',
        proximity_bp=CLOSE_BP, essential_caution_bp=ESSENTIAL_CAUTION_BP,prior_directory=str(prior),
        prior_commit=old['commit'], prior_receipt_sha256=digest(prior/'receipt.json'),
        python=sys.version, pandas=pd.__version__, numpy=np.__version__,slurm_job=os.environ.get('SLURM_JOB_ID'),
        frozen_inputs=hashes,reference_sha256={p.name:digest(p) for p in (DATA/'pairs_by_screen.tsv.gz',DATA/'gene_tss.tsv.gz',DATA/'legacy_symbol_map.tsv.gz',DATA/'common_essential.tsv')},
        outputs={str(p.relative_to(dest)):digest(p) for p in sorted(dest.rglob('*.tsv*'))}),indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ('source','prior','dest'):parser.add_argument(arg,type=Path)
    parser.add_argument('--reference',choices=['all-eight','five-lines'],default='all-eight')
    parser.add_argument('--min-target-kd',type=float,default=.5)
    parser.add_argument('--min-contexts',type=int,default=2)
    run(**vars(parser.parse_args()))
