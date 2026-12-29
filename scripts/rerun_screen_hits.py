"""Re-annotate frozen per-screen hit lists; verify inputs and compare flags by target.

Kept as a record of the analysis. The frozen input hit lists are not in this repository.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from crispri_collateral import __version__, annotate_screen
from crispri_collateral.cli import DATA, _read

METHODS = ('energy', 'mixscape', 'mixscape_full')
COLOURS = ('black', 'red', 'amber', 'grey', 'green')


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for data in iter(lambda: f.read(1 << 20), b''):
            h.update(data)
    return h.hexdigest()


def run(source, dest):
    manifest = dict(line.split('  ', 1)[::-1] for line in (source/'checks/output_sha256.txt').read_text().splitlines())
    atlas = _read(DATA/'pairs_by_screen.tsv.gz')
    genes = _read(DATA/'gene_tss.tsv.gz')
    aliases = _read(DATA/'legacy_symbol_map.tsv.gz')
    essential = _read(DATA/'common_essential.tsv')
    screens = sorted(atlas.dataset.unique())
    expected = {f'{ds}/{m}/hits.tsv' for ds in screens for m in METHODS}
    actual = {p.relative_to(source).as_posix() for p in source.glob('*/*/hits.tsv')}
    if actual != expected:
        raise ValueError(f'Input inventory differs: {actual ^ expected}')
    inputs = {p:digest(source/p) for p in sorted(expected | {p.replace('/hits.tsv','/package_flags.tsv') for p in expected})}
    if any(manifest.get(k) != v for k,v in inputs.items()):
        raise ValueError('Frozen hit lists or original flag outputs changed')
    dest.mkdir(exist_ok=False, parents=True)
    totals, transitions, combined = [], [], []
    for screen in screens:
        by_method = {m:_read(source/screen/m/'hits.tsv') for m in METHODS}
        unique = pd.concat([f[['target']] for f in by_method.values()]).drop_duplicates()
        flags, pairs = annotate_screen(unique, genes, atlas, screen, essential, aliases)
        folder = dest/screen
        folder.mkdir()
        pairs.to_csv(folder/'all_candidate_pairs.tsv.gz', sep='\t', index=False)
        for m, original in by_method.items():
            previous = _read(source/screen/m/'package_flags.tsv')[['target','flag']].rename(columns={'flag':'previous_flag'})
            new = original.merge(flags,on='target',how='left',validate='one_to_one').merge(previous,on='target',validate='one_to_one')
            if not new.target.equals(original.target) or not new.flag.isin(COLOURS).all():
                raise ValueError(f'Hit identity, order or coverage changed in {screen}/{m}')
            new.insert(0,'hit_list',m)
            new.to_csv(folder/f'{m}_hits.tsv.gz',sep='\t',index=False)
            combined.append(new)
            transitions.append(new.groupby(['screen','hit_list','previous_flag','flag']).size().rename('n').reset_index())
            counts = new.flag.value_counts()
            totals.append(dict(screen=screen,hit_list=m,hits=len(new),**{c:int(counts.get(c,0)) for c in COLOURS},
                any_neighbour_meets_repression_threshold=int(new.n_meeting_repression_threshold.gt(0).sum()),
                any_measurable_neighbour=int(new.n_measurable.gt(0).sum())))
        print('Verified', screen, [len(f) for f in by_method.values()], flush=True)
    table = pd.concat(combined, ignore_index=True)
    table.to_csv(dest/'all_hit_reviews.tsv.gz',sep='\t',index=False)
    pd.DataFrame(totals).to_csv(dest/'screen_summary.tsv',sep='\t',index=False)
    pd.concat(transitions).to_csv(dest/'flag_transitions.tsv',sep='\t',index=False)
    table.groupby(['hit_list','flag','reason']).size().to_csv(dest/'flag_reasons.tsv',sep='\t',header=['n'])
    (dest/'receipt.json').write_text(json.dumps(dict(package_version=__version__,
        commit=subprocess.check_output(['git','-C',str(ROOT),'rev-parse','HEAD'],text=True).strip(),
        python=sys.version, pandas=pd.__version__, numpy=np.__version__, scipy=scipy.__version__,slurm_job=os.environ.get('SLURM_JOB_ID'),
        source=str(source.resolve()), inputs=inputs, reference_sha256={p.name:digest(p) for p in
        [DATA/'pairs_by_screen.tsv.gz',DATA/'gene_tss.tsv.gz',DATA/'legacy_symbol_map.tsv.gz',DATA/'common_essential.tsv']},
        outputs={str(p.relative_to(dest)):digest(p) for p in sorted(dest.rglob('*.tsv*'))}),indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('previous_run',type=Path);parser.add_argument('new_output',type=Path)
    args=parser.parse_args();run(args.previous_run,args.new_output)
