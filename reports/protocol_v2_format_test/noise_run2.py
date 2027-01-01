import sys,time; sys.path[:0]=['experiments/protocol_v2']
from pathlib import Path; import run, pandas as pd
N=Path('/tmp/claude-0/s/969546161482/scratchpad/p3/noise2'); t=time.time()
if sys.argv[1]=='run':
    genes,samples,c=run.design(); out=run.analyze(N)
    print({k:v.shape for k,v in out.items()}); print(out['h1_scale'][[x for x in out['h1_scale'] if 'gene' in x or 'coverage' in x]].to_string())
    print(out['h1_residual'][['role','healthy_data','healthy_people']].to_string() if 'healthy_people' in out['h1_residual'] else out['h1_residual'].columns.tolist())
    print(out['marker_direction'][['dataset','gene','status']].to_string())
else:
    import run_other as o; from run_analysis import Data
    cfg=o.settings(); fam=cfg['secondary_family']; cfg['classifier']={'repeats':1,'permutations':4}
    tests={n:0.5 for n in fam if 'healthy difference' in n or n.startswith('marker')}
    out=o.analyze(N,Data(N,True),o.field_statistics(),tests,cfg); print({k:v.shape for k,v in out.items()}); print(out['secondary_family'].iloc[:,0].tolist())
print('seconds',round(time.time()-t))
