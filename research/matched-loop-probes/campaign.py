"""Freeze one direction from training, then stress-test it on fresh Wilson chains."""
from pathlib import Path
import copy,json,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
import numpy as np
from physical_loop_study import run_study,audit_direction

out=Path(sys.argv[1])
out.mkdir(parents=True,exist_ok=True)
cfg=json.loads(Path('examples/physical-loop-smoke.json').read_text())
cfg['sampling'].update(seed=47)
train=run_study(cfg)
direction=train['frozen_common_direction']['coefficients']
labels=train['feature_labels']
coef=np.array([direction[x] for x in labels])
summary=[]
for tag,opts in [('original',{}),
                 ('more-chains',dict(seed=8047,chains=16,sweeps=24,burn=12,thin=2)),
                 ('longer-burn',dict(seed=18047,chains=24,sweeps=72,burn=48,thin=3)),
                 ('independent-repeat',dict(seed=28047,chains=24,sweeps=72,burn=48,thin=3))]:
    trial=copy.deepcopy(cfg)
    trial['sampling'].update(opts)
    report=run_study(trial) if opts else train
    assert report['feature_labels']==labels
    # For fresh seeds every chain is independent of direction selection.
    # On the original seed only the original holdout half is independent.
    records=[g['chain_records'][(len(g['chain_records'])//2 if not opts else 0):]
             for g in report['grids']]
    out_rows=[audit_direction(r,coef,report["plan"]["q"],report["plan"]["error_multiplier"])
              for r in records]
    # Gaps between hot/cold chain means are diagnostics, not bias bounds.
    differences=[]
    for rec in records:
        starts={key:np.array([x['raw_mean'] for x in rec if x['start']==key])@coef
                for key in ('hot','cold')}
        differences.append(float(starts['hot'].mean()-starts['cold'].mean()))
    (out/(tag+'.json')).write_text(json.dumps(report,indent=2,allow_nan=False))
    summary.append(dict(probe=tag,sites_sweeps=report['plan']['total_site_sweeps'],
                        frozen_direction_audit=out_rows,hot_minus_cold_projected_means=differences))
    print(tag,[(r['holdout_chains'],r['holdout_ratio'],r['contrast_sensitivity_range'],r['status']) for r in out_rows],flush=True)
(out/'frozen-summary.json').write_text(json.dumps(dict(coefficient_map=direction,studies=summary),indent=2))
