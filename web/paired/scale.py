"""PowerLaw at N=1000. Reuse both operators, with no model requests."""
import json
import platform
import statistics
from tempfile import TemporaryDirectory
import subprocess
import sys
from pathlib import Path

import numpy as np
import scipy

web = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(web / 'refinement'))
from study import transport, step_case  # noqa: E402

def run(out, previous=None):
    out.mkdir(parents=True, exist_ok=True)
    info = dict(n=1000, python=platform.python_version(), numpy=np.__version__,
                scipy=scipy.__version__, workers=3, tasks={})
    # As for N<=64 allocate a fresh result per sweep. The independent binomial
    # check, file writes and comparison with the preceding archive are untimed.
    code = """
import {sweepStep} from './step.ts';
import {writeFileSync} from 'node:fs';
const sweep=()=>sweepStep(1000,new Float64Array(1e6));
for(let j=0;j<8;j++)sweep();
const samples=[];
let u;
for(let j=0;j<15;j++){
 const start=performance.now();
 u=sweep();
 samples.push(performance.now()-start);
}
writeFileSync(process.argv[1],new Uint8Array(u.buffer));
console.log(JSON.stringify({samples_ms:samples,node:process.version}));
"""
    with TemporaryDirectory(dir=out) as temp:
        raw=Path(temp)/'step-1000.f64'
        run=json.loads(subprocess.check_output(['node','--input-type=module','-e',code,str(raw.resolve())],cwd=web))
        data=np.fromfile(raw,dtype='<f8').reshape((1000,1000))
    stats, independent, _ = step_case(1000)
    if not np.array_equal(data,independent):
        raise ArithmeticError('step mismatch')
    run['median_ms']=statistics.median(run['samples_ms'])
    for k in ['rmse','max_abs','residual_inf','binomial_max_abs']:
        run[k]=stats[k]
    info['tasks']['step']=run
    samples=[]
    for k in range(8):
        stats,u,_,_ = transport(1000,3)
        if k:
            if not np.array_equal(u,initial):
                raise ArithmeticError('replication mismatch')
            samples.append(stats['seconds']*1000)
        else:
            initial=u.copy()
    info['tasks']['transport']=dict(samples_ms=samples, median_ms=statistics.median(samples),
         **{k:stats[k] for k in ['rmse','max_abs','residual_inf','relative_inf']})
    x = ((np.arange(1000)+.5)/1000)**2
    for task,key,field,exact in [
      ('step','pure_convection_step',data,50*(1+np.sign(x[:,None]-x[None,:]))),
      ('transport','convection_diffusion',u,x[None,:]-x[:,None]-.05)]:
        row=info['tasks'][task]
        if previous:
            old = np.load(previous / (key+'-1000.npy'),allow_pickle=False)
            row['prior_max_diff']=float(np.max(np.abs(field-old)))
            if not row['prior_max_diff']<1e-13:raise ArithmeticError('prior difference')
        np.savez_compressed(out/(task+'-1000.npz'),exact=exact,PowerLaw=field)
    (out/'scale.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    print(json.dumps(info,indent=2))

if __name__=='__main__':
    if len(sys.argv) not in (2,3):raise SystemExit('python3 -B paired/scale.py OUT [PREVIOUS_NPY_DIR]')
    run(*map(Path,sys.argv[1:]))
