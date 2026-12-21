"""Reproduce the selected public verification suite locally, one at a time."""
from pathlib import Path
import sys
import os
import subprocess
import difflib

base=Path(__file__).resolve().parent.parent
env=dict(os.environ)
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS',
            'VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    env[key]='1'

checks=[
 ('extremal','normalization','records/normalization'),
 ('reconciliation','trace_checks','trace'),
 ('mixtures','large_checks','large'),
 ('mellin','endpoint_checks','endpoints'),
 ('curvature','transition_checks','transitions'),
 ('shattering','review_checks','review'),
 ('lattice','range_checks','ranges'),
 ('lattice','joint_checks','joint'),
 ('lattice','price_checks','price'),
 ('drift','check','checks')]
certificates=[
 ('curvature','independent_cert','independent'),
 ('mixtures','tilt_cert','tilted')]

def replay(folder,script,record):
    cmd=[sys.executable,'-B','-W','error',script+'.py']
    p=subprocess.run(cmd,cwd=base/folder,env=env,stdout=subprocess.PIPE)
    if p.returncode:print(p.stdout.decode(),flush=True)
    p.check_returncode()
    f=base/folder/(record+'.txt')
    if p.stdout!=f.read_bytes():
        print(''.join(difflib.unified_diff(f.read_text().splitlines(True),
                                          p.stdout.decode().splitlines(True))))
        raise ValueError('record mismatch in '+script)
    print('OK',folder+'/'+script,flush=True)

if __name__=='__main__':
    if sys.argv[1:] not in ([],['--certificates']):
        raise SystemExit('only --certificates is supported')
    records='fiber band transfer noise boolean width sharp power cell'.split()
    jobs=[('principal',s+'_checks',s) for s in records]+checks
    extra='dual projection chain price exception three shifted stability'.split()
    jobs=[('conductance',s+'_checks',s) for s in extra]+[('conductance','shift_certificate','shift')]+jobs
    seq='regular cutoff window heat obstruction entropy'.split()
    jobs=[('leveled',s+'_checks',s) for s in seq]+jobs
    jobs=[('collars',s+'_checks',s) for s in 'rounding direct errors heat local matrix deletion period'.split()]+jobs
    jobs=[('arrivals',s+'_checks',s) for s in 'flow mark adaptive obstruction width prefix excursion policy collision'.split()]+jobs
    jobs=[('spacings',s+'_checks',s) for s in 'gaps local mask budget tilt pivot dimension parity edit'.split()]+jobs
    jobs=[('grouping',s+'_checks',s) for s in 'subset group regular observe prices moment correlation fibers'.split()]+jobs
    jobs=[('replacements',s+'_checks',s) for s in 'blocks integer growth window cover pairs threshold cutoff kernel challenge'.split()]+jobs
    jobs=[('forcing',s+'_checks',s) for s in 'reset switch clipping coarea profile separation distance fixed markers transfer localization repair logarithm addition'.split()]+jobs
    jobs=[('interior',s+'_checks',s) for s in 'boundary curvature generator averaging cutoff rounding controls obstruction lookup rate'.split()]+jobs
    if len(sys.argv)>1:jobs.extend(certificates)
    for job in jobs:replay(*job)
    print('PASS.',len(jobs),'records reproduced sequentially.')
