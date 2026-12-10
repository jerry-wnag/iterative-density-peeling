"""Fixed same-input comparison. Run from extracted package with prior source tree path argument.
Reconstruction hypotheses are not author's DVIOC. Parameter selection on archive occurs only after fits.
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from zipfile import ZipFile
from concurrent.futures import ProcessPoolExecutor
import itertools,sys,time,csv,io,hashlib,argparse
import numpy as np,pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score
from dvioc import Prepared
ROOT=Path(__file__).resolve().parent
SRC=ROOT.parent/'source'
# Freeze before IDP-suite scores: one calibration-selected interpretation; one literal interpretation.
# All 28 pairs across each of two interpretations; additional k variations at 3 paper settings.
G=(.05,.1,.22,.5,.8,1.2,2.)
L=(0.,.02,.6,6.)
VARS={'G':('gauss','greedy','grow'),'N':('gauss','component','nearest')}
CONFIGS=[]
for v in VARS:
    for g,l in itertools.product(G,L):CONFIGS.append((v,g,l,10))
    for g,l in ((.8,.02),(.22,6.),(.5,.02)):
        for k in (5,20):CONFIGS.append((v,g,l,k))
# Fixed pair from Jain and specialized ring setting from 2circlesnoise.
FIXED=('G',.8,.02,10)
RING=('G',.22,6.,10)

def jobs():
    sel=pd.read_csv(SRC/'support/grid_per_case.csv').query('method=="IDP" and config=="archive"').set_index('case').group.to_dict()
    for path,group in [('lidar/inputs/rings.zip',None),('lidar/inputs/deformed_shells.zip','shell'),('lidar/inputs/scans.zip','lidar12'),('lidar/fresh/inputs.zip','lidar8'),('support/fixtures.zip',None)]:
        p=SRC/path
        with ZipFile(p) as z:
            for m in z.namelist():
                if not m.endswith('.npz'):continue
                case=Path(m).stem;g=group or sel.get(case)
                if g is None or ('fixtures' in path and g not in ('single','cd4cd8')):continue
                yield (p,m,g,case)
    for p in sorted((SRC/'flow/external/cases').glob('*.npz')):
        yield (p,None,'external_'+p.stem.split('__')[-1],p.stem)

def score(y,p):
    y=np.ravel(y);p=np.ravel(p)
    a,yi,c=np.unique(y,return_inverse=True,return_counts=True);b,pi,d=np.unique(p,return_inverse=True,return_counts=True)
    h=np.bincount(yi*len(b)+pi,minlength=len(a)*len(b)).reshape(len(a),len(b)); valid=b>=0
    h=h[:,valid];q=h/(c[:,None]+d[valid][None,:]-h);i,j=linear_sum_assignment(q,maximize=True);m=np.zeros(len(a));m[i]=q[i,j]
    return dict(ari=adjusted_rand_score(y,p),rare_iou=m[c==c.min()].mean(),macro_iou=m.mean(),rare_full=int(np.all(m[c==c.min()]==1)),exact=int(np.sum(valid)==len(a) and np.all(m==1) and np.all(valid)),clusters=int(np.sum(valid)),coverage=float(np.mean(p>=0)))

def config_id(v,g,l,k):return f'{v}_g{g:g}_l{l:g}_k{k}'

def one(job):
    p,m,g,case=job; raw=ZipFile(p).read(m) if m else p.read_bytes();f=np.load(io.BytesIO(raw),allow_pickle=False);X=f['X'];y=f['truth' if 'truth' in f.files else 'y'];digest=hashlib.sha256(raw).hexdigest();rows=[];labs={}
    def add(method,config,scale,pred,elapsed,diag):
        pred=np.asarray(pred,dtype=np.int64); labs[case+'__'+method+'__'+config+'__'+scale]=pred.astype(np.int16);rows.append(dict(case=case,group=g,n=len(y),method=method,config=config,scale=scale,input_sha256=digest,label_sha256=hashlib.sha256(pred.astype('<i8').tobytes()).hexdigest(),time_ms=elapsed,**score(y,pred),**diag))
    t=time.perf_counter();a=Prepared(X,'minmax');prep=(time.perf_counter()-t)*1000
    for v,gamma,lam,k in CONFIGS:
        t=time.perf_counter();lab,diag=a.fit(gamma,lam,k,*VARS[v]);add('DVIOC_reconstruction',config_id(v,gamma,lam,k),'minmax',lab,prep+(time.perf_counter()-t)*1000,diag)
    # raw same coordinate comparison to fixed original IDP protocol; no parameter tuning on raw
    t=time.perf_counter();r=Prepared(X,'raw');prep=(time.perf_counter()-t)*1000
    for v,gamma,lam,k in (FIXED,RING,('N',.8,.02,10)):
        t=time.perf_counter();lab,diag=r.fit(gamma,lam,k,*VARS[v]);add('DVIOC_reconstruction',config_id(v,gamma,lam,k),'raw',lab,prep+(time.perf_counter()-t)*1000,diag)
    # Rerun both IDP policies on shared min-max coordinates; source core is unchanged.
    sys.path.insert(0,str(SRC/'lidar/code'));from idp import fit
    for policy in ('archive','specialist'):
        t=time.perf_counter();result=fit(a.X,seed=0,policy=policy);add('IDP',policy,'minmax',result.labels,(time.perf_counter()-t)*1000,dict(rp='',centers='',initial='',dc='',zero_dc=''))
    return rows,labs

def main():
    global SRC
    ap=argparse.ArgumentParser();ap.add_argument('--source',type=Path,default=SRC);ap.add_argument('--groups',nargs='+',required=True);ap.add_argument('--out',required=True,type=Path);ap.add_argument('--workers',type=int,default=4);ap.add_argument('--case-list',type=Path);ap.add_argument('--start',type=int,default=0);ap.add_argument('--count',type=int);ap.add_argument('--focused',type=Path);args=ap.parse_args();SRC=args.source
    if args.focused:
        CONFIGS[:]=[tuple(x) for x in __import__('json').loads(args.focused.read_text())]
    out=args.out;out.mkdir(parents=True,exist_ok=True);js=[j for j in jobs() if j[2] in args.groups];
    if args.case_list:
        allowed=set(args.case_list.read_text().splitlines());js=[j for j in js if j[3] in allowed]
    js=js[args.start:args.start+args.count if args.count is not None else None];print('JOBS',len(js),len(CONFIGS),flush=True)
    all_labs={};total=0
    # Warm Numba before forking workers (cache + compile); does not affect scores.
    Prepared(np.array([[0.,0.],[1.,0.],[0.,1.],[.1,.1]])).fit(.2,.02,3,'gauss','greedy','grow')
    with (out/'scores.csv').open('w',newline='') as f, ProcessPoolExecutor(max_workers=args.workers) as pool:
        for rows,labs in pool.map(one,js,chunksize=1):
            if total==0:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader()
            w.writerows(rows);f.flush();all_labs.update(labs);total+=1
            # durable per-case checkpoint before aggregate export
            case_dir=out/'per_case_predictions';case_dir.mkdir(exist_ok=True);np.savez_compressed(case_dir/(rows[0]['case']+'.npz'),**labs)
            if total%20==0:print(total,flush=True);f.flush()
    np.savez_compressed(out/'predictions.npz',**all_labs);print('DONE',total,flush=True)
if __name__=='__main__':main()
