"""Verify the curated extension; optionally rescore all supplied synthetic labels."""
from pathlib import Path
from zipfile import ZipFile
from collections import Counter
import argparse,csv,hashlib,io,json

ROOT=Path(__file__).resolve().parent
REPO=ROOT.parents[2]
CANONICAL=('rings_shell/scores.csv','lidar/scores.csv','flow_hist/scores.csv','flow_ext/scores.csv','single_complete_scores.csv')

def read_rows(path):
    with path.open(encoding='utf-8-sig',newline='') as stream:return list(csv.DictReader(stream))

def score_rows():
    return [row for relative in CANONICAL for row in read_rows(ROOT/'dvioc/results'/relative)]

def digest(raw):return hashlib.sha256(raw).hexdigest()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--predictions',action='store_true');ap.add_argument('--output',type=Path)
    args=ap.parse_args();manifest=json.loads((ROOT/'FILES_SHA256.json').read_text(encoding='utf-8'))
    for row in manifest['files']:
        path=(ROOT/row['path']).resolve();assert path.is_relative_to(ROOT.resolve())
        raw=path.read_bytes();assert len(raw)==row['bytes'] and digest(raw)==row['sha256'],row['path']
    for name,expected in manifest['frozen_core_sha256'].items():assert digest((REPO/'idp'/name).read_bytes())==expected,name
    inputs={r['case']:r for r in read_rows(ROOT/'data/synthetic_index.csv')}
    assert len(inputs)==529 and Counter(r['group'] for r in inputs.values())=={'regular':45,'iid':45,'single':375,'shell':64}
    with ZipFile(ROOT/'data/synthetic_inputs.zip') as z:
        assert z.testzip() is None and set(z.namelist())=={r['member'] for r in inputs.values()}
        for row in inputs.values():assert digest(z.read(row['member']))==row['input_sha256']
    ct=read_rows(ROOT/'ctcehc/results/scores.csv');dv=score_rows()
    assert len(ct)==1230 and len({(r['case'],r['mode']) for r in ct})==1230
    assert len(dv)==40079 and len({(r['case'],r['method'],r['config'],r['scale']) for r in dv})==40079
    assert Counter(r['method'] for r in dv)=={'DVIOC_reconstruction':38849,'IDP':1230}
    assert len({r['case'] for r in ct})==len({r['case'] for r in dv})==615
    for row in ct+dv:
        if row['case'] in inputs:
            expected=inputs[row['case']];assert row['input_sha256']==expected['input_sha256'] and row['n']==expected['n']
    result={'manifest_files':len(manifest['files']),'unchanged_core_modules':len(manifest['frozen_core_sha256']),
            'source_inputs_verified':529,'ctcehc_score_rows':len(ct),'dvioc_study_score_rows':len(dv),
            'measured_input_cases_scores_only':86,'prediction_rescoring_requested':args.predictions}
    if args.predictions:
        import numpy as np
        from scipy.optimize import linear_sum_assignment
        def metrics(y,p):
            a,yi,c=np.unique(y,return_inverse=True,return_counts=True);b,pi,d=np.unique(p,return_inverse=True,return_counts=True)
            C=np.zeros((len(a),len(b)),np.int64);np.add.at(C,(yi,pi),1)
            pairs=lambda x:float(np.sum(x*(x-1)//2));u,v,w=pairs(c),pairs(d),pairs(C);t=len(y)*(len(y)-1)/2
            e=u*v/t if t else 0.;den=(u+v)/2-e;ari=(w-e)/den if den else 1.
            valid=b>=0;q=C[:,valid]/(c[:,None]+d[valid][None,:]-C[:,valid]);i,j=linear_sum_assignment(-q)
            m=np.zeros(len(a));m[i]=q[i,j]
            return {'ari':ari,'rare_iou':float(m[c==c.min()].mean()),'macro_iou':float(m.mean()),
                    'rare_full':int(np.all(m[c==c.min()]==1)),'exact':int(valid.all() and len(a)==len(b) and np.all(m==1)),
                    'clusters':int(valid.sum()),'coverage':float(d[valid].sum()/len(p))}
        truth={}
        with ZipFile(ROOT/'data/synthetic_inputs.zip') as z:
            for case,row in inputs.items():
                with np.load(io.BytesIO(z.read(row['member'])),allow_pickle=False) as data:truth[case]=data['truth' if 'truth' in data.files else 'y']
        ci={(r['case'],r['mode']):r for r in ct};di={(r['case'],r['method'],r['config'],r['scale']):r for r in dv}
        counts=Counter();max_error=0.
        archives=[('ctcehc','ctcehc/results/synthetic_predictions.npz')]+[('dvioc','dvioc/results/'+s) for s in ('rings_shell/predictions.npz','single_missing/predictions.npz','single_replay_predictions.npz')]
        for kind,relative in archives:
            with np.load(ROOT/relative,allow_pickle=False) as labels:
                for key in labels.files:
                    fields=key.rsplit('__',1 if kind=='ctcehc' else 3);case=fields[0];assert case in inputs
                    expected=ci[tuple(fields)] if kind=='ctcehc' else di[tuple(fields)]
                    pred=np.asarray(labels[key],dtype='<i8');assert digest(pred.tobytes())==expected['pred_sha256' if kind=='ctcehc' else 'label_sha256']
                    for name,value in metrics(truth[case],pred).items():
                        error=abs(value-float(expected[name]));max_error=max(max_error,error);assert error<1e-10,(key,name)
                    counts[kind]+=1
        assert counts=={'ctcehc':1058,'dvioc':12191}
        result.update(synthetic_predictions_rescored=dict(counts),max_metric_error=max_error)
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
