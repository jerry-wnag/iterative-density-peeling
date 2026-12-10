"""Run archived implementations on selected, generated inputs in this repository."""
from pathlib import Path
import argparse,hashlib,importlib.util,io,json,os,sys
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parent
REPO=ROOT.parents[2]

def load_module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);module=importlib.util.module_from_spec(spec)
    sys.modules[name]=module;spec.loader.exec_module(module);return module

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--case',action='append',required=True);ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args();output=args.out.resolve()
    if output.is_relative_to(ROOT.resolve()):raise ValueError('Use an output directory outside the archived extension.')
    output.mkdir(parents=True,exist_ok=True)
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[key]='1'
    os.environ['NUMBA_CACHE_DIR']=str(output/'numba_cache')
    import numpy as np
    import pandas as pd
    import verify
    index={r['case']:r for r in verify.read_rows(ROOT/'data/synthetic_index.csv')}
    assert all(case in index for case in args.case),'Only the 529 generated inputs are available for this runner.'
    ct=load_module('idp_extension_ctcehc',ROOT/'ctcehc/compare.py')
    sys.path.insert(0,str(ROOT/'dvioc'));sys.path.insert(0,str(REPO))
    run=load_module('idp_extension_dvioc_run',ROOT/'dvioc/run.py');run.SRC=REPO
    expected_ct={(r['case'],r['mode']):r for r in verify.read_rows(ROOT/'ctcehc/results/scores.csv')}
    expected_dv={(r['case'],r['method'],r['config'],r['scale']):r for r in verify.score_rows()}
    rows=[];predictions={};report=[]
    for case in args.case:
        info=index[case];job=(ROOT/'data/synthetic_inputs.zip',info['member'],info['group'],case)
        with ZipFile(job[0]) as z:assert hashlib.sha256(z.read(job[1])).hexdigest()==info['input_sha256']
        crows,clabels=ct.one(job)
        for row in crows:
            old=expected_ct[case,row['mode']];assert row['pred_sha256']==old['pred_sha256']
            rows.append(dict(case=case,method='CTCEHC',config=row['mode'],label_sha256=row['pred_sha256']))
            predictions[case+'__CTCEHC__'+row['mode']]=clabels[row['mode']]
        drows,dlabels=run.one(job)
        for row in drows:
            old=expected_dv[case,row['method'],row['config'],row['scale']]
            assert row['label_sha256']==old['label_sha256'],(case,row['config'],row['scale'])
            for name in ('ari','rare_iou','macro_iou','rare_full','exact','coverage','clusters'):assert abs(row[name]-float(old[name]))<1e-12
            rows.append(dict(case=case,method=row['method'],config=row['config']+'__'+row['scale'],label_sha256=row['label_sha256']))
        predictions.update(dlabels);report.append({'case':case,'CTCEHC_fits':len(crows),'DVIOC_study_fits':len(drows),'all_label_hashes_match':True})
        print(case,len(crows)+len(drows),'fits matched',flush=True)
    import idp
    assert Path(idp.__file__).resolve()==(REPO/'idp/__init__.py').resolve()
    pd.DataFrame(rows).to_csv(output/'label_hashes.csv',index=False)
    np.savez_compressed(output/'predictions.npz',**predictions)
    (output/'replay.json').write_text(json.dumps({'cases':report,'frozen_core':'idp/__init__.py','prediction_count':len(predictions)},indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':main()
