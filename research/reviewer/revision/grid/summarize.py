"""Aggregate paired score records without selecting best configurations by group."""
from pathlib import Path
import argparse, json
import pandas as pd
import numpy as np

def main():
    p=argparse.ArgumentParser()
    for name in ('historical','real','sydney','shell','extra','finch','out'): p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args(); out=a.out;out.mkdir(parents=True,exist_ok=True)
    hist=pd.read_csv(a.historical); real=pd.read_csv(a.real); extra=pd.read_csv(a.extra); finch=pd.read_csv(a.finch)
    assert len(hist)==36630 and len(real)==4850 and len(finch)==1142 and len(extra)==31704
    assert not extra.duplicated(['case','config']).any()
    re=extra[extra.config.str.startswith('H')]
    check=hist.query("group=='single' and method=='HDBSCAN'").merge(re,on=['case','config'],suffixes=('_old','_new'),validate='one_to_one')
    assert len(check)==9000
    for c in ['rare_iou','coverage','clusters','ari','exact','rejected']:
        np.testing.assert_allclose(check[c+'_old'],check[c+'_new'],atol=1e-12,rtol=1e-12)
    def control(rows):
        return pd.Series(dict(n=len(rows),unavailable=rows.clusters.isna().sum(),all_rejected=(rows.clusters==0).sum(),
            one_with_rejection=((rows.clusters==1)&(rows.coverage<1)).sum(),
            strict_ok=((rows.clusters==1)&(rows.coverage==1)).sum(),
            single95=((rows.clusters==1)&(rows.coverage>=0.95)).sum(),
            multiple=(rows.clusters>=2).sum(),multiple_partial=((rows.clusters>=2)&(rows.coverage<1)).sum(),
            multiple_full=((rows.clusters>=2)&(rows.coverage==1)).sum()))
    controls=pd.concat([re,hist.query("group=='single' and method=='IDP'")]).groupby('config').apply(control,include_groups=False)
    assert (controls[['unavailable','all_rejected','one_with_rejection','strict_ok','multiple']].sum(axis=1)==375).all()
    controls['strict_optimistic']=controls.strict_ok+controls.unavailable
    vals=real.pivot_table(values='rare_iou',index='config',columns='group',aggfunc='mean')
    original=vals.columns.to_list()
    for label,groups in [('binary_35',['flow_binary_historical','flow_binary_new']),('subtype_17',['flow_subtype_historical','flow_subtype_new']),('sydney_original_15',['sydney_development','sydney_heldout']),('thinned_30',['thin_4','thin_8','thin_16'])]:
        vals[label]=real[real.group.isin(groups)].groupby('config').rare_iou.mean()
    joined=controls.join(vals)
    joined.to_csv(out/'eom_joint_by_config.csv')
    tol=1e-12
    joint_checks={}
    H=joined[joined.index.str.startswith('H')];idp=joined.loc['specialist']
    for name,keys in [
        ('strict_binary35_thin4',['strict_ok','binary_35','thin_4']),
        ('strict_upper_binary35_thin4',['strict_optimistic','binary_35','thin_4']),
        ('strict_upper_binary30_thin4',['strict_optimistic','flow_binary_historical','thin_4']),
        ('binary35_thin4',['binary_35','thin_4']),
        ('binary30_thin4',['flow_binary_historical','thin_4']),
        ('lidar12_binary35_thin4',['sydney_heldout','binary_35','thin_4']),
        ('real_9',original),('pooled_4',['binary_35','subtype_17','sydney_original_15','thinned_30'])]:
        hit=(H[keys]>=idp[keys]-tol).all(axis=1)
        joint_checks[name]={'axes':keys,'n':int(hit.sum()),'settings':H.index[hit].tolist()}
    joint_checks['marginal']={x:int((H[x]>=idp[x]-tol).sum()) for x in ['strict_ok','strict_optimistic',*original,'binary_35','thinned_30']}
    joint_checks['ranges']={x:[float(H[x].min()),float(H[x].max())] for x in ['strict_ok','strict_optimistic',*original,'binary_35','thinned_30']}
    flow_match=H[H.binary_35>=idp.binary_35-tol]
    four_signal=H[H.thin_4>tol]
    joint_checks['conditional_tradeoff']={
        'flow_matching_settings':len(flow_match),'max_thin4_among_flow_matching':float(flow_match.thin_4.max()),
        'positive_thin4_settings':len(four_signal),'max_binary35_with_positive_thin4':float(four_signal.binary_35.max()),
        'max_strict_with_positive_thin4':int(four_signal.strict_ok.max()),
        'positive_thin4_configs':four_signal.index.to_list()}
    (out/'eom_comparison.json').write_text(json.dumps(joint_checks,indent=2))
    # Leaf and FINCH performance across independent panels and original historic grid.
    subset=pd.concat([extra[extra.config.str.startswith('L')],finch])
    collected=[]
    for cfg,g in subset.groupby('config'):
        one=g[g.group=='single']; ring=g[g.group.isin(['iid','regular'])];flow=g[g.group=='cd4cd8']
        values=control(one).to_dict()
        row={'config':cfg,'ring_iou':ring.rare_iou.mean(),'ring_exact_rare':ring.rare_full.sum(),'binary_ari':flow.ari.mean(),
            'binary_iou':flow.rare_iou.mean(),**values}
        row['strict_rate']=row['strict_ok']/len(one)
        for panel in ['sydney_heldout','shell']:
            df=g[g.group==panel]
            row[panel+'_iou']=df.rare_iou.mean();row[panel+'_ari']=df.ari.mean();row[panel+'_rare_full']=df.rare_full.sum()
        collected.append(row)
    newtab=pd.DataFrame(collected).set_index('config')
    # Select closest historical two-axis point, with tuple not lexicographic tiebreak.
    leaf=newtab[newtab.index.str.startswith('L')].copy()
    leaf['distance']=(1-leaf.strict_rate)**2+(1-leaf.ring_iou)**2
    def number_tuple(s): return tuple(int(t[1:]) for t in s.split('_')[1:])
    leafselect=min(leaf.index,key=lambda c:(leaf.loc[c,'distance'],number_tuple(c)))
    base=hist.groupby('config').apply(lambda g:pd.Series(dict(
        ring_iou=g[g.group.isin(['regular','iid'])].rare_iou.mean(),
        strict_rate=g[g.group=='single'].exact.mean())),include_groups=False)
    pool=pd.concat([base,newtab[['ring_iou','strict_rate']]])
    def nondominated(row):
        return not (((pool.ring_iou>=row.ring_iou)&(pool.strict_rate>=row.strict_rate))&((pool.ring_iou>row.ring_iou)|(pool.strict_rate>row.strict_rate))).any()
    newtab['historical_ideal_selected_leaf']=newtab.index==leafselect
    newtab['combined_nondominated']=newtab.join(pool.apply(nondominated,axis=1).rename('front'))['front']
    newtab.to_csv(out/'modern_baselines.csv')
    le=extra[extra.config.str.startswith('L')].copy()
    le['key']=le.config.str.rsplit('_',n=1).str[0];le['allow']=le.config.str[-1]
    variants=le.pivot(index=['case','key'],columns='allow',values='label_hash')
    diff=int((variants['0']!=variants['1']).sum())
    msg=dict(leaf_allow_pairs=len(variants),leaf_allow_pairs_differ=diff,leaf_selected=leafselect,combined_front=pool.index[pool.apply(nondominated,axis=1)].tolist(),leaf_only_front=[])
    for cfg in leaf.index:
        row=leaf.loc[cfg];dom=(leaf.ring_iou>=row.ring_iou)&(leaf.strict_rate>=row.strict_rate)&((leaf.ring_iou>row.ring_iou)|(leaf.strict_rate>row.strict_rate))
        if not dom.any(): msg['leaf_only_front'].append(cfg)
    (out/'modern_meta.json').write_text(json.dumps(msg,indent=2))
    sydney=pd.read_csv(a.sydney);shell=pd.read_csv(a.shell)
    for df in [sydney,shell]: df['rare_full']=np.isclose(df.rare_iou,1,atol=1e-12,rtol=0)
    transfer=pd.concat([sydney.assign(panel='sydney_12'),shell.assign(panel='shell_64')]).groupby(['config','panel']).agg(n=('case','size'),rare_iou=('rare_iou','mean'),ari=('ari','mean'),coverage=('coverage','mean'),rare_full=('rare_full','sum'),exact=('exact','sum'))
    transfer.to_csv(out/'frozen_transfer.csv')
if __name__=='__main__': main()
