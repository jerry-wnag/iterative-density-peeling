"""Extend archived scan eligibility to all previously unused named instances."""
from pathlib import Path
import csv
import gzip
import io
import json
import shutil
import tarfile
import tempfile
import zipfile
from collections import defaultdict

import numpy as np
import prepare_reference as ref

HERE=Path(__file__).resolve().parent
with (HERE.parent/'inputs/sydney_manifest.csv').open() as stream:
    previous=list(csv.DictReader(stream))
prior_sids=ref.OLD | {int(r['scan_id']) for r in previous}
with tempfile.TemporaryFile() as native:
    with gzip.open(HERE/'source.tar.gz','rb') as src:
        shutil.copyfileobj(src,native)
    native.seek(0)
    with tarfile.open(fileobj=native,mode='r:') as archive:
        scans=defaultdict(dict)
        for member in archive.getmembers():
            m=ref.OBJECT.fullmatch(member.name)
            if m:
                sid=int(m[3]); key=m[1]+'.'+m[2]
                assert key not in scans[sid] and member.size%ref.SCHEMA.itemsize==0
                scans[sid][key]=(member.name,member.size//ref.SCHEMA.itemsize)
        used_old=set.union(*(set(scans[x]) for x in prior_sids))
        used_new=set(); manifest=[]; audit=[]
        with zipfile.ZipFile(HERE/'inputs.zip','w') as pack:
            for sid,items in sorted(scans.items()):
                names=set(items);precounts=[v[1] for v in items.values()]
                row=dict(scan_id=sid,number_of_objects=len(names),old_overlap='|'.join(sorted(names&used_old)),new_overlap='|'.join(sorted(names&used_new)),status='')
                audit.append(row)
                if sid in prior_sids: row['status']='used_scan'
                elif names&used_old: row['status']='used_instance'
                elif names&used_new: row['status']='repeated_new_instance'
                elif len(names)<2: row['status']='single_instance'
                elif min(precounts)<4: row['status']='fewer_than_4_full_returns'
                if row['status']: continue
                objects=[(name,items[name][0]) for name in sorted(names)]
                try:
                    blob,full,before,after,error,hashes=ref.join_objects(archive,sid,objects)
                except ref.JoinError as e:
                    row['status']=str(e);continue
                used_new.update(names)
                name=f'sydney_new_{sid:05d}'
                pack.writestr(name+'.npz',blob)
                row['status']='included'
                manifest.append(dict(scan_id=sid,case=name,n=int(sum(after)),original_objects=len(before),observed_objects=int(np.count_nonzero(after)),
                                     rare_n=int(min(after[after>0])),sha256=ref.checksum(blob),max_join_error_m=error,
                                     ordered_objects='|'.join(sorted(names)),counts_after='|'.join(map(str,after)),source_members=json.dumps(hashes,sort_keys=True)))
ref.write_csv(HERE/'audit.csv',audit)
assert len(used_old&used_new)==0
ref.write_csv(HERE/'manifest.csv',manifest)
print([(r['scan_id'],r['n'],r['observed_objects']) for r in manifest],flush=True)
