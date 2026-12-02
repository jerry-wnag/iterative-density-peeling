"""Retrieve pinned public inputs and verify each file against the upstream Git blob SHA1."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import time
import urllib.request
ROOT = Path(__file__).resolve().parent
COMMIT = '805a27098c85219fc7a578cb5a004b274b6f14db'
entries = json.loads((ROOT/'tree.json').read_text())['tree']
files = [e for e in entries if e['type']=='blob' and (e['path'].startswith(('Data/Stanford/','Data/Yale/','Scripts/')) and (e['path'].endswith('.csv') or (e['path'].endswith('.ipynb') and '/.' not in e['path'])))]
def download(e):
    target = ROOT/'raw'/e['path']
    target.parent.mkdir(exist_ok=True,parents=True)
    for i in range(3):
        try:
            if target.exists(): data=target.read_bytes()
            else:
                url='https://raw.githubusercontent.com/Paul-Freulon/CytOpt/'+COMMIT+'/'+e['path']
                with urllib.request.urlopen(url,timeout=30) as fh:data=fh.read()
            assert len(data)==e['size'] and hashlib.sha1(b'blob '+str(len(data)).encode()+b'\x00'+data).hexdigest()==e['sha']
            target.write_bytes(data)
            return str(target.relative_to(ROOT)),hashlib.sha256(data).hexdigest()
        except Exception as ex:
            if target.exists():target.unlink()
            if i==2: print('failed',e['path'],type(ex).__name__,ex,flush=True);raise
            time.sleep(1)
with ThreadPoolExecutor(max_workers=12) as pool:
    hashes=dict(pool.map(download,files))
(ROOT/'raw_sha256.json').write_text(json.dumps(hashes,indent=2))
