from urllib.request import Request,urlopen
from pathlib import Path
import hashlib,shutil
p=Path(__file__).resolve().parent/'source.tar.gz'
if not p.exists():
    with urlopen(Request('https://www.acfr.usyd.edu.au/papers/data/sydney-urban-objects-dataset.tar.gz',headers={'User-Agent':'Mozilla/5.0'}),timeout=90) as r, p.with_suffix('.part').open('wb') as f:
        shutil.copyfileobj(r,f)
    p.with_suffix('.part').replace(p)
assert hashlib.sha256(p.read_bytes()).hexdigest()=='8b6adb81d4ca18bb4d03cf78aca7b840e5b0769e4df0187e14b98fff41e3cbf3'
print('Confirmed official archive',p.stat().st_size,flush=True)
