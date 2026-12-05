"""Install hash-verified read-only source inputs for the additional streamer diagnostics."""
from pathlib import Path
import csv,hashlib,urllib.request as ur,zipfile,shutil
root=Path(__file__).resolve().parents[1]
d=root/'input'; d.mkdir(exist_ok=True); (root/'results').mkdir(exist_ok=True)
with (root/'code/input_index.csv').open() as f:
    for rec in csv.DictReader(f):
        dest=d/rec['filename']
        def checked(p):
            return p.is_file() and p.stat().st_size==int(rec['bytes']) and hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256']
        if not checked(dest):
            tmp=dest.with_suffix('.partial')
            with ur.urlopen(ur.Request(rec['url'],headers={'User-Agent':'PDS-PaperII-exploratory/1'}),timeout=180) as src,tmp.open('wb') as out:shutil.copyfileobj(src,out)
            if not checked(tmp):raise ValueError('Checksum mismatch: '+dest.name)
            tmp.replace(dest)
rep=root/'work/replica';rep.mkdir(parents=True,exist_ok=True)
with zipfile.ZipFile(d/'pds-source-gate-transfer-data-cubes-20080111-14-v1.zip') as z:
    for name in z.namelist():
        if '/analysis/frozen_programs/' in name and name.endswith('.py'):
            (rep/Path(name).name).write_bytes(z.read(name))
(d/'headers').mkdir(exist_ok=True)
with zipfile.ZipFile(root/'code/headers.zip') as z:
    for n in z.namelist():
        if Path(n).name!=n or not n.endswith('.fts.json'):raise ValueError(n)
        (d/'headers'/n).write_bytes(z.read(n))
