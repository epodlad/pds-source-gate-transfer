"""Cache original SECCHI headers with HTTP Range; no raw images are written."""
import sys,time,json,concurrent.futures,urllib.request
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parents[1]
def header(name):
    out=base/'input/headers'/(name+'.json')
    if out.exists():return
    url=f'https://stereo-ssc.nascom.nasa.gov/pub/ins_data/secchi/L0/a/img/euvi/{name[:8]}/{name}'
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'Range':'bytes=0-40319'}),timeout=25) as f:
                raw=f.read(40320)
            h={}
            for i in range(0,len(raw)-79,80):
                c=raw[i:i+80].decode('ascii');k=c[:8].strip()
                if k=='END':break
                if c[8:10]=='= ':h[k]=c[10:].split('/')[0].strip().strip("'").strip()
            assert k=='END' and h['DATE-OBS']
            out.write_text(json.dumps(h))
            return
        except Exception:
            if attempt==2:raise
            time.sleep(2**attempt)
if __name__=='__main__':
    (base/'input/headers').mkdir(exist_ok=True)
    files=sum((np.load(base/f'input/euvi{w}_east_limb_diagnostic.npz')['filename'].tolist() for w in [171,195]),[])
    with concurrent.futures.ThreadPoolExecutor(6) as e:list(e.map(header,files))
