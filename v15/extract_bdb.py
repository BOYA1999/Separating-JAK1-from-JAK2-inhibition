"""Stream and join the three monthly BindingDB files on this PC, without a network connection."""
from pathlib import Path
from zipfile import ZipFile
import hashlib, csv, json
import pandas as pd
from collections import Counter
from io import TextIOWrapper
import os
root=Path(__file__).resolve().parent
d=root/'external'
d.mkdir(exist_ok=True)
base=Path(os.environ.get('BDB_202612','BindingDB_202612'))
manifest={}
def stream(which):
    file=base/f'BindingDB_{which}_202612_tsv.zip'
    with file.open('rb') as f: manifest[file.name]=hashlib.file_digest(f,'sha256').hexdigest()
    with ZipFile(file) as z, z.open(z.namelist()[0]) as f:
        next(f)
        yield from f
data=[]
for ln in stream('Patents'):
    if b'P23458' not in ln and b'O60674' not in ln: continue
    t=ln.rstrip(b'\r\n').decode('utf8').split('\t')
    if len(t)<=44 or t[44] not in ('P23458','O60674') or t[39]!='1': continue
    data.append([t[i].strip() for i in (0,1,3,4,5,6,7,9,18,21,23,24,25,43,44)])
df=pd.DataFrame(data,columns='rsid smiles ik monomer ligand target org ic50 doi patent published curated institution entry uniprot'.split())
print(len(df),df.groupby(['entry','org','target']).size().to_string()[:1600],flush=True)
rid=set(df.rsid)
mapr={}
for ln in stream('rsid_eaids'):
    a,b=ln.decode().strip().split('\t')[:2]
    if a in rid:
        assert a not in mapr or b==mapr[a]
        mapr[a]=b
df['assay']=df.rsid.map(mapr)
e=set(mapr.values())
assays={}
for ln in stream('Assays'):
    t=ln.rstrip(b'\r\n').decode().split('\t',3)
    key='_'.join(t[:2])
    if key in e:
        assays[key]=t[2:]
df.to_csv(d/'bdb.csv.gz',index=False)
pd.DataFrame.from_dict(assays,orient='index',columns=['name','description']).rename_axis('assay').to_csv(d/'assays.csv')
(d/'input_hashes.json').write_text(json.dumps(manifest,indent=2))
print('assays',len(assays),'unmapped',df.assay.isna().sum())
