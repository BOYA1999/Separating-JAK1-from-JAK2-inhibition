"""Derive broad exclusion set for JAK from local ChEMBL 37, irrespective of endpoint, relation or units."""
from pathlib import Path
import sqlite3,pandas as pd,os
from rdkit import Chem,RDLogger
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
RDLogger.DisableLog('rdApp.*')
root=Path(__file__).resolve().parent
out=root/'external'
dbpath=Path(os.environ.get('CHEMBL37_SQLITE','chembl_37.db'))
db=sqlite3.connect(dbpath.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)
assert db.execute("select * from version where name='ChEMBL_37'").fetchone()
t=tuple(r[0] for r in db.execute("select tid from target_dictionary where chembl_id in ('CHEMBL2835','CHEMBL2971','CHEMBL3553','CHEMBL2148')"))
assert len(t)==4
x=pd.read_sql(f"select distinct a.molregno,a.doc_id from assays s cross join activities a on s.assay_id=a.assay_id where s.tid in {t}",db)
def look(sql,ids):
    ids=sorted(set(map(int,ids.dropna())))
    return pd.concat([pd.read_sql(sql+' ('+','.join(map(str,ids[j:j+900]))+')',db) for j in range(0,len(ids),900)],ignore_index=True)
m=look("select m.chembl_id,c.standard_inchi_key as ik,c.canonical_smiles as smiles from molecule_dictionary m left join compound_structures c on m.molregno=c.molregno where m.molregno in",x.molregno)
doc=look("select chembl_id, patent_id,doi from docs where doc_id in",x.doc_id)
raw = root/'coverage'/'v14'/'data'/'raw'/'chembl'
v = pd.concat([pd.read_csv(f, usecols=['molecule_chembl_id','document_chembl_id'])
               for f in sorted(raw.glob('CHEMBL*_IC50-Ki-Kd_nM.csv'))], ignore_index=True)
v = v.rename(columns={'molecule_chembl_id':'chembl_id'})
assert set(v.chembl_id)<=set(m.chembl_id)
m['v14']=m.chembl_id.isin(v.chembl_id)
doc['v14']=doc.chembl_id.isin(v.document_chembl_id)
print('broad',len(m),len(doc),m.ik.isna().sum(),m.smiles.isna().sum(),m.v14.sum(),doc.v14.sum(),flush=True)
def rec(s):
    mol=Chem.MolFromSmiles(s) if isinstance(s,str) else None
    if mol is None: return ('','')
    if '.' in s: mol=max(Chem.GetMolFrags(mol,asMols=True),key=lambda v:v.GetNumHeavyAtoms())
    return Chem.MolToInchiKey(mol)[:14], MurckoScaffoldSmiles(mol=mol,includeChirality=False)
m['key'],m['bm']=zip(*m.smiles.map(rec))
m.to_csv(out/'reference.csv.gz',index=False)
doc.to_csv(out/'documents.csv',index=False)
print(m.key.ne('').sum(),m.bm.nunique())
