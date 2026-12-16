"""Offline extraction of ChEMBL 37. Never modifies the source database."""
from pathlib import Path
import sqlite3,sys,shutil,subprocess,os
import pandas as pd

from decimal import Decimal
import zipfile,io

BASE=Path(__file__).resolve().parent
SRC=BASE/'inputs'
SRC.mkdir(exist_ok=True)
# Selected pairs are disjoint by target ID. The first is a positive processing control.
SYSTEMS={
 'JAK':('JAK1','JAK2'),
 'PI3Kab':('PI3Ka','PI3Kb'),
 'PI3Kdg':('PI3Kd','PI3Kg'),
 'CDK29':('CDK2','CDK9'),
 'CDK46':('CDK4','CDK6'),
 'FXa_FIIa':('FXa','FIIa'),
 'FXIa_KLKB1':('FXIa','KLKB1'),
 'MAO':('MAOA','MAOB'),
 'ChE':('AChE','BChE'),
}
TARGETS={'JAK1':2835,'JAK2':2971,'JAK3':2148,'TYK2':3553,
 'PI3Ka':4005,'PI3Kb':3145,'PI3Kd':3130,'PI3Kg':3267,'CDK2':301,'CDK9':3116,
 'CDK4':331,'CDK6':2508,'FXa':244,'FIIa':204,'FXIa':2820,'KLKB1':2000,
 'MAOA':1951,'MAOB':2039,'AChE':220,'BChE':1914}
DB=Path(os.getenv('CHEMBL37_DB','chembl_37.db'))
def extract(dbpath):
 db=sqlite3.connect(dbpath.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)
 db.execute('pragma temp_store=memory')
 db.execute('pragma cache_size=-250000')
 assert db.execute("select count(*) from version where name='ChEMBL_37'").fetchone()[0]==1
 ids={f'CHEMBL{v}':k for k,v in TARGETS.items()}
 targets=pd.read_sql_query("select tid,chembl_id,pref_name,organism,target_type from target_dictionary where chembl_id in ("+','.join('?' for _ in ids)+") order by chembl_id",db,params=tuple(ids))
 assert len(targets)==len(ids) and (targets.organism=='Homo sapiens').all() and (targets.target_type=='SINGLE PROTEIN').all()
 targets['target']=targets.chembl_id.map(ids)
 targets.to_csv(SRC/'targets.csv',index=False)
 sql="""
 select a.activity_id,v.chembl_id assay,v.assay_type,v.confidence_score,v.variant_id,
        v.assay_organism,v.doc_id=a.doc_id as same_doc,d.chembl_id doc,d.doc_type,d.doi,d.patent_id,d.year,
        m.chembl_id cid,s.canonical_smiles smiles,s.standard_inchi_key inchikey,
        a.standard_type,a.standard_value,a.pchembl_value,a.standard_relation,a.standard_units,
        a.data_validity_comment,a.potential_duplicate,a.standard_upper_value,a.relation,a.units,a.value
 from assays v join activities a on v.assay_id=a.assay_id
 join docs d on d.doc_id=a.doc_id join molecule_dictionary m on m.molregno=a.molregno
 left join compound_structures s on s.molregno=a.molregno
 where v.tid=? and a.standard_units='nM' and a.standard_type in ('IC50','Ki','Kd')
 and a.standard_relation='=' and cast(a.standard_value as real)>0 and cast(a.standard_value as real)<1000000
 and cast(a.pchembl_value as real) between 3 and 12 and d.chembl_id is not null and m.chembl_id is not null
 order by a.activity_id"""
 parts=[]
 for t in targets.itertuples():
  x=pd.read_sql_query(sql,db,params=(t.tid,))
  x['target']=t.target
  print(t.target,len(x),flush=True)
  parts.append(x)
 db.close()
 d=pd.concat(parts,ignore_index=True)
 assert not d.activity_id.duplicated().any()
 h=d.pchembl_value.map(lambda p:Decimal(p)*100)
 assert all(k==int(k) for k in h)
 d['p100']=h.astype(int)
 d['nm']=d.standard_value.astype(float)
 assert d.nm.gt(0).all() and d.nm.lt(1e6).all()
 d.to_parquet(SRC/'records.parquet',compression='zstd',index=False)
 # This file is bundled with the v14 archive and reconciles interval-valued JAK observations.
 su=SRC/'US9346810B2_exact.csv'
 if not su.exists():shutil.copyfile(BASE.parent/'coverage/v14/data/raw/source_tables'/su.name,su)
 return d

def enumerate_mmp(d):
 # Same-document coverage on both targets must hold even before the document screen.
 from rdkit import Chem, RDLogger
 RDLogger.DisableLog('rdApp.*')
 b=d.loc[(d.assay_type=='B')&(d.standard_type=='IC50')]
 ids=set()
 for key,targets in SYSTEMS.items():
  t=b.loc[b.target.isin(targets)].groupby(['doc','cid']).target.nunique()
  ids.update(t[t.eq(2)].index.get_level_values('cid'))
 s=d[d.cid.isin(ids)][['cid','smiles','inchikey']].drop_duplicates().sort_values('cid')
 assert not s.cid.duplicated().any()
 def hac(smiles):
  mol=Chem.MolFromSmiles(smiles) if isinstance(smiles,str) else None
  return 0 if mol is None else mol.GetNumHeavyAtoms()
 s['heavy_atoms']=s.smiles.map(hac)
 s.to_csv(SRC/'candidate_structures.csv',index=False)
 smi=SRC/'dual.smi'
 frag=BASE/'dual.fragdb'
 out=SRC/'dual.csv.gz'
 with smi.open('w',encoding='ascii') as f:
  for x in s[s.heavy_atoms.between(15,75)].itertuples():
   f.write(f'{x.smiles} {x.cid}\n')
 print(f'Candidate compounds: {len(ids)}, structures passed: {s.heavy_atoms.between(15,75).sum()}',flush=True)
 if frag.exists():frag.unlink()
 mmpdb=shutil.which('mmpdb') or 'mmpdb'
 env=dict(os.environ, TMP=str(BASE),TEMP=str(BASE))
 subprocess.run([mmpdb,'fragment',str(smi),'--num-cuts','1','--cut-smarts','cut_all','--min-heavies-total-const-frag','10','--delimiter','space','-j','6','-o',str(frag)],check=True,env=env)
 subprocess.run([mmpdb,'index',str(frag),'--out','csv.gz','--max-variable-heavies','10','-o',str(out)],check=True,env=env)
 fdb=sqlite3.connect(frag.as_uri()+'?mode=ro',uri=True)
 print(fdb.execute("select count(*) from record").fetchone())
 print(fdb.execute("select count(*) from error_record").fetchone())
 pd.read_sql_query("select * from error_record",fdb).to_csv(SRC/'fragment_errors.csv',index=False)
 fdb.close()
 frag.unlink()

def control_ledger(d,esm):
 # Compare all four ESM 2 files by activity ID after the v14 inclusion filter.
 ledgers=[]
 with zipfile.ZipFile(esm) as z:
  for t in ('JAK1','JAK2','JAK3','TYK2'):
   tid='CHEMBL'+str(TARGETS[t])
   x=pd.read_csv(io.BytesIO(z.read('data/raw/chembl/'+tid+'_IC50-Ki-Kd_nM.csv')))
   x=x[x.pchembl_value.between(3,12)&x.standard_value.between(0,1e6,inclusive='neither')&x.molecule_chembl_id.notna()&x.document_chembl_id.notna()]
   u=d[d.target.eq(t)]
   assert x.activity_id.is_unique and x.activity_id.isin(u.activity_id).all()
   a=x.set_index('activity_id').sort_index()
   s=u.set_index('activity_id').loc[a.index]
   assert (a.molecule_chembl_id==s.cid).all() and (a.document_chembl_id==s.doc).all()
   assert (a.standard_type==s.standard_type).all() and ((a.standard_value-s.nm).abs()<1e-8).all()
   assert ((a.pchembl_value*100-s.p100).abs()<1e-8).all()
   assert (a.assay_type.fillna('')==s.assay_type.fillna('')).all()
   q=u[~u.activity_id.isin(x.activity_id)]
   if len(q):ledgers.append(q)
 extra=pd.concat(ledgers)
 assert len(extra)==1000 and extra.target.eq('JAK2').all() and extra.standard_type.eq('Ki').all()
 extra.to_csv(SRC/'additional_JAK2_Ki.csv',index=False)
if __name__=='__main__':
 if '--mmp-only' in sys.argv:d=pd.read_parquet(SRC/'records.parquet')
 else:d=extract(Path(sys.argv[1]) if len(sys.argv)>1 else DB)
 if len(sys.argv)>2:control_ledger(d,Path(sys.argv[2]))
 enumerate_mmp(d)
