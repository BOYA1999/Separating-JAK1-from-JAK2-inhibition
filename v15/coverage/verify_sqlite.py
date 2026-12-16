"""Optional read-only SQL check of every eligible JAK record, independent of the shared export."""
from pathlib import Path
import sys, sqlite3
from decimal import Decimal
import pandas as pd
from collections import Counter
R=Path(__file__).resolve().parent
dbpath=Path(sys.argv[1]) if len(sys.argv)>1 else Path('chembl_37.db')
db=sqlite3.connect(dbpath.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)
db.execute('PRAGMA temp_store=MEMORY')
db.execute('PRAGMA query_only=ON')
assert db.execute("select count(*) from version where name='ChEMBL_37'").fetchone()==(1,)
targets={'CHEMBL2835':'JAK1','CHEMBL2971':'JAK2','CHEMBL2148':'JAK3','CHEMBL3553':'TYK2'}
query="""select t.chembl_id, a.activity_id, s.chembl_id, s.assay_type, m.chembl_id, d.chembl_id,
 a.standard_type,a.standard_value,a.pchembl_value,a.potential_duplicate, cs.standard_inchi_key, cs.canonical_smiles
 from assays s join target_dictionary t on t.tid=s.tid join activities a on a.assay_id=s.assay_id
 join molecule_dictionary m on m.molregno=a.molregno join docs d on d.doc_id=a.doc_id
 left join compound_structures cs on cs.molregno=a.molregno
 where s.tid=? and a.standard_relation='=' and a.standard_units='nM' and a.standard_type in ('IC50','Ki','Kd')"""
ids={k:v for k,v in db.execute("select chembl_id, tid from target_dictionary where organism='Homo sapiens' and target_type='SINGLE PROTEIN'") if k in targets}
assert set(ids)==set(targets)
rows={}
raw=Counter()
for t,tid in ids.items():
    for target,activity,assay,typ,cid,doc,mode,value,p,pot,key,smiles in db.execute(query,(tid,)):
        raw[t]+=1
        if p is None or value is None or not cid or not doc:continue
        if not (3<=Decimal(p)<=12 and 0<Decimal(value)<1000000):continue
        assert Decimal(p)*100==int(Decimal(p)*100)
        assert activity not in rows
        rows[activity]=(targets[target],assay,typ,cid,doc,mode,Decimal(value),int(Decimal(p)*100),pot,key,smiles)
db.close()
export=pd.read_parquet(R/'JAK37.parquet')
assert len(export)==len(rows)
for row in export.itertuples():
    assert rows[row.activity_id]==(row.target,row.assay,row.assay_type,row.cid,row.doc,row.standard_type,Decimal(row.standard_value),row.p100,row.potential_duplicate,row.inchikey,row.smiles),row.activity_id
    assert row.nm==float(row.standard_value)
print('Raw exact nM records before pChEMBL and concentration limits',dict(raw))
print('Verified',len(rows),'eligible records by SQL query against ChEMBL 37')
