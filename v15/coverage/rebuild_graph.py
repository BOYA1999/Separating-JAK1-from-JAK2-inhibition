"""Generate the JAK graph from the full local ChEMBL 37 extract. No network access.
The V14 pair graph is used as a validation reference, never as the enlarged graph.
"""
from pathlib import Path
import os, sys, subprocess, sqlite3, shutil, hashlib
import pandas as pd
from rdkit import Chem, RDLogger
import rdkit, importlib.metadata
sys.dont_write_bytecode=True
R=Path(__file__).resolve().parent
V=R/'v14'
sys.path.insert(0,str(V/'code'))
import jak_endpoints as jk
SOURCE=R.parent/'systems/inputs/records.parquet'
def load():
    # Refresh from local SQL-derived data if present, otherwise replay supplied JAK subset.
    if SOURCE.is_file() and ('--refresh' in sys.argv or not (R/'JAK37.parquet').exists()):
        allrecords=pd.read_parquet(SOURCE)
        d=allrecords.loc[allrecords.target.isin(jk.ISO)].copy()
        d.to_parquet(R/'JAK37.parquet',index=False,compression='zstd')
    else:
        d=pd.read_parquet(R/'JAK37.parquet')
    assert len(d)==53301 and d.activity_id.is_unique
    assert d.standard_relation.eq('=').all() and d.standard_units.eq('nM').all()
    assert (d.nm.gt(0)&d.nm.lt(1e6)&d.p100.between(300,1200)).all()
    assert set(d.standard_type)=={'Ki','Kd','IC50'}
    base=jk.load_activities()
    full=d[['activity_id','cid','doc','assay_type','standard_type','target','nm','p100','assay']].rename(columns={
        'cid':'molecule_chembl_id','doc':'document_chembl_id','target':'iso','nm':'standard_value','assay':'assay_chembl_id'})
    assert base.activity_id.is_unique
    pd.testing.assert_frame_equal(full.set_index('activity_id').loc[base.activity_id],base[full.columns].set_index('activity_id'),check_dtype=False,check_exact=True)
    diff=d.loc[~d.activity_id.isin(base.activity_id)].copy()
    assert len(diff)==1000 and diff.target.eq('JAK2').all() and diff.standard_type.eq('Ki').all()
    kis=d.loc[(d.target=='JAK2')&d.standard_type.eq('Ki')].sort_values('activity_id').reset_index(drop=True)
    assert (kis.index[kis.activity_id.isin(diff.activity_id)]==range(1000,2000)).all()
    return d,base[full.columns],full,diff
def make():
    d,base,full,diff=load()
    RDLogger.DisableLog('rdApp.*')
    ids=d.groupby('cid').target.nunique().loc[lambda x:x>=2].index
    smi=d[['cid','smiles','inchikey']].drop_duplicates().set_index('cid').reindex(ids).sort_index()
    def n(s):
        m=Chem.MolFromSmiles(s) if isinstance(s,str) else None
        return m.GetNumHeavyAtoms() if m else 0
    smi['heavy_atoms']=smi.smiles.map(n)
    smi['in_v14_dual_input']=smi.index.isin(base.groupby('molecule_chembl_id').iso.nunique().loc[lambda x:x>=2].index)
    smi['submitted']=smi.heavy_atoms.between(15,75)
    s=smi[smi.submitted]
    input_path=R/'JAK37.smi'
    input_path.write_text(''.join(f'{row.smiles} {row.Index}\n' for row in s.itertuples()),encoding='ascii')
    print(f'JAK dual IDs before curation {len(smi)}. Size and structure filter {len(s)}. Additional inputs {sum(~s.in_v14_dual_input)}.',flush=True)
    frag=R/'JAK37.fragdb'
    env=dict(os.environ, TMP=str(R),TEMP=str(R),PYTHONDONTWRITEBYTECODE='1')
    exe=shutil.which('mmpdb') or 'mmpdb'
    if frag.exists():frag.unlink()
    args=[[exe,'fragment',str(input_path),'--num-cuts','1','--cut-smarts','cut_all','--min-heavies-total-const-frag','10',
        '--max-rotatable-bonds','10','--delimiter','space','-j','6','-o',str(frag)],
        [exe,'index',str(frag),'--out','csv.gz','--max-variable-heavies','10','-o',str(R/'JAK37.csv.gz')]]
    for a in args:
        proc=subprocess.run(a,capture_output=True,env=env)
        if proc.returncode: raise RuntimeError(proc.stderr[-2500:])
    c=sqlite3.connect(frag.as_uri()+'?mode=ro&immutable=1',uri=True)
    err=pd.read_sql_query('select * from error_record',c)
    print(err.head(),flush=True)
    assert len(s)==len(err)+c.execute('select count(*) from record').fetchone()[0]
    err.to_csv(R/'fragment_errors.csv',index=False)
    smi['error']=smi.index.map(err.set_index('title').errmsg)
    smi.to_csv(R/'molecule_selection.csv',index=True)
    c.close()
    frag.unlink()
    print(f'RDKit {rdkit.__version__}, mmpdb {importlib.metadata.version("mmpdb")}, {len(err)} fragmentation exclusions.')
if __name__=='__main__':
    make()
