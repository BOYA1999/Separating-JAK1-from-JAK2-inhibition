"""Make matched graphs for the two earlier patent panels and screen BindingDB 202612 for additional panels."""
import pandas as pd,numpy as np,re,os,shutil,subprocess
from pathlib import Path
from rdkit import Chem,RDLogger
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
RDLogger.DisableLog('rdApp.*')
base=Path(__file__).resolve().parent
os.chdir(base)
d=base/'external'
local=d/'patent_inputs'
def norm(x):
    return re.sub('[AB][12]$','',re.sub('[^A-Z0-9]','',str(x)))
ref=pd.read_csv(d/'reference.csv.gz',keep_default_na=False)
docs=pd.read_csv(d/'documents.csv')
known=set(ref.key)|set(ref.ik.str[:14])
scaf=set(ref.bm)
docnum=set(docs.patent_id.dropna().map(norm))
def mark(frame):
    x=frame.copy()
    z=x.smiles.map(Chem.MolFromSmiles)
    assert z.notna().all()
    x['hac']=z.map(lambda m:m.GetNumHeavyAtoms())
    x['connect']=z.map(lambda m:Chem.MolToInchiKey(m)[:14])
    x['scaffold']=z.map(lambda m:MurckoScaffoldSmiles(mol=m,includeChirality=False))
    x['old_scaffold']=x.scaffold.isin(scaf)
    x['old']=x.connect.isin(known)
    return x
ab=[]
for label,f,fi in [('A','US20110294826A1','assay'),('B','US20240083881A1','T4')]:
    u=pd.read_csv(local/f'{f}_{fi}.csv').iloc[:,:3]
    u.columns=['example','v1','v2']
    for j in ['v1','v2']:
        u[j]=pd.to_numeric(u[j],errors='coerce')
        if label=='A': u[j]=(u[j]*1000).round(9)
    u=u.merge(pd.read_csv(local/f'{f}_structure.csv')[['example','smiles']],validate='1:1')
    u=mark(u)
    assert not u.old.any() and norm(f) not in docnum
    u['patent']=f
    u['tier']='prior'
    u['id']=label+u.example.astype(str)
    ab.append(u)
ab=pd.concat(ab,ignore_index=True)
assert ab.groupby('connect').patent.nunique().max()==1
a=pd.read_csv(d/'bdb.csv.gz',dtype=str,keep_default_na=False)
a['patent']=a.patent.map(norm)
a['date']=pd.to_datetime(a.published,errors='raise')
a['t']=a.entry.str[:4]
a['nm']=pd.to_numeric(a.ic50,errors='coerce')
a['exact']=a.nm.ge(0.001)&a.nm.lt(1e6)
a['monomer']=a.monomer.astype(int)
a['key']=a.ik.str[:14]
a['seen']=a.key.isin(known)
print('BDB',len(a),a.patent.nunique(),a.date.min(),a.date.max())
ledger=[];ex=[]
for pat,g in a.sort_values(['date','patent']).groupby('patent',sort=False):
    y=g[g.exact]
    both=y.groupby('monomer').t.nunique().eq(2)
    k=both[both].index
    remain=y[y.monomer.isin(k)&~y.seen]
    reason=''
    if g.date.min()<pd.Timestamp('2024-01-01'): reason='before_2024'
    elif pat in docnum:reason='known_patent'
    elif len(g)>=30 and y.nm.nunique()<=12:reason='low_diversity'
    elif len(k)<2:reason='insufficient_exact'
    elif remain.monomer.nunique()<2:reason='insufficient_unseen'
    elif any(g.groupby('t').assay.nunique()!=1) or g.assay.eq('').any() or g.target.str.contains('583-855',regex=False).any(): reason='ambiguous_assay'
    elif pat=='US12419873':reason='duplicate_table_of_US11919896'
    else:
        ambiguous=remain[remain.duplicated(['monomer','t'],keep=False)].monomer.unique()
        if len(ambiguous):
            assert pat=='US20240132525' and list(ambiguous)==[669995]
            remain[remain.monomer.isin(ambiguous)].to_csv(d/'ambiguous_monomer.csv',index=False)
            remain=remain[~remain.monomer.isin(ambiguous)]
        assert remain.groupby(['monomer','t']).size().max()==1
        remain=remain.copy()
        remain['smiles']=remain.smiles.str.split().str[0]
        assert not remain.smiles.str.contains('.',regex=False).any()
        assert set(remain.org)<=set(['Human','Homo sapiens'])
        cols=['monomer','nm','rsid','assay']
        x=remain[remain.t=='JAK1'][cols+['smiles','key','ligand','doi']].merge(remain[remain.t=='JAK2'][cols],on='monomer',suffixes=('1','2'),validate='1:1')
        x=mark(x.rename(columns={'nm1':'v1','nm2':'v2'}))
        assert (x.connect==x.key).all() and not x.old.any()
        x=x[x.hac.between(15,75)].copy()
        x['patent']=pat
        x['tier']='new_clean' if not g.seen.any() else 'mixed'
        x['id']='M'+x.monomer.astype(str)
        x['example']=x.monomer
        ex.append(x)
        reason=x.tier.iloc[0] if len(x) else 'size'
    ledger.append([pat,g.published.iloc[0],g.institution.iloc[0],g.doi.iloc[0],len(g),g.monomer.nunique(),y.nm.nunique(),len(k),g[g.seen].monomer.nunique(),remain.monomer.nunique(),reason])
led=pd.DataFrame(ledger,columns='patent published institution doi records monomers distinct_nM dual_exact seen_monomers new_dual decision'.split())
led.to_csv(d/'screen.csv',index=False)
print(led.decision.value_counts())
print(led[led.decision.isin(['new_clean','mixed'])].to_string(index=False))
b=pd.concat(ex,ignore_index=True)
assert not b.connect.isin(pd.read_csv(local/'overlap.csv').connectivity).any()
shared=b.groupby('connect').patent.transform('nunique').gt(1)
b[shared].to_csv(d/'cross_source_exclusions.csv',index=False)
b=b[~shared].copy()
assert b.id.is_unique
pd.concat([ab,b],ignore_index=True).to_csv(d/'entities.csv',index=False)
# Rebuild the whole graph even for A and B, including the incomplete molecules for bounds.
allmol=pd.concat([ab,b],ignore_index=True)
assert allmol.id.is_unique
if os.environ.get('SKIP_FRAGMENT','0')!='1':
    work=d/'fragment'
    work.mkdir(exist_ok=True)
    smi=work/'c.smi'
    smi.write_text(''.join(f'{r.smiles} {r.id}\n' for r in allmol.itertuples()),encoding='ascii')
    exe=shutil.which('mmpdb')
    for c in [[exe,'fragment','c.smi','--num-cuts','1','--cut-smarts','cut_all','--min-heavies-total-const-frag','10','--delimiter','space','-j','4','-o','c.fragdb'],[exe,'index','c.fragdb','--out','csv.gz','--max-variable-heavies','10','-o','c.csv.gz']]:
        q=subprocess.run(c,cwd=work,capture_output=True)
        if q.returncode:raise RuntimeError(q.stderr.decode(errors='replace')[-1000:])
    p=pd.read_csv(work/'c.csv.gz',sep='\t',header=None,names=['sm1','sm2','i','j','change','core'])
    lookup=allmol.set_index('id')
    p['patent']=p.i.map(lookup.patent)
    p=p[(p.patent==p.j.map(lookup.patent))&(p.i.map(lookup.connect)!=p.j.map(lookup.connect))].copy()
    p['ncore']=p.core.map(lambda s:Chem.MolFromSmiles(s).GetNumHeavyAtoms())
    p['u']=['|'.join(sorted((i,j))) for i,j in zip(p.i,p.j)]
    p=p[p.ncore>=10].sort_values(['u','ncore','core'],ascending=[True,False,True]).drop_duplicates('u')
    p[['patent','i','j','core','change','ncore']].to_csv(d/'graph.csv',index=False)
    fix=pd.read_csv(local/'pairs.csv')
    for label,name in zip('AB',ab.patent.unique()):
        kk=fix[fix.publication==name]
        assert set(p[p.patent==name].u)=={'|'.join(sorted((label+str(a),label+str(b)))) for a,b in zip(kk.example1,kk.example2)}
    print(p.groupby('patent').size())
