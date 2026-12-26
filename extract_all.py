"""Extract all five named phenotype objects from the public supplementary RData (XDR)."""
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from extract_pheno import XdrReader

ROOT=Path(__file__).parent
OUT=ROOT/'all_inputs'

def attrs(a):
    d={}
    while a is not None:
        k,v,a=a; d[k]=v
    return d

def frame(obj):
    vals,a=obj; a=attrs(a)
    return pd.DataFrame(dict(zip(a['names'],[v.astype(v.dtype.newbyteorder('=')) if isinstance(v,np.ndarray) else v for v in vals])))

def matrix(obj):
    vals,a=obj; a=attrs(a)
    return pd.DataFrame(vals.reshape(tuple(a['dim']),order='F').astype(float),index=a['dimnames'][0],columns=a['dimnames'][1])

def numeric(x):
    return x.replace({'NA':None}).apply(pd.to_numeric,errors='raise').astype(float)

def main():
    OUT.mkdir(exist_ok=True)
    r=XdrReader(gzip.decompress((ROOT/'additional file 3.Rdata').read_bytes()))
    assert r.read(7)==b'RDX3\nX\n'; assert r.integer()==3
    r.integer();r.integer();r.read(r.integer());assert r.integer()==1026 and r.value()=='growth_pheno';assert r.integer()==531 and r.integer()==5
    objs=[r.value() for i in range(5)]; assert attrs(r.value())['names']==['pheno1','pheno2','pheno3','pheno4','pheno5']
    a=frame(objs[0]); a=a.set_index('Standard name'); assert a.index.is_unique
    a.iloc[:,:8].to_csv(OUT/'A_metadata.csv',index_label='strain')
    A=numeric(a.iloc[:,8:]); B=matrix(objs[1]); c=frame(objs[2]); c=c[c['Variable']=='Efficiency'].copy(); print('C selected before duplicate removal:',c.shape,'duplicates',c['Environment'][c['Environment'].duplicated()].tolist())
    dup=c.index[c['Environment']=='Methanol 2%']; assert len(dup)==2
    c=c.drop(dup[1]); assert c['Environment'].is_unique
    c[['Environment','Type']].to_csv(OUT/'C_conditions_metadata.csv',index=False)
    C=numeric(c.set_index('Environment').iloc[:,2:]).T
    D=matrix(objs[3]); E=matrix(objs[4]); frames=dict(A=A,B=B,C=C,D=D,E=E)
    for key, df in frames.items():
        assert df.index.is_unique and df.columns.is_unique
        assert np.isfinite(df.to_numpy()[~df.isna().to_numpy()]).all()
        df.to_csv(OUT/f'{key}.csv',index_label='strain')
        retained=df[df.isna().mean(axis=1)<.1]
        print(key,'actual',df.shape,'missing',df.isna().sum().sum(),'retained',retained.shape,'remaining missing',retained.isna().sum().sum(),'allmissing rows/cols',df.isna().all(axis=1).sum(),df.isna().all(axis=0).sum(), 'constant observed after screening', (retained.nunique()==1).sum())
    print('clade metadata:',a['Clade_class'].value_counts(dropna=False).to_dict()); print('B matched',B.index.isin(a.index).sum(),'B clades',a['Clade_class'].reindex(B.index).value_counts(dropna=False).to_dict())
if __name__=='__main__':main()

