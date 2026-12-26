"""Equal-size exploratory sensitivity for lineage effects, not an inferential test."""
from pathlib import Path
import numpy as np
import pandas as pd
from analyze_all import pc, reconstruction, summarize
from analyze_yeast import spearman
ROOT=Path(__file__).parent/'all_results'
assign=pd.read_csv(ROOT/'assignments.csv')
rows=[]
for key in 'AB':
    names=pd.read_csv(ROOT/f'{key}_all_standardized.csv',index_col=0).columns.tolist()
    x=assign[(assign.dataset==key)&(assign.lineage=='all')&(assign['rank']=='2')]; lab=x.set_index('condition').loc[names,'rank2_group'].to_numpy()
    wild=pd.read_csv(ROOT/f'{key}_wild_standardized.csv',index_col=0); n=len(wild)
    for group in ['dom','unassigned','wild']:
        df=pd.read_csv(ROOT/f'{key}_{group}_standardized.csv',index_col=0).loc[:,names]; rng=np.random.default_rng(1234)
        for i in range(200 if group!='wild' else 1):
            v=df.to_numpy() if group=='wild' else df.to_numpy()[np.sort(rng.choice(len(df),n,replace=False))]
            if np.any(np.ptp(v,axis=0)==0): raise ValueError('constant subset')
            z=(v-v.mean(0))/v.std(0,ddof=1);u,s,vt,_=pc(z)
            for rank in (2,'full'):
                q=summarize(spearman(reconstruction(z,u,s,vt,rank)),lab)
                rows.append(dict(dataset=key,lineage=group,rank=str(rank),draw=i+1,n=n,between_median=q['between_median'],negative_fraction=q['negative_fraction']))
raw=pd.DataFrame(rows); raw.to_csv(ROOT/'balanced_draws.csv',index=False)
g=raw.groupby(['dataset','lineage','rank','n'])[['between_median','negative_fraction']].agg(['median',lambda x:x.quantile(.05),lambda x:x.quantile(.95)]); g.columns=['between_median','between_p05','between_p95','negative_median','negative_p05','negative_p95'];g.to_csv(ROOT/'balanced_summary.csv');print(g.round(4).to_string())
