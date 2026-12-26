"""Compare newly fitted partitions while measuring correlations on fixed pairs."""
from analyze_all import (INPUT, OUTPUT, prepare, pc, spearman, reconstruction,
                         cut, average_linkage, summarize, aligned_count)
import numpy as np
import pandas as pd
rows=[]; curves={}
for key in 'ABCDE':
 z,*_=prepare(pd.read_csv(INPUT/f'{key}.csv',index_col=0))
 u,s,v,t=pc(z);curves[key]=pd.Series(t,index=np.arange(1,len(t)+1))
 for h in [2,80,90,95,100]:
  r=2 if h==2 else int(np.searchsorted(t,h/100))+1 if h<100 else 'full'
  c=spearman(reconstruction(z,u,s,v,r)); lab=cut(average_linkage(c),(2,))[2]
  if h==2: base=lab
  # Keep rank-two labels fixed so changes in membership do not change the pairs.
  a=summarize(c,base)
  rows.append([key,h,r,round(t[r-1]*100,3) if h<100 else 100,aligned_count(base,lab,2),a['between_median'],round(a['negative_fraction']*100,2)])
pd.DataFrame(curves).to_csv(OUTPUT/'curves.csv')
out=pd.DataFrame(rows,columns=['dataset','target','rank','pct','match','median','negative_pct'])
out.to_csv(OUTPUT/'thresholds.csv',index=False);print(out)

