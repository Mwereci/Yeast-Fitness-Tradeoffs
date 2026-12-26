"""Five datasets and A/B lineage analysis. Independent NumPy implementation."""
from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import permutations
import platform, time, warnings
import numpy as np
import pandas as pd
from analyze_yeast import knn_fill, spearman, average_linkage, cut

ROOT=Path(__file__).parent
INPUT=ROOT/'all_inputs'; OUTPUT=ROOT/'all_results'

def prepare(df):
    raw=df.to_numpy(float)
    keep=np.isnan(raw).mean(axis=1)<.1
    observed=raw[keep]
    filled=knn_fill(observed)
    good=np.ptp(filled,axis=0)>0  # exact constant conditions after filling
    clean=filled[:,good]
    z=(clean-clean.mean(0))/clean.std(0,ddof=1)
    assert np.isfinite(z).all()
    audit=dict(raw_strains=len(raw),raw_conditions=raw.shape[1],raw_cells=raw.size,raw_missing=int(np.isnan(raw).sum()),retained_strains=int(keep.sum()),excluded_strains=int((~keep).sum()),pre_constant_cells=filled.size,pre_constant_imputed=int(np.isnan(observed).sum()),removed_constant_conditions=int((~good).sum()),analysis_conditions=int(good.sum()),analysis_cells=clean.size,analysis_imputed=int(np.isnan(observed[:,good]).sum()),analysis_observed=int(np.isfinite(observed[:,good]).sum()),removed_names='; '.join(df.columns[~good]))
    return z, list(df.columns[good]), df.index[keep], audit

def pc(z):
    u,s,vt=np.linalg.svd(z,full_matrices=False)
    return u,s,vt,np.cumsum(s*s)/np.sum(s*s)

def reconstruction(z,u,s,vt,rank):
    return z if rank=='full' else (u[:,:rank]*s[:rank])@vt[:rank]

def consensus(z,repeats=1000):
    rng=np.random.default_rng(1234); n,m=z.shape; klist=list(range(2,min(8,int(.8*m))+1)); observed=np.zeros((m,m),dtype=np.int32); same={k:np.zeros_like(observed) for k in klist}; valid=invalid=0
    while valid<repeats:
        c=np.sort(rng.choice(m,int(.8*m),replace=False)); a=np.sort(rng.choice(n,int(.8*n),replace=False)); sample=z[np.ix_(a,c)]
        if np.any(np.ptp(sample,axis=0)==0):
            invalid+=1
            if invalid>10000: raise ValueError('too many constant resamples')
            continue
        corr=np.corrcoef(sample,rowvar=False)
        if not np.isfinite(corr).all(): raise ValueError('nonfinite resample')
        g=cut(average_linkage(corr),klist); ix=np.ix_(c,c); observed[ix]+=1
        for k,lab in g.items(): same[k][ix]+=lab[:,None]==lab[None,:]
        valid+=1
    lo=np.tril_indices(m,-1); assert (observed[lo]>0).all()
    pac={k:float(np.mean(((same[k][lo]/observed[lo])>.1)&((same[k][lo]/observed[lo])<=.9))) for k in klist}
    return pac,invalid

def summarize(corr,lab):
    lo=np.tril_indices(len(lab),-1); x=corr[lo]; w=(lab[:,None]==lab[None,:])[lo]
    return dict(within_pairs=int(w.sum()),between_pairs=int((~w).sum()),within_median=float(np.median(x[w])),between_median=float(np.median(x[~w])),negative_between=int((x[~w]<0).sum()),negative_fraction=float(np.mean(x[~w]<0)))

def aligned_count(base,other,k):
    return max(int(np.sum(np.take(labels,other-1)==base)) for labels in permutations(range(1,k+1)))

def worker(task):
    key,group,rank,z,names,ref2,ref3,pop_labels=task
    u,s,vt,variance=pc(z); R=reconstruction(z,u,s,vt,rank); corr=spearman(R); tree=average_linkage(corr); labs=cut(tree,range(2,min(8,len(names)-1)+1)); p,invalid=consensus(R)
    summary=dict(dataset=key,lineage=group,rank=str(rank),variance=1.0 if rank=='full' else float(variance[rank-1]),strains=z.shape[0],conditions=len(names),PAC2=p[2],PAC3=p[3],optimal_k=';'.join(str(k) for k,v in p.items() if v==min(p.values())),match2=aligned_count(ref2,labs[2],2),match3=aligned_count(ref3,labs[3],3),size2_min=min(Counter(labs[2]).values()),size2_max=max(Counter(labs[2]).values()),invalid_resamples=invalid)
    summary.update(summarize(corr,ref2))  # fixed rank-two labels within same dataset/lineage
    own=summarize(corr,labs[2]); summary.update({'own_'+k:v for k,v in own.items()})
    if pop_labels is not None:
        ref=np.array([pop_labels[c] for c in names]); assert len(set(ref))==2
        summary.update({'population_'+k:v for k,v in summarize(corr,ref).items()}); summary['population_match2']=aligned_count(ref,labs[2],2)
    detail=[dict(dataset=key,lineage=group,rank=str(rank),k=k,PAC=value,min_cluster_size=min(Counter(labs[k]).values()),sizes=';'.join(map(str,sorted(Counter(labs[k]).values())))) for k,value in p.items()]
    assignments=[dict(dataset=key,lineage=group,rank=str(rank),condition=name,rank2_group=int(ref2[i]),current_group=int(labs[2][i]),rank2_group3=int(ref3[i]),current_group3=int(labs[3][i])) for i,name in enumerate(names)]
    if rank in (2,'full'):
        tag=f'{key}_{group}_{rank}'
        pd.DataFrame(corr,index=names,columns=names).to_csv(OUTPUT/f'{tag}_spearman.csv')
        pd.DataFrame(tree,columns=['left','right','distance']).to_csv(OUTPUT/f'{tag}_tree.csv',index=False)
    return summary,detail,assignments

def main():
    OUTPUT.mkdir(exist_ok=True)
    meta=pd.read_csv(INPUT/'A_metadata.csv',index_col=0)['Clade_class']; audits=[]; tasks=[]; pop={}
    for key in 'ABCDE':
        df=pd.read_csv(INPUT/f'{key}.csv',index_col=0)
        groups=['all','dom','wild','unassigned'] if key in 'AB' else ['all']
        for group in groups:
            subset=df if group=='all' else df.loc[meta.reindex(df.index)==group]
            z,names,strains,audit=prepare(subset)
            audits.append(dict(dataset=key,lineage=group,**audit)); pd.DataFrame(z,index=strains,columns=names).to_csv(OUTPUT/f'{key}_{group}_standardized.csv',index_label='strain')
            u,s,vt,var=pc(z); corr=spearman(reconstruction(z,u,s,vt,2)); base=cut(average_linkage(corr),(2,3));
            if group=='all':pop[key]=dict(zip(names,base[2]))
            ranks=[2,3,5,10,'full'] if group=='all' else [2,'full']
            for rank in ranks:tasks.append((key,group,rank,z,names,base[2],base[3],None if group=='all' else pop[key]))
    pd.DataFrame(audits).to_csv(OUTPUT/'audit.csv',index=False)
    # Start expensive C jobs first, then other groups; fixed independent seed per task.
    tasks.sort(key=lambda t: (t[0]!='C',t[0],t[1],str(t[2])))
    summaries=[]; details=[]; assignments=[]; start=time.time()
    with ProcessPoolExecutor(max_workers=4) as executor:
        futures={executor.submit(worker,task):task[:3] for task in tasks}
        for f in as_completed(futures):
            a,b,c=f.result();summaries.append(a);details+=b;assignments+=c
            print(f"{len(summaries)}/{len(tasks)}",futures[f], 'PAC2',round(a['PAC2'],4),'minK',a['optimal_k'],'negative',round(a['negative_fraction'],4),'invalid',a['invalid_resamples'],'elapsed',round(time.time()-start),flush=True)
            pd.DataFrame(summaries).sort_values(['dataset','lineage','rank']).to_csv(OUTPUT/'summary.csv',index=False)
            pd.DataFrame(details).sort_values(['dataset','lineage','rank','k']).to_csv(OUTPUT/'pac.csv',index=False)
            pd.DataFrame(assignments).sort_values(['dataset','lineage','rank','condition']).to_csv(OUTPUT/'assignments.csv',index=False)
    assert len(summaries)==37
    (OUTPUT/'session.txt').write_text(f'Python {platform.python_version()}, NumPy {np.__version__}, pandas {pd.__version__}\n1000 valid resamples, 80% strains and 80% conditions without replacement, seed 1234 (PCG64).\n',encoding='utf-8')
if __name__=='__main__':main()
