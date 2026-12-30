import json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score
B=Path(sys.argv[1]);R=Path(sys.argv[2]);GATE=len(sys.argv)>3
d=pd.read_csv(B/'meta.csv',dtype=str,keep_default_na=False)
d=d[(d['sampling site']=='RIGHT')&d.crc.isin(['0','1'])].reset_index(drop=True);assert len(d)==113
x=pd.read_csv(B/'in/matrix.csv.gz',usecols=['ID_REF',*d.description]).set_index('ID_REF')[list(d.description)]
floored=int((x<1).to_numpy().sum());v=np.log2(x.clip(lower=1).to_numpy())
ref=np.sort(v,axis=0).mean(1);v=np.column_stack([np.interp(rankdata(c),np.arange(1,len(c)+1),ref) for c in v.T])
import gzip
with gzip.open(B/'in/GPL10558.annot.gz','rt',encoding='utf-8',errors='replace') as f:
    skip=next(i for i,l in enumerate(f) if l.startswith('ID\t'))
a=pd.read_csv(B/'in/GPL10558.annot.gz',sep='\t',skiprows=skip,dtype=str,keep_default_na=False,usecols=['ID','Gene symbol','Gene ID'],quoting=3)
a=a[~a['Gene ID'].str.contains('///')&~a['Gene symbol'].str.contains('///')&(a['Gene symbol']!='')].set_index('ID')
p=pd.DataFrame({'mean':v.mean(1)},index=x.index).join(a,how='inner')
tiers=pd.read_csv(R/'results/tables/field_gene_evidence_tiers.csv')
mp=pd.read_csv(R/'data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv',dtype=str).dropna(subset=['gene_symbol','entrez_id'])
ez=mp.drop_duplicates('gene_symbol').set_index('gene_symbol').entrez_id.str.replace(r'\.0$','',regex=True)
p=p.sort_values('mean',ascending=False);byid=p[p['Gene ID']!=''].reset_index().drop_duplicates('Gene ID').set_index('Gene ID');bysym=p.reset_index().drop_duplicates('Gene symbol').set_index('Gene symbol')
col='ID_REF' if 'ID_REF' in byid else 'index'
row={}
for g in tiers.gene_symbol:
    e=ez.get(g)
    if isinstance(e,str): 
        if e in byid.index: row[g]=byid.loc[e,col]
    elif g in bysym.index: row[g]=bysym.loc[g,col]
pos=pd.Series(np.arange(len(x)),index=x.index);genes=list(row);E=pd.DataFrame(v[[pos[row[g]] for g in genes]],index=genes)
sex=d.gender.to_numpy();gate={}
for s in ['XIST','RPS4Y1']:
    q=p[p['Gene symbol']==s].index[0];u=v[pos[q]];gate[s]=roc_auc_score(sex=='1',u)
print('floored',floored,'matched genes',len(E),'sex gate AUC',gate)
if not(min(gate.values())<.05 and max(gate.values())>.95): sys.exit('GATE FAILED')
if GATE: sys.exit()
y=(d.crc=='1').to_numpy().astype(int);n1,n0=y.sum(),(1-y).sum();assert (n1,n0)==(106,7)
sign=np.sign(tiers.set_index('gene_symbol').u0_log2fc).reindex(genes).to_numpy()
P=E.rank(axis=0,pct=True).to_numpy();P=np.where(sign[:,None]>0,P,1-P);P=pd.DataFrame(P,index=genes)
def fast(s,yy): r=rankdata(s);k=yy.sum();return (r[yy==1].sum()-k*(k+1)/2)/(k*(len(yy)-k))
def boot(s,yy):
    g=np.random.default_rng(42);i1,i0=np.where(yy==1)[0],np.where(yy==0)[0]
    return np.quantile([fast(s[k],yy[k]) for k in (np.r_[g.choice(i1,len(i1)),g.choice(i0,len(i0))] for _ in range(2000))],[.025,.975])
def score(gs,keep=slice(None)):
    m=[g for g in gs if g in P.index];s=P.loc[m].mean().to_numpy()[keep];yy=y[keep];auc=roc_auc_score(yy,s);assert abs(auc-fast(s,yy))<1e-12
    g=np.random.default_rng(42);A=P.to_numpy()[:,keep];null=np.array([fast(A[g.choice(len(A),len(m),replace=False)].mean(0),yy) for _ in range(1000)])
    lo,hi=boot(s,yy);return dict(measurable=m,absent=[g for g in gs if g not in P.index],n_crc=int(yy.sum()),n_control=int((1-yy).sum()),auc=auc,ci_low=lo,ci_high=hi,random_median=float(np.median(null)),random_p95=float(np.quantile(null,.95)),fraction_random_at_or_above=float((null>=auc).mean())),s
panel=['CLC','DYNC1H1','FOS','VIP','SNORA12'];stress=pd.read_csv(R/'config/immediate_early_stress_genes.tsv',sep='\t').gene_symbol.tolist()
out={};out['primary'],s1=score(panel);out['stress'],s2=score(stress)
adult=d.geo_accession.ne('GSM4888361').to_numpy();out['primary_without_17_year_old'],_=score(panel,np.where(adult)[0])
q=out['primary'];q['verdict']='Signal seen under matched collection (preliminary)' if q['ci_low']>.5 and q['auc']>q['random_p95'] else 'not shown'
out['panel_genes']=[dict(gene=g,probe=row.get(g),direction_gse44076=float(sign[genes.index(g)]),auc_in_expected_direction=fast(P.loc[g].to_numpy(),y),mean_percentile=float(E.rank(pct=True).loc[g].mean())) for g in q['measurable']]
t1=pd.read_csv(R/'results/tables/final_high_confidence_field_signature.csv').gene_symbol.tolist();assert len(t1)==107
m=[g for g in t1 if g in E.index];Y=E.loc[m].to_numpy().T;sg=sign[[genes.index(g) for g in m]]
C=np.column_stack([np.ones(113),d.age.astype(float),(sex=='1').astype(float),pd.get_dummies(d.batchnumber,drop_first=True).to_numpy(float)])
def coef(yy): return np.linalg.lstsq(np.column_stack([C,yy]),Y,rcond=None)[0][-1]
c=coef(y);obs=float((np.sign(c)==sg).mean());g=np.random.default_rng(42);b=d.batchnumber.to_numpy();null=[]
for _ in range(1000):
    yy=y.copy()
    for k in np.unique(b): i=np.where(b==k)[0];yy[i]=g.permutation(yy[i])
    null.append((np.sign(coef(yy))==sg).mean())
null=np.array(null);out['tier1_direction']=dict(measurable=len(m),absent=[g for g in t1 if g not in E.index],same_direction=int((np.sign(c)==sg).sum()),fraction=obs,null_median=float(np.median(null)),null_p95=float(np.quantile(null,.95)),p_one_sided=float((1+(null>=obs).sum())/1001))
out['checks']=dict(values_below_1_set_to_1=floored,matched_genes=len(E),sex_gate_auc=gate)
json.dump(out,open(B/'out/results.json','w'),indent=1,default=float)
d[['geo_accession','crc','age','gender','batchnumber']].assign(panel_score=s1,stress_score=s2).to_csv(B/'out/scores.csv',index=False)
pd.DataFrame(dict(gene=m,gse44076_sign=sg,gse161023_adjusted_log2fc=c)).to_csv(B/'out/tier1_directions.csv',index=False)
print(json.dumps(out,indent=1,default=float))
