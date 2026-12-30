import sys,time,yaml,numpy as np,pandas as pd
sys.path.insert(0,'.')
from joblib import Parallel,delayed
from sklearn.model_selection import GridSearchCV
from sklearn.metrics import f1_score,roc_auc_score
from src.modeling.pipelines import build_pipeline,parameter_grid
from src.modeling.splitters import stratified_group_splits
m=yaml.safe_load(open('config/analysis.yaml'))['modeling']
X=pd.read_parquet('data/processed/GSE44076_gene_expression_raw_cel_rma.parquet').set_index('gene_symbol');md=pd.read_csv('data/metadata/gse44076_samples.csv');md=md[md.tissue_class.isin(['healthy','adjacent_normal'])]
x=X[md.geo_accession].T.to_numpy();y0=md.tissue_class.to_numpy();g=md.donor_or_patient_group.to_numpy();s=m['seeds'][0]
def one(i):
    y=y0 if i<0 else np.random.default_rng(1000+i).permutation(y0); f=[];p=np.zeros(len(y));tr=[]
    for a,b in stratified_group_splits(y,g,5,s):
        c=GridSearchCV(build_pipeline('elastic_net',s,m).set_params(memory=None),parameter_grid('elastic_net',m),scoring='f1_macro',cv=stratified_group_splits(y[a],g[a],4,s),n_jobs=1).fit(x[a],y[a])
        f.append(f1_score(y[b],c.predict(x[b]),average='macro'));p[b]=c.predict_proba(x[b])[:,1];tr.append(f1_score(y[a],c.predict(x[a]),average='macro'))
    return i,np.mean(f),roc_auc_score(y==c.classes_[1],p),np.mean(tr)
t=time.time();print('obs',one(-1),time.time()-t,flush=True)
n=int(sys.argv[1]);r=np.array(Parallel(n_jobs=2)(delayed(one)(i) for i in range(n)))
pd.DataFrame(r,columns=['perm','f1','auc','train_f1']).to_csv(sys.argv[2],index=False);print('null f1 mean/sd/max',r[:,1].mean(),r[:,1].std(ddof=1),r[:,1].max(),'auc mean/max',r[:,2].mean(),r[:,2].max(),'train f1',r[:,3].mean(),time.time()-t)
