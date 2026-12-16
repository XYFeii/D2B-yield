"""Run from this directory. All preprocessing is local."""
import sys,joblib
import pandas as pd,numpy as np
from functools import lru_cache
from rdkit import Chem,DataStructs
from rdkit.Chem import Descriptors as D,rdFingerprintGenerator
from sklearn.ensemble import ExtraTreesRegressor,RandomForestRegressor
from sklearn.model_selection import GroupKFold
from sklearn.metrics import mean_absolute_error,r2_score,root_mean_squared_error
from sklearn.base import clone
B='BB smiles';S='scaffold smiles';Y='conversion_pct'
C=['AcOH_eq','TTIP_eq','concentration_mM','solvent']
fields=[S,B]+C
gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=512)
@lru_cache(None)
def canon(s):
    m=Chem.MolFromSmiles(str(s).strip())
    if not m or not m.GetNumAtoms():raise ValueError('Invalid SMILES '+str(s))
    return Chem.MolToSmiles(m)
def prepare():
    x,y=[pd.read_excel('RA.xlsx',sheet_name=i) for i in (1,2)]
    ds=[]
    for tag,a,ix in [('screen',x,[6,11,12,14,13,-1]),('report',y,[8,9,10,11,12,-1])]:
        d=a.iloc[:,ix].copy()
        d.columns=[B]+C+[Y]
        d[S]=canon(x['Core SMILES'][0])
        d[B]=d[B].map(canon)
        for c in C[:3]:d[c]=d[c].str.extract(r'(\d+)')[0].astype(int)
        d['sheet']=tag;d['excel_row']=a.index+2
        ds.append(d)
    d=pd.concat(ds,ignore_index=True)
    d[d[Y].isna()].to_csv('excluded.csv',index=False)
    d=d.dropna().reset_index(drop=True)
    assert len(d)==1150 and d[Y].between(0,100).all()
    rng=np.random.default_rng(42)
    first=set(ds[0][B]);other=set(ds[1][B])-first
    held=set(rng.choice(sorted(first),4,False))|set(rng.choice(sorted(other),10,False))
    d['split']=np.where(d[B].isin(held),'test','dev')
    d.to_csv('records.csv',index=False)
    return d
@lru_cache(None)
def desc(s):
    m=Chem.MolFromSmiles(s)
    q=['[CX3H1](=O)','[#6][CX3](=O)[#6]','[c][CX3](=O)','[CX3](=O)[CX4;H0,H1]','[C]=[C][CX3]=O']
    return np.array([D.MolWt(m),D.MolLogP(m),D.TPSA(m),D.NumHDonors(m),D.NumHAcceptors(m),D.RingCount(m),D.NumRotatableBonds(m),D.FractionCSP3(m)]+[len(m.GetSubstructMatches(Chem.MolFromSmarts(i))) for i in q])
@lru_cache(None)
def fp(s):return gen.GetFingerprint(Chem.MolFromSmiles(s))
def features(d):
    z=np.column_stack([d[C[:3]].values,(d.solvent=='DMA').astype(int),np.stack(d[B].map(desc))])
    return [z,np.column_stack([z,np.stack([np.asarray(fp(s)) for s in d[B]])])]
def metrics(y,p):return [mean_absolute_error(y,p),root_mean_squared_error(y,p),r2_score(y,p)]
def train():
    d=prepare();dev=d[d.split=='dev'].copy();test=d[d.split=='test'].copy()
    assert not set(dev[B])&set(test[B])
    xs=features(dev);y=dev[Y].values;rows=[];models=[]
    splits=list(GroupKFold(5).split(xs[0],y,dev[B]))
    for j,xx in enumerate(xs):
        for algo in [ExtraTreesRegressor,RandomForestRegressor]:
            for leaf in [1,4,12]:
                model=algo(n_estimators=100,min_samples_leaf=leaf,random_state=42,n_jobs=2)
                p=np.zeros(len(dev))
                for fold,(a,b) in enumerate(splits):
                    dev.iloc[b,dev.columns.get_loc('split')]='fold'+str(fold)
                    p[b]=clone(model).fit(xx[a],y[a]).predict(xx[b])
                rows.append([algo.__name__,j,leaf,*metrics(y,p)])
                models.append((model,j,p))
                print(rows[-1],flush=True)
    h=['MAE','RMSE','R2']
    cv=pd.DataFrame(rows,columns=['model','fingerprint','leaf']+h)
    cv.to_csv('search.csv',index=False)
    model,j,dev['oof']=models[cv.MAE.idxmin()]
    dev.to_csv('folds.csv',index=False)
    for name,t in [('heldout',dev),('full',d)]:
        fit=clone(model).fit(features(t)[j],t[Y])
        joblib.dump((fit,j,t[fields]),name+'.joblib',compress=3)
    test.to_csv('test.csv',index=False)
    test[fields].to_csv('example.csv',index=False)
    evaluate()
def predict(name,d):
    model,j,t=joblib.load(name+'.joblib')
    d=d.copy()
    for c in [S,B]:d[c]=d[c].map(canon)
    for c in [S]+C:
        if not d[c].isin(t[c]).all():raise ValueError('Outside trained domain: '+c)
    d['seen_BB']=d[B].isin(t[B])
    d['max_similarity']=[max(DataStructs.BulkTanimotoSimilarity(fp(s),list(map(fp,t[B].unique())))) for s in d[B]]
    d['carbonyl_match']=[bool(desc(s)[8:10].sum()) for s in d[B]]
    if not d.carbonyl_match.all():raise ValueError('Expected aldehyde or ketone')
    d['pred_pct']=model.predict(features(d)[j])
    return d
def evaluate():
    t=pd.read_csv('test.csv');d=pd.read_csv('folds.csv')
    a=predict('heldout',t)
    assert not a.seen_BB.any()
    a['baseline']=d[Y].mean()
    a=a.join(d.groupby(C)[Y].mean().rename('conditions'),on=C)
    a['abs_error']=(a[Y]-a.pred_pct).abs()
    a.to_csv('predictions.csv',index=False)
    a.groupby(B).abs_error.mean().to_csv('bb_error.csv')
    score=pd.DataFrame([[g,c,len(z),*metrics(z[Y],z[c])] for g,z in [('overall',a),*a.groupby('sheet')] for c in ['baseline','conditions','pred_pct']],columns=['group','method','n','MAE','RMSE','R2'])
    score.to_csv('metrics.csv',index=False);print(score.to_string(index=False))
if __name__=='__main__':
    if sys.argv[1]=='train':train()
    elif sys.argv[1]=='test':evaluate()
    elif sys.argv[1]=='predict':predict(sys.argv[2],pd.read_csv(sys.argv[3])).to_csv(sys.argv[4],index=False)
    else:raise ValueError('train | test | predict MODEL INPUT OUTPUT')
