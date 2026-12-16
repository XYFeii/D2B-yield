from ra import *
import json
a=pd.read_csv('predictions.csv')
m,j,t=joblib.load('heldout.joblib')
assert j==0
trees=[]
for estimator in m.estimators_:
    q=estimator.tree_
    trees.append([q.feature.tolist(),q.threshold.tolist(),q.children_left.tolist(),q.children_right.tolist(),q.value.ravel().tolist()])
text=open('template.txt').read().replace('TREES',json.dumps(trees,separators=(',',':'))).replace('ROWS',a[[B]+C+[Y,'pred_pct']].to_json(orient='values')).replace('INPUTS',json.dumps(features(a)[0].astype('float32').astype(float).tolist()))
open('TestRA.html','w').write(text)
