from ra import *
d=pd.read_csv('records.csv')
dev=d[d.split=='dev'];test=d[d.split=='test']
assert set(dev[B]).isdisjoint(test[B])
assert len(dev)==878 and len(test)==272
assert pd.read_csv('folds.csv').groupby(B).split.nunique().max()==1
a=predict('heldout',test)
assert np.allclose(a.pred_pct,pd.read_csv('predictions.csv').pred_pct)
assert abs(mean_absolute_error(a[Y],a.pred_pct)-23.581654)<1e-5
assert predict('full',d).pred_pct.between(0,100).all()
print('PASS: split, folds, 272 test predictions, MAE, 1150 full-model inputs')
