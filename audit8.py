import pandas as pd,numpy as np
def read(name):return pd.read_csv(name+'.csv',keep_default_na=False)
z=read('estimates8');f=read('folds8')
for k,g in z.groupby(['sample','adjust','anchor']):
 d=f[(f['sample']==k[0])&(f.adjust==k[1])&(f.anchor==k[2])].pivot(index='paper',columns='model',values='score')
 for x in g.itertuples():
  t=d[x.model]-d[x.ref]
  assert len(t)==x.papers and np.allclose([d[x.model].sum(),t.sum(),np.sqrt(len(t))*t.std()],[x.elpd,x.delta,x.se],atol=1e-9,rtol=0)
a=read('eligible8');s=a.groupby('paper').W.max()
assert (len(a),len(s),a.pool.nunique(),(s>18).sum(),(s>24).sum(),(s>=36).sum())==(113,20,48,8,5,1)
assert not a.duplicated(['number','pool','W']).any()
assert (a.groupby(['paper','pool']).F.nunique().groupby(level=0).max()>1).sum()==4
assert set(read('audit17').archive_key)==set(read('arms').paper)
r=read('verify8');assert len(r)==987 and r.error.abs().max()<1e-10
e=read('estimates')
for x in read('source8').iloc[:5].itertuples():
 c='Delta' if x.omit=='primary' else next(k for k in e.case if k.startswith('omit:'+x.omit))
 b=e[(e.case==c)&(e.anchor==24)&(e.gamma==1)].set_index('model')
 assert np.allclose([b.loc['sqrt','med'],b.loc['linear','delta']],[x.root,x.linear],atol=1e-10,rtol=0)
print('Expanded analyses checked:',len(z),'fits and',len(f),'scores')
