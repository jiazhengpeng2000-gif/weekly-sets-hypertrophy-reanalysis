from core7 import *
def read(k):return pd.read_csv(k+'.csv',keep_default_na=False)
a=read('arms');assert len(a)==99 and a.paper.nunique()==17
e=read('estimates');f=read('folds7')
assert len(e)==len(e.drop_duplicates(['case','gamma','anchor','model']))
for (c,g,b),z in e.groupby(['case','gamma','anchor']):
 q=f[(f.case==c)&(f.gamma==g)&(f.anchor==b)].pivot(index='paper',columns='model',values='score')
 assert q.shape==(z.P.iloc[0],len(z))
 for i in z.itertuples():
  assert np.allclose([q[i.model].sum(),*pair(q[i.model]-q[i.ref])],[i.elpd,i.delta,i.se],atol=1e-9,rtol=0)
d=read('curvature');assert np.allclose(d.K,-d.D*(1/(d.w2-d.w1)+1/(d.w3-d.w2)))
for suf in ['','_deposit']:
 r=read('recovery'+suf);assert np.allclose(r.groupby('truth')['first'].sum(),1)
 q=read('replicates'+suf)
 assert len(q)==3000 and (q[mods[:10]].idxmax(axis=1)==q.winner).all()
 assert (r['first']>=r.one).all() and (r.one>=r.two).all()
t=read('prospective')
assert (t.query('design=="A" or (design in ["C","P"] and rival not in ["15","18"])').ties==1).all()
assert read('verify7').error.abs().max()<1e-10 and read('verify7_curves').error.abs().max()<1e-12
rows=[]
for T in [12,14]:
 for i,w in enumerate(weeks(T)):
  for m in mods[:8]:
   v=curve(m);rows.append([T,i,m,w.mean(),v(w.mean()),v(w).mean(),v(w).mean()-v(w.mean())])
pd.DataFrame(rows,columns='weeks arm model W mean_input weekly_input gap'.split()).to_csv('jensen.csv',index=False)
rows=[]
for p,z in a.groupby('paper'):
 rows.append([p,int(len(z)),z.W.min(),z.W.max(),{'Enes2023':'Two arms with planned set increases every two weeks (+4 or +6 sets per step), one fixed comparator in formal phase','Aube2022':'Fixed quadriceps targets 12/18/24. Load adjusted.','Longo2022':'Two conditions used variable sets to match volume load, not a scheduled ramp.'}.get(p,'No planned upward set ramp identified in available coding. Week-level constancy unverified.')])
pd.DataFrame(rows,columns=['paper','records','low','high','schedule']).to_csv('schedules.csv',index=False)
print('Checks passed',len(e),'estimates',len(f),'scores')
