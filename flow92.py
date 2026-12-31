from frequency8 import *
D,a=dataset('full')
b=pd.read_csv('arms.csv')
steps=[]
for name,g in [('archive',d),('active',d[(d.W>0)&(d.F>0)]),('whole',d[(d.W>0)&(d.F>0)&(d['hyp.whole.or.fiber']=='whole')]),('eligible',data('review')),('distinct',a),('matched',b)]:
 steps.append([name,len(g),g.paper.nunique(),g.number.nunique(),g.pool.nunique()])
pd.DataFrame(steps,columns='stage rows reports numbers pools'.split()).to_csv('flow92.csv',index=False)
rows=[]
for track,A in [('matched',b),('expanded',a)]:
 for p,g in A.groupby('paper'):
  n=int(g.groupby('group').n.max().sum())
  n={'Hammarström2020':34,'Longo2022':28,'Mitchell2012':18,'Sooneste2013':7,'Barcelos2018':19,'Van Vossel2023':21}.get(p,n)
  meas=sorted(set('MV' if 'Volume' in m else 'CSA' if 'CSA' in m or 'Area' in m else 'MT' for m in g.measure))
  design={'Hammarström2020':'W','Longo2022':'M','Mitchell2012':'M','Sooneste2013':'W','Barcelos2018':'M','Van Vossel2023':'W'}.get(p,'P')
  rows.append([track,p,n,design,g['train.status'].iloc[0],g.weeks.iloc[0],'+'.join(meas),g.pool.nunique(),len(g)-g.pool.nunique(),g.W.min(),g.W.max()])
x=pd.DataFrame(rows,columns='track paper proxyN design status weeks mode pools contrasts low high'.split())
x.to_csv('reports92.csv',index=False)
print(x.groupby('track').proxyN.sum());print(x.to_string(index=False))
f=pd.read_csv('replicates_u18.csv')
r=[]
for i,j in [('sqrt','linear'),('sqrt','sqrtcap18'),('sqrt','sqrtcap24'),('linear','cap18'),('linear','cap24')]:
 def rate(i,j):
  h=f[f.truth==i];return (h[i]>h[j]).mean()
 p,q=rate(i,j),rate(j,i);r.append([i,j,p,q,(p+q)/2])
pd.DataFrame(r,columns='a b p q balanced'.split()).to_csv('pairs92.csv',index=False)
# One targeted denominator diagnostic, leaving archive n unchanged.
rows,_=job('withoutVV')
pd.DataFrame(rows,columns=pd.read_csv('estimates8.csv').columns).to_csv('frequency92.csv',index=False)
