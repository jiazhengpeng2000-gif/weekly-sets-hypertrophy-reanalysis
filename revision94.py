"""Full-credit coverage using the unchanged matched contrasts, and audit checks."""
from core7 import *
A=pd.read_csv('arms.csv')
rows=[]
D=sample()
for p,y,S,H,w,C,t,f in D:
 g=A[A.paper==p].reset_index(drop=True)
 assert np.array_equal(g.W,w)
 for i,j in zip(*np.triu_indices(len(y),1)):
  if C[i].argmin()!=C[j].argmin():continue
  l,h=C[i].argmax(),C[j].argmax()
  x,z=g['sets.week.all'][[l,h]]
  if g['upper.lower'][l]!='upper' or not 24<=x<z:continue
  a=np.eye(len(y))[j]-np.eye(len(y))[i]
  v=a@y;se=np.sqrt(a@S@a)
  rows.append([p,g.measure[l],g.id[l],g.id[h],x,z,g['pre.mean'][l],g['pre.mean'][h],v,se,v-1.96*se,v+1.96*se])
assert len(rows)==3
pd.DataFrame(rows,columns='paper site lowID highID W1 W2 pre1 pre2 estimate se lower upper'.split()).to_csv('upper94.csv',index=False)
R=sample('raw')
assert [z[0] for z in D]==[z[0] for z in R]
records=[]
for tag in ['all revised','all archived','restore Rønnestad','restore Schoenfeld','restore Mitchell']:
 B=[r if tag=='all archived' or tag.replace("ø","o").endswith(r[0][:-4]) else z for r,z in zip(R,D)]
 if tag.startswith("restore"):assert sum(x is y for x,y in zip(B,R))==1
 _,q,b=fit(B,'sqrt');_,s,_=fit(B,'linear')
 records.append([tag,b[1],q.sum(),*pair(s-q)])
pd.DataFrame(records,columns='inputs median root_score linear_minus_root se'.split()).to_csv('audit94.csv',index=False)
F=pd.read_csv('folds93.csv').query('anchor==24 and sd==0.1').pivot(index='paper',columns=['model','case'],values='score')
c=F['sqrt','Delta']-F['sqrt','raw'];d=F['linear','Delta']-F['sqrt','Delta']
pd.DataFrame(dict(change_root_score=c,linear_minus_root=d)).to_csv('influence94.csv')
print(c.sum(),d.sum(),d.drop('Radaelli2015').sum())
