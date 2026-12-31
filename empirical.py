from core7 import *
from multiprocessing import Pool
def run(case):
 old=case.startswith('legacy-');label=case;case=case.removeprefix('legacy-')
 D=sample(('legacy-' if old else '')+(case if ':' not in case else 'Delta'))
 if ':' in case:D=[z for z in D if z[0]!=case.split(':')[1]]
 if case=='noEnes':D=[z for z in D if not z[0].startswith('Enes')]
 if case in ['week12','mean12']:D=sample(('legacy-' if old else '')+'formal')
 mode={'week14':'weekly','mean14':'mean','week12':'weekly','mean12':'mean'}.get(case,'')
 sd={'narrow':.05,'wide':.15}.get(case,.1)
 rows=[];folds=[];dens=[]
 for g in ([1,0,.5] if case in ['Delta','deposit','omit:Radaelli2015'] else [1]):
  for an in [24,18]:
   def calc(m,summary=True):return fit(D,m,an,g,80 if case=='fine' else 40,case!='add',mode,sd=sd,summary=summary)
   res={m:calc(m) for m in (mods if an==24 else mods[:10]) if case!='add' or m not in ['zeroR','zeroL','offset']}
   if an==24 and (case not in ['fine','add','partial','raw','narrow','wide','cross0.5','cross0.8','r0','r8','c0','c8','corr80','corr90','D90','D15','D17']):
    for key,prefix,lo,hi,n in [('power','bc',-1,4,150),('knot','k',6,45,156)]:
     if key=='knot' and ':' in case and case not in ['omit:Radaelli2015','omit:Schoenfeld2019']:continue
     theta=lo+(np.arange(n)+.5)*(hi-lo)/n
     q=[calc(prefix+str(j),False) for j in theta]
     for m,end in ([(key,n),('power2',90)] if key=='power' else [(key,n)]):
      lm=np.array([a[0] for a in q[:end]]);p=np.exp(lm-ls(lm))
      dens.extend([[label,g,m,i,j] for i,j in zip(theta,p)])
      res[m]=(ls(lm)-np.log(end),ls(lm)-ls(lm[:,None]-np.stack([x[1] for x in q[:end]]),axis=0),[*quant(theta[:end],p),np.nan,np.nan])
   for m,(L,ll,q) in res.items():
    ref='linear' if m in ['cap12','cap18','cap24','zeroL'] else 'sqrt'
    rows.append([label,g,an,m,len(D),sum(len(z[1]) for z in D),ll.sum(),ref,*pair(ll-res[ref][1]),*q])
    folds.extend([[label,g,an,m,z[0],i] for i,z in zip(ll,D)])
 print(case,flush=True)
 return rows,folds,dens
if __name__=='__main__':
 D=sample(save=True)
 jobs=['Delta','deposit','MT','trained','radial','iso','calendar','sessions','allSessions','mean14','week14','mean12','week12','noEnes','add','partial','raw','narrow','wide','cross0.5','cross0.8','r0','r8','c0','c8','corr80','corr90','D90','D15','D17','fine']+['omit:'+z[0] for z in D]
 jobs+=['legacy-'+c for c in jobs if c.startswith('omit:') or c in ['MT','trained','mean12','mean14','week12','week14','calendar','allSessions','radial','iso']]
 with Pool(4) as pool:r=pool.map(run,jobs,chunksize=1)
 for v,k,h in zip(zip(*r),['estimates','folds7','density7'],['case gamma anchor model P N elpd ref delta se lo med hi tau0 tau1','case gamma anchor model paper score','case gamma model theta mass']):
  pd.DataFrame(sum(v,[]),columns=h.split()).to_csv(k+'.csv',index=False)
