from core7 import *
# Separate code paths for diagnostic exclusions. Never impute unreported means.
cases={'primary':[], 'Barcelos':['Barcelos2015'],'Bottaro':['Bottaro2011'],'Sooneste':['Sooneste2013'],'Starkey':['Starkey1996']}
cases['joint']=sum(cases.values(),[])
out=[]
for key,omit in cases.items():
 D=[z for z in sample() if z[0] not in omit]
 R=fit(D,'sqrt');L=fit(D,'linear');A=fit(D,'sqrt',18);B=fit(D,'sqrtcap18',18)
 t=-1+(np.arange(150)+.5)/30
 ll=np.array([fit(D,'bc'+str(x),summary=False)[0] for x in t])
 out.append([key,len(D),sum(len(z[1]) for z in D),R[2][1],*pair(L[1]-R[1]),*pair(B[1]-A[1]),*quant(t,np.exp(ll-ls(ll)))])
pd.DataFrame(out,columns='omit papers contrasts root linear se cap18 cse lo lambda hi'.split()).to_csv('source8.csv',index=False)
