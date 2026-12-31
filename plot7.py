import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from core7 import *
mpl.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8499aa','text.color':'#172f43','axes.labelcolor':'#172f43','axes.titlelocation':'left','axes.titleweight':'bold','pdf.fonttype':42})
blue,orange='#005e79','#b44822'
def done(k):
 plt.savefig(f'fig{k}.pdf',bbox_inches='tight');plt.close()
def read(k):return pd.read_csv(k+'.csv',keep_default_na=False)
def label(k):
 k=k.replace('Ronnestad','Rønnestad').replace('Amirthalingam2016','Amirthalingam2017').replace('Enes2023','Enes2024')
 return k[:-4]+' '+k[-4:]
a=read('arms');names=[]
fig,ax=plt.subplots(figsize=(7.6,5.3),layout='constrained')
for i,(k,g) in enumerate(sorted(a.groupby('paper'),key=lambda t:t[1].W.max())):
 names.append(label(k)+'   '+str(float(g.weeks.iloc[0])).removesuffix('.0')+' wk')
 from collections import Counter
 counts=Counter(tuple(sorted(x.W)) for _,x in g.groupby(['number','pool','F']))
 groups=sorted(counts)
 for j,w in enumerate(groups):
  y=i+(j-(len(groups)-1)/2)*.35
  ax.plot(w,[y]*len(w),'-o',color=blue,lw=1.3,ms=4)
  high=[i for i in w if i>=24]
  if len(high)>1:ax.plot(high,[y]*len(high),color='#007e64',lw=4,solid_capstyle='round',zorder=2.1)
  if len(w)==3:ax.scatter(w[1],y,c='#b54213',marker='D',s=40,edgecolor='white',linewidth=1,zorder=4)
  if counts[w]>1:ax.text(w[-1]+.6,y,'×'+str(counts[w]),va='center',fontsize=8.7,weight='bold')
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([],[],color=blue,marker='o',ms=4,label='Tested doses'),Line2D([],[],color='#b54213',marker='D',ls='',ms=5,label='Middle dose'),Line2D([],[],color='#007e64',lw=3,label='Both ≥24 sets'),Line2D([],[],ls='',marker='$×2$',ms=13,color='black',label='Two outcomes')],loc='lower right',fontsize=9,frameon=True,facecolor='white',framealpha=1,edgecolor='#ccd8db')
ax.set(yticks=range(len(names)),yticklabels=names,xticks=np.arange(0,46,3),xlabel='Weekly fractional sets',ylim=(-.7,16.8))
ax.grid(axis='x',alpha=.15);ax.axvline(18,ls='--',color='#707789',lw=1,zorder=0)
ax.axvline(24,ls='--',color='#007e64',lw=1,zorder=0)
ax.axvspan(24,46.5,color='#efefef',zorder=-1)
ax.set_xlim(0,49)
done(1)
z=read('estimates');q=z.query("case=='Delta' and gamma==1 and anchor==24").set_index('model')
fig,(ax,b)=plt.subplots(1,2,figsize=(8.2,3.7),layout='constrained')
w=np.linspace(3,45,200)
ax.axvspan(36,45,color='#e6e6e6',zorder=-2)
for m,col in zip(['linear','sqrt'],[blue,orange]):
 x=norm(m,w)-norm(m,3)
 ax.fill_between(w,x*q.loc[m,'lo'],x*q.loc[m,'hi'],color=col,alpha=.17)
 ax.plot(w,x*q.loc[m,'med'],color=col,label={'sqrt':'Root','linear':'Linear'}[m],lw=2)
ax.legend(frameon=False);ax.set(xlabel='Weekly fractional sets',ylabel='Log contrast vs 3 sets',xticks=[3,12,18,24,36,45])
ax.set_title('A   Ten-week mean')
b.axvline(0,color='gray',ls=':')
for i,m in enumerate(['cap18','cap24','sqrtcap18','sqrtcap24']):
 for k,o,c in zip(['Delta','omit:Radaelli2015'],[.12,-.12],[blue,orange]):
  t=z[(z.case==k)&(z.anchor==18)&(z.gamma==1)&(z.model==m)].iloc[0]
  b.plot([t.delta-2*t.se,t.delta+2*t.se],[i+o]*2,lw=.75,color=c)
  b.errorbar(t.delta,i+o,xerr=t.se,fmt='o',color=c,capsize=3,label=('All' if o>0 else 'Omit Radaelli') if i==0 else None)
b.set(yticks=range(4),yticklabels=['Linear 18','Linear 24','Root 18','Root 24'],xlabel='Cap minus parent ELPD',ylim=(-1.35,3.6));b.legend(loc='lower left',fontsize=8,frameon=False);b.set_title('B   Matched caps')
done(2)
cm=LinearSegmentedColormap.from_list('sea',['#f4f7f7','#c8e6e2','#349899','#003951'])
short=['Root','Linear','Log','Sat','R18','R24','L18','L24','Z-R','Z-L']
for k,field in [(3,'first'),(7,'one'),(8,'two')]:
 f=read('recovery').pivot(index='truth',columns='winner',values=field).loc[mods[:10],mods[:10]].values*100
 fig,ax=plt.subplots(figsize=(7.25,5.85),layout='constrained')
 ax.imshow(f,aspect='auto',cmap=cm,vmin=0,vmax=f.max()*.88)
 for i,j in np.ndindex(f.shape):
  ax.text(j,i,f'{f[i,j]:.1f}' if f[i,j] else '–',ha='center',va='center',color='white' if f[i,j]>.53*f.max() else '#142e43',weight='bold' if i==j else 'normal')
 ax.set(xticks=np.arange(10),xticklabels=short,yticks=np.arange(10),yticklabels=short,xlabel='Highest scoring model',ylabel='Generating model')
 ax.xaxis.tick_top();ax.xaxis.set_label_position('top');ax.tick_params(length=0,pad=5,labelsize=11.5 if k==3 else 10)
 done(k)
t=read('prospective').query('nodes==18 and N==60 and beta==.06 and K==8 and r==.5 and selection==0 and rival!="sat"')
labels=dict(A='12/36',B='12/24/36',C='18/36',D='18/27/36',E='12/18/36',F='12/30/36',G='12/18/24/36',P='18/36 paired')
fig,axs=plt.subplots(1,2,figsize=(8.5,4.55),sharey=True,layout='constrained')
for ax,codes,title in zip(axs,['ABEFG','CPD'],['A   Outer doses 12 and 36','B   Outer doses 18 and 36']):
 for code,col,m in zip(codes,[blue,orange,'#377845','#7954a1','#966726'],['o','s','^','D','x']):
  u=t[t.design==code];ax.plot(u.rival,100*u.balanced,marker=m,color=col,label=code+'  '+labels[code],ls='--' if code in ['A','P'] else '-')
 ax.set(title=title,ylim=(45,103),xlabel='Linear cap (weekly sets)');ax.legend(ncol=2,fontsize=9,frameon=False,loc='upper center',bbox_to_anchor=(.5,-.17),columnspacing=.8,handlelength=1.6);ax.grid(axis='y',alpha=.25)
axs[0].set_ylabel('Balanced accuracy (%)');done(4)
labels=dict(A='12/36',B='12/24/36',C='18/36',D='18/27/36',E='12/18/36',F='12/30/36',G='12/18/24/36',P='18/36 paired')
fig,axs=plt.subplots(1,2,figsize=(8.5,4.55),layout='constrained')
for ax,c,title in zip(axs,['Delta','short'],['A   All publications','B   Without Radaelli']):
 y=read('joint_grid').query('sample==@c');P=y.uniform.values.reshape(40,100)
 ax.imshow(P,origin='lower',extent=(-1,4,-.5,1.5),cmap=cm,aspect='auto')
 r=np.sort(P.ravel())[::-1];levels=r[np.searchsorted(r.cumsum(),[.95,.5])]
 ax.contour(np.unique(y.power),np.unique(y.g),P,levels=levels,colors=['#273b46','white'],linewidths=1)
 ax.set(title=title,xlabel='Dose exponent λ',ylabel='Duration exponent γ')
done(5)
f=read('folds7').query('gamma==1 and case=="Delta"').pivot(index='paper',columns=['anchor','model'],values='score')
fig,axes=plt.subplots(1,3,figsize=(9,5.5),sharey=True,layout='constrained')
for ax,(an,m,l) in zip(axes,[(24,'linear','A   Linear'),(18,'sqrtcap18','B   Root cap 18'),(18,'sqrtcap24','C   Root cap 24')]):
 y=f[an,m]-f[an,'sqrt'];ax.barh(range(17),y,color=np.where(y>0,blue,orange),height=.6)
 ax.set(yticks=range(17),yticklabels=[label(k) for k in y.index],title=l,xlabel='ELPD difference');ax.axvline(0,color='gray',lw=.7)
axes[0].invert_yaxis();done(6)
