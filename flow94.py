import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import pandas as pd
a=pd.read_csv('flow92.csv')
assert a.rows.tolist()==[220,209,195,192,113,99] and a.reports.tolist()==[35,35,34,34,20,17]
plt.rcParams['pdf.fonttype']=42
fig,ax=plt.subplots(figsize=(7.5,2.95))
fig.subplots_adjust(left=0,bottom=0,right=1,top=1)
ax.axis('off');ax.set(xlim=(0,100),ylim=(0,100))
for i,(n,title) in enumerate(zip([220,209,192,113,99],['Arm records in 35 publications','Positive weekly volume and frequency','Eligible whole-muscle measurements','20 publications, 48 outcome groups, 65 contrasts','17 publications, 42 outcome groups, 57 matched contrasts'])):
 y=93-21.5*i
 col='#005e79' if i==4 else '#153c52'
 ax.add_patch(FancyBboxPatch((1,y-5.55),98,11.1,boxstyle='round,pad=0.1,rounding_size=1.1',lw=.7,ec=col,fc=col if i==4 else '#edf4f7'))
 ink='white' if i==4 else col
 ax.text(10,y,str(n),ha='right',va='center',fontsize=11.8,color=ink,weight='bold')
 ax.text(13,y,title,va='center',fontsize=10.7,color=ink)
 if i<4:
  ax.annotate('',(7,y-15.7),(7,y-5.9),arrowprops=dict(arrowstyle='-|>',color='#486276',lw=1.1,shrinkA=1,shrinkB=1))
  ax.text(13,y-10.75,['Excluded 11 zero-dose records','Excluded 14 non-whole-muscle and 3 circumference records','Excluded 79 records without a distinct comparison dose','Excluded 14 without another dose at the same fractional frequency'][i],va='center',fontsize=9.7,color='#43586a')
fig.savefig('fig9.pdf')
