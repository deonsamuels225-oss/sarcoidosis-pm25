from pathlib import Path
import sys, warnings
import numpy as np, pandas as pd
root=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else root/'plots'
out.mkdir(parents=True,exist_ok=True)
countries=['SWE','USA']
products=['CAMS','ACAG']
core,contrast,sens=[pd.read_csv(root/'data'/(key+'.csv')) for key in ('Core_RR','Paired_Contrasts','Sensitivity_Log')]
r=pd.read_csv(root/'checks/PlotPoints.csv')
mref=pd.read_csv(root/'checks/Monitors.csv')
x=r[r['mode']=='raw'].melt(id_vars=['country','start'],value_vars=products,var_name='Product',value_name='PM')
e=x.groupby(['country','start','Product']).PM.agg(Mean='mean',Q1=lambda a:a.quantile(.25),Q3=lambda a:a.quantile(.75)).reset_index().rename(columns={'country':'Country','start':'Start'})
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
from matplotlib.collections import PatchCollection
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib import ticker

from PIL import Image
warnings.filterwarnings("error",message="Glyph .*missing.*")
ink='#162F43';muted='#415F71';blue='#076D87';red='#C04B21';teal='#087764'
col=[blue,red];mk=['o','s'];line='#DCE5EA';pale='#F0F5F7';black='#243C53'
countries_en=['Sweden','United States']
mpl.rcParams.update({'font.family':'Times New Roman','font.weight':'bold','font.size':14,'axes.labelsize':16,'axes.labelweight':'bold','axes.titleweight':'bold','axes.edgecolor':muted,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.unicode_minus':True,'svg.hashsalt':'Gate5-scipilot','svg.fonttype':'path','hatch.linewidth':1.1})
def canv(h=11.4):return plt.figure(figsize=(13.3,h),facecolor='white')
def tx(f,x,y,t,size=15,color=ink,ha='left',**k):return f.text(x,y,t,fontsize=size,color=color,ha=ha,va='center',**k)
def hd(f,x,y,L,t):
 tx(f,x,y,L,25)
 tx(f,x+.035,y,t,17)
def ax(f,x,y,w,h,axis='y'):
 a=f.add_axes([x,y,w,h]);a.set_axisbelow(True)
 if axis:a.grid(axis=axis,color=line,lw=.8)
 a.tick_params(length=3.5,width=1,pad=5)
 return a
def lab(a,x,y,t,size=14,ha='center',color=ink):
 a.text(x,y,t,ha=ha,va='center',color=color,fontsize=size,transform=a.transAxes,clip_on=False)
def key(f,y=.975,x=.775):
 for j,p in enumerate(products):
  f.add_artist(Line2D([x+j*.117],[y],marker=mk[j],ms=9,color=col[j],transform=f.transFigure))
  tx(f,x+.014+j*.117,y,p,15,col[j])
def plot(a,x,y,i=0,**k):
 a.plot(x,y,marker=mk[i],ms=7,color=col[i],lw=2.5,ls=['-','--'][i],mec='white',mew=.7,**k)
def save(f,name):
 f.canvas.draw()
 renderer=f.canvas.get_renderer()
 for t in f.findobj(mpl.text.Text):
  if t.get_visible() and t.get_text():
   box=t.get_window_extent(renderer)
   if box.width and box.overlaps(f.bbox):
    if box.x0<-.3 or box.x1>f.bbox.width+.3 or box.y0<-.3 or box.y1>f.bbox.height+.3: print('extent',t.get_text(),box)
 f.savefig(out/('Figure_'+name+'.png'),format='png',dpi=600,facecolor='white')
 plt.close(f)
monitor=pd.read_csv(root/'checks/Monitor_residuals.csv')
def fig2():
 f=canv(12.9)
 key(f,.978,.70);tx(f,.018,.978,'Five-year PM₂.₅ across areas (mean and interquartile range)',16)
 for j,c in enumerate(countries):
  off=.498*j
  hd(f,.016+off,.921,'AB'[j],countries_en[j])
  a=ax(f,.081+off,.719,.382,.164)
  for i,p in enumerate(products):
   h=e[(e.Country==c)&(e.Product==p)]
   a.fill_between(h.Start,h.Q1,h.Q3,color=col[i],alpha=.15)
   plot(a,h.Start,h.Mean,i)
  a.set_xticks([2009,2012,2015,2018,2021]+([2024] if not j else []))
  a.set_xlabel(['Outcome year','First year of outcome block'][j]);a.set_ylabel('PM₂.₅ (µg/m³)')
  hd(f,.016+off,.615,'CD'[j],'Correlation between products')
  for i,(k,title) in enumerate(zip(['raw','adjusted','adjusted_trend'],['Raw\nexposure','Base-model\nresiduals','Trend-model\nresiduals'])):
   v=r[(r.country==c)&(r['mode']==k)]
   a=ax(f,.079+off+.144*i,.399,.104,.123,None)
   if i:
    a.axhline(0,color=line,zorder=0);a.axvline(0,color=line,zorder=0)
   a.scatter(v.CAMS,v.ACAG,s=13,color='#25547A',alpha=.48,linewidths=0)
   if j:
    u0=v.loc[v.CAMS.abs().idxmax()]
    a.scatter(u0.CAMS,u0.ACAG,marker='D',s=35,color=red,edgecolor='white',lw=.4)
   a.margins(.10);lab(a,.5,1.455,title);lab(a,.5,1.18,f'r = {v.CAMS.corr(v.ACAG):.3f}',color=blue)
   for axis,val in [(a.xaxis,v.CAMS),(a.yaxis,v.ACAG)]:
    axis.set_major_locator(ticker.MaxNLocator(nbins=2,steps=[1,2,2.5,5,10],min_n_ticks=2))

   if j==1 and i==2:a.set_xticks([-3,0,2])
   if i==0:a.set_ylabel('ACAG (µg/m³)')
  tx(f,.265+off,.345,'CAMS (µg/m³)',16,ha='center')
  hd(f,.016+off,.295,'EF'[j],'Agreement with monitors')
  order=['annual','demean','change','five']
  adj=['site_year','site_year_trend']
  z=monitor[(monitor.country==c)&(monitor.metric=='Pearson')]
  a=ax(f,.157+off,.084,.155,.166,'x')
  a.set_xlim(-.255,1.02);a.set_xticks([0,.5,1]);a.set_xlabel('Pearson r',labelpad=2)
  a.set_yticks([5,4,3,2,1,0],['Annual','Within site','Annual change','Five-year mean','Site + year','Plus site trends'])
  a.set_ylim(-.5,5.5)
  a.axvline(0,color='#899CAA',ls=':',lw=1.2)
  a.axhspan(-.5,1.5,color=pale,zorder=-2)
  a.tick_params(axis='y',length=0,pad=7,labelsize=13.6)
  for xx,head in zip([.355,.444],['Sites','Observations']):
   tx(f,xx+off,.261,head,13,muted,'center')
  for i,p in enumerate(products):
   d=mref[(mref.country==c)&(mref['product']==p)].set_index('metric').loc[order]
   v=z[z['product']==p].set_index('mode').loc[adj]
   shift=[.145,-.145][i]
   a.scatter(d.r,np.arange(5,1,-1)+shift,c=col[i],s=50,marker=mk[i],zorder=5)
   a.errorbar(v.estimate,np.array([1,0])+shift,xerr=[v.estimate-v.low,v.high-v.estimate],color=col[i],fmt=mk[i],ms=6,capsize=2,lw=1.65)
   nums=np.vstack([d[['locations','n']].values,v[['sites','n']].values])
   if not i:
    for ix,counts in enumerate(nums):
     for zz,num in zip([.355,.444],counts):
      tx(f,zz+off,.084+.166*(5.5-ix)/6,f'{int(num):,}',13.5,ink,'center')
    first=nums
   else:np.testing.assert_array_equal(first,nums)
   b=d.loc['annual']
   tx(f,.267+off+i*.154,.017,f'{p}  {b.bias:+.2f} / {b.RMSE:.2f}',13,col[i],'center')
  tx(f,.012+off,.017,'Annual bias / RMSE (µg/m³)',13,muted,'left')
 save(f,'2')
def forest(f,pos,lim,ticks,n,label,breaks=()):
 a=ax(f,*pos,axis='x');a.set_ylim(n-.5,-.5);a.set_xlim(*lim);a.set_xticks(ticks);a.set_yticks([]);a.spines['left'].set_visible(False)
 a.axvline(1,color='#3E5566',ls='--',lw=1.5)
 for h in breaks:a.axhline(h-.5,lw=1.2,color='#CBD9E0',xmin=-1.5,xmax=1.82,clip_on=True)
 a.set_xlabel(label,labelpad=6)
 return a
def row(a,y,x,t,ha='left',color=ink,size=14):
 a.text(x,y,t,ha=ha,va='center',transform=a.get_yaxis_transform(),fontsize=size,color=color,clip_on=False)
def point(a,y,estimate,lo,hi,i):
 assert a.get_xlim()[0]<lo<=estimate<=hi<a.get_xlim()[1],(estimate,lo,hi)
 a.errorbar(estimate,y,xerr=[[estimate-lo],[hi-estimate]],color=(col+[black])[i],fmt=(mk+['D'])[i],ms=8.6,capsize=3.2,capthick=1.7,lw=2.1)
def rr(v,l,h):return f'{v:.3f}  ({l:.3f}–{h:.3f})'
def panel(f,iq=False):
 if iq:
  tx(f,.026,.951,'Rate ratio per residual IQR',18);key(f,.95)
  pos=[.37,.225,.309,.551]
 else:
  hd(f,.017,.966,'A','Associations with the preceding five-year PM₂.₅ mean');key(f,.962)
  pos=[.37,.555,.309,.319]
 a=forest(f,pos,(.96,1.08) if iq else (.83,1.21),[.96,.99,1.02,1.05,1.08] if iq else [.85,.90,.95,1,1.05,1.10,1.15,1.20],8,'Rate ratio per residual IQR' if iq else 'Rate ratio per 1 µg/m³',[4])
 for x,t in [(-1.11,'Country'),(-.831,'Specification'),(-.22,'Product'),(1.07,'Rate ratio (95% CI)'),(1.618,'Residual IQR')]:
  row(a,-.99,x,t,color=muted)
 row(a,-.53,1.739,'µg/m³',color=muted)
 for j,v in enumerate(core.itertuples()):
  i=products.index(v.product)
  if j%4==0:row(a,j+1.5,-1.11,['Sweden','US'][j//4],size=16)
  if j%2==0:row(a,j+.5,-.831,'Area-specific\ntrends' if v.trend else 'Base model')
  row(a,j,-.22,v.product,color=col[i])
  x,l,h=(v.RR_IQR,v.lo_IQR,v.hi_IQR) if iq else (v.RR,v.lo,v.hi)
  point(a,j,x,l,h,i)
  row(a,j,1.07,rr(x,l,h));row(a,j,1.739,f'{v.iqr:.3f}')
def fig3():
 f=canv(10.8);panel(f)
 hd(f,.017,.419,'B','Paired comparison of exposure products')
 a=forest(f,[.37,.112,.309,.20],(.82,1.435),[.85,1,1.15,1.30,1.45],4,'Ratio of estimates (CAMS / ACAG)',[2])
 for x,t in [(-1.11,'Country'),(-.831,'Specification'),(1.07,'Ratio (95% CI)'),(1.72,'Holm P')]:row(a,-1,x,t,color=muted)
 for j,v in enumerate(contrast.itertuples()):
  if j%2==0:row(a,j+.5,-1.11,['Sweden','US'][j//2],size=16)
  row(a,j,-.831,'Area-specific trends' if v.trend else 'Base model')
  point(a,j,v.ratio,v.lo,v.hi,2);row(a,j,1.07,rr(v.ratio,v.lo,v.hi))
  row(a,j,1.739,f'{v.Holm4:.3f}')
 tx(f,.5,.021,'Pointwise 95% intervals   ·   Holm adjustment across four paired comparisons',14,muted,'center')
 save(f,'3')
def fig4():
 f=canv(13.1);key(f,.977)
 specs=[['Outpatient care','Inpatient care','2015–2024 only','Excluding 2020–2021','2009–2023 only','US-aligned three-year blocks','Age and sex strata'],['Any mention, original blocks','Any mention, matched sample','Underlying cause of death','Five-year outcome blocks','Balanced panel','Black population share by series']]
 for j,c in enumerate(countries):
  h=[.965,.587][j];hd(f,.018,h,'AB'[j],['Sweden   ·   Specialist care','United States   ·   Mortality'][j])
  a=forest(f,[.317,[.667,.316][j],.309,[.252,.221][j]],[(.625,1.265),(.966,1.117)][j],[[.7,.8,.9,1,1.1,1.2],[.975,1,1.025,1.05,1.075,1.10]][j],len(specs[j]),'Rate ratio per 1 µg/m³')
  if j:a.xaxis.set_major_formatter(ticker.FormatStrFormatter('%.3f'))
  for i0,p in enumerate(products):row(a,-1,1.08+i0*.575,p+' (95% CI)',color=col[i0])
  for k,t in enumerate((['1','2','3','4','5','6','7'],['4','1R','1','2','3','7'])[j]):
   row(a,k,-.963,specs[j][k])
   for i,p in enumerate(products):
    v=sens[sens.model==c+'_S'+t+'_'+p].iloc[0]
    point(a,k+[-.17,.17][i],v.RR,v.lo,v.hi,i)
    row(a,k,1.08+i*.575,f'{v.RR:.3f} ({v.lo:.3f}–{v.hi:.3f})')
 hd(f,.018,.226,'C','Leave-one-area-out estimates')
 tx(f,.98,.226,'Lines show deletion ranges',14,muted,'right')
 for j,c in enumerate(countries):
  a=forest(f,[.169+.493*j,.065,.297,.111],[(.9,1.165),(.99,1.08)][j],[[.90,.96,1,1.05,1.10,1.15],[.99,1.01,1.03,1.05,1.07]][j],4,['Sweden','United States'][j])
  for k,v in enumerate(core[core.country==c].itertuples()):
   i=k%2;row(a,k,-.496,('Trends' if v.trend else 'Base')+' · '+v.product)
   a.plot([v.min_delete,v.max_delete],[k,k],color=col[i],lw=3)
   a.scatter(v.RR,k,color=col[i],s=72,marker=mk[i],zorder=4)
 save(f,'4')


def graphical():
 f=plt.figure(figsize=(15,6),facecolor='white')
 tx(f,.5,.925,'How closely do PM₂.₅ estimates track local changes?',29,ink,'center')
 tx(f,.5,.833,'Sarcoidosis in Swedish specialist care records and US death certificates',18,muted,'center')
 tx(f,.23,.71,'Five-year PM₂.₅ correlation (CAMS vs ACAG)',20,ink,'center')
 tx(f,.725,.71,'US mortality, CAMS/ACAG ratio of RRs (95% CI)',20,ink,'center')
 a=ax(f,.137,.266,.256,.355,'y')
 a.set_xticks([0,1,2],['Raw','Adjusted','With local\ntrends'])
 a.set_xlim(-.19,2.27);a.set_ylim(0,1.06);a.set_yticks([0,.25,.5,.75,1],['0','0.25','0.50','0.75','1'])
 for i,c in enumerate(countries):
  y=[]
  for k in ['raw','adjusted','adjusted_trend']:
   d=r[(r.country==c)&(r['mode']==k)]
   y.append(d.CAMS.corr(d.ACAG))
  plot(a,[0,1,2],y,i)
  a.text(-.69,y[0],['Sweden','US'][i],va='center',ha='right',color=col[i],fontsize=16)
  for j,val in enumerate(y):a.text(j,val+([.085,-.111][i] if not j else [-.115,.098][i]),f'{val:.3f}',ha='center',va='center',color=col[i],fontsize=16)
 b=ax(f,.576,.266,.23,.355,'x')
 b.set_xlim(.867,1.044);b.set_xticks([.88,.92,.96,1,1.04]);b.set_ylim(-.5,1.5)
 b.set_yticks([1,0],['Adjusted','With local\ntrends']);b.tick_params(axis='y',length=0,pad=10)
 b.axvline(1,ls='--',color=muted,lw=1.7)
 b.set_xlabel('Ratio of rate ratios per 1 µg/m³',labelpad=6)
 for j,v in enumerate(contrast[contrast.country=='USA'].itertuples()):
  point(b,1-j,v.ratio,v.lo,v.hi,2)
  row(b,1-j,1.055,rr(v.ratio,v.lo,v.hi),size=15)
 tx(f,.5,.072,'With local trends, less PM₂.₅ variation remained and the US comparison was less precise.',19,teal,'center')
 f.savefig(out/'Graphical_Abstract.png',dpi=600,facecolor='white')
 plt.close(f)
if __name__=='__main__':
 fig2();fig3();fig4();graphical()
