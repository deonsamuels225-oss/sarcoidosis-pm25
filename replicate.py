"""Replicate exposure diagnostics and paired contrasts from aggregate model inputs.
No mortality counts or individual records are distributed. See README.md for the contract.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits
threadpool_limits(1)
D=Path(__file__).resolve().parent
dest=D/'checks'
dest.mkdir(exist_ok=True)
products=['CAMS','ACAG']
covariates=['age65','female','T2m__lag1_5','RH_est__lag1_5']
def pm_months(values,days):
    """Monthly native EAC4 surface fields, kg/m3. Call per year, time on axis zero."""
    assert len(values)==len(days)==12 and np.isfinite(values).all() and sum(days) in (365,366)
    return np.average(np.asarray(values,dtype=float)*1e9,axis=0,weights=days)
def population_mean(concentration,weight):
    """Fixed GHS-POP 2000 weights grouped by area and native cell."""
    x,w=map(np.asarray,(concentration,weight))
    assert x.shape==w.shape and np.isfinite(w).all() and (w>=0).all() and np.isclose(w.sum(),1)
    ok=np.isfinite(x)
    assert w[ok].sum()>=.99
    return np.average(x[ok],weights=w[ok])
def windows(frame,annual):
    assert not frame.duplicated(['id','start']).any() and not annual.duplicated(['id','year']).any()
    a=annual.set_index(['id','year'])[products]
    mean=np.array([a.reindex(pd.MultiIndex.from_product([[i],range(y-5,y)])).to_numpy().mean(0)
                   for i,y in zip(frame.id,frame.start)])
    assert np.isfinite(mean).all()
    np.testing.assert_allclose(mean,frame[products],atol=1e-7,rtol=1e-7)
def design(d,mode):
    a=pd.get_dummies(d.id,dtype=float).to_numpy()
    tmat=pd.get_dummies(d.start,drop_first=True,dtype=float).to_numpy()
    z=np.column_stack([a,tmat])
    if mode.startswith('adjusted'):
        u=d[covariates].to_numpy()
        z=np.c_[z,(u-u.mean(0))/u.std(0,ddof=1)]
    if mode.endswith('trend'):
        z=np.c_[z,a[:,1:]*((d.start.to_numpy()[:,None]-2015)/4)]
    assert np.linalg.matrix_rank(z)==z.shape[1]
    return z
def diagnostic(d,c):
    rows=[]; points=[]
    x=d[products].to_numpy()
    for mode in ('raw','FE','FEtrend','adjusted','adjusted_trend'):
        z=design(d,mode)
        v=x if mode=='raw' else x-z@np.linalg.lstsq(z,x,rcond=None)[0]
        r=np.corrcoef(v.T)[0,1]
        points.append(d[['id','start']].assign(country=c,mode=mode,CAMS=v[:,0],ACAG=v[:,1]))
        for j,p in enumerate(products):
            rows.append([c,mode,p,len(d),r,np.ptp(np.percentile(v[:,j],[25,75])),np.var(v[:,j])/np.var(x[:,j])])
    return rows,points
def fit(d,mode):
    """IRLS for identical observations, log resident denominator as offset."""
    import statsmodels.api as sm
    z=design(d,mode)
    b=[]
    for p in products:
        x=np.c_[d[p].values,z]
        m=sm.GLM(d.Y.to_numpy(),x,offset=np.log(d.N.to_numpy()),family=sm.families.Poisson()).fit(
            tol=1e-10,maxiter=120,cov_type='cluster',cov_kwds={'groups':d.id.to_numpy(),'use_correction':True})
        assert m.converged and np.isfinite(m.params).all()
        b.append(m.params[0])
    return b
def contrasts(d,c,mode):
    areas=sorted(d.id.unique())
    b=fit(d,mode)
    diff=b[0]-b[1]
    omit=np.array([fit(d[d.id!=a],mode) for a in areas])
    se=np.std(omit[:,0]-omit[:,1])*np.sqrt(len(areas)-1)
    u=t.ppf(.975,len(areas)-1)*se
    return [c,mode,np.exp(b[0]),np.exp(b[1]),np.exp(diff),np.exp(diff-u),np.exp(diff+u),2*t.sf(abs(diff/se),len(areas)-1)]
def monitor_metrics(m):
    rows=[]
    for c,a in m[m.common & (m.country.eq('USA')|m.type.str.endswith('Background'))].groupby('country'):
        a=a.sort_values(['site','year']).copy()
        assert not a.duplicated(['site','year']).any()
        g=a.groupby('site')
        cols=['obs']+products
        for k in ('annual','demean','change','five'):
            b=a.copy()
            if k=='demean':
                b[cols]-=g[cols].transform('mean')
                b=b[g.year.transform('size')>=2]
            if k=='change':
                b[cols]=g[cols].diff()
                b=b[g.year.diff()==1]
            if k=='five':
                b[cols]=g[cols].transform(lambda x:x.rolling(5).mean())
                b=b[g.year.diff(4)==4]
            w=1/b.groupby('site').year.transform('size')
            av=lambda x:np.average(x,weights=w)
            for p in products:
                x,y=b[p],b.obs
                cor=av((x-av(x))*(y-av(y)))/np.sqrt(av((x-av(x))**2)*av((y-av(y))**2))
                rows.append([c,k,p,b.site.nunique(),len(b),cor,av(x-y),np.sqrt(av((x-y)**2))])
    return pd.DataFrame(rows,columns='country metric product locations n r bias RMSE'.split())
def run(g):
    a=pd.read_csv(g/'02_exposure/Exposure_Coverage.csv')
    assert len(a)==1512 and a.coverage.min()>=.99
    records=[];plots=[];pairs=[]
    for c,n in [('SWE',336),('USA',239)]:
        d=pd.read_parquet(g/'02_exposure'/f'{c}.parquet').query('eligible').sort_values(['id','start']).reset_index(drop=True)
        assert len(d)==n and d.N.gt(0).all() and d.Y.ge(0).all()
        windows(d,a)
        rows,points=diagnostic(d,c)
        records.extend(rows)
        plots.extend(points)
        for mode in ['adjusted','adjusted_trend']:
            pairs.append(contrasts(d,c,mode))
    paired=pd.DataFrame(pairs,columns='country mode RR_CAMS RR_ACAG ratio lo hi p'.split())
    paired['Holm4']=multipletests(paired.p,method='holm')[1]
    diag=pd.DataFrame(records,columns='country mode product n r iqr retained_vs_raw'.split())
    mon=monitor_metrics(pd.read_csv(g/'03_monitor/Monitor_Eligibility.csv',low_memory=False))
    for frame,name in [(diag,'Exposure'),(mon,'Monitors'),(paired,'Paired'),(pd.concat(plots),'PlotPoints')]:
        frame.to_csv(dest/(name+'.csv'),index=False,float_format='%.14g')
    print(paired.round(5).to_string(index=False))
if __name__=='__main__':
    run(Path(sys.argv[1]))

