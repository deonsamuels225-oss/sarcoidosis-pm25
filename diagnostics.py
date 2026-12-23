"""Two additional exposure diagnostics for v5. Retain all original endpoint models.
Use the same complete monitor rows in both projections, and the same fitted
null weights for both products in each health-panel projection.
"""
from pathlib import Path
import sys, hashlib
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.sparse.linalg import lsqr
from scipy.sparse import csr_matrix
from replicate import design,products,dest,threadpool_limits
threadpool_limits(1)
B=2000
SEED=421507
def corr(x,w):
    u=x-np.average(x,axis=0,weights=w)
    z=(u.T*w)@u
    if (np.diag(z)<=1e-16).any():
        raise ValueError("Degenerate variance")
    return z[0,1:]/np.sqrt(z[0,0]*np.diag(z)[1:])
def rank(x,w):
    # Weighted empirical distribution at the midpoint of each tie block.
    unique,inv=np.unique(np.round(x,11),return_inverse=True)
    mass=np.bincount(inv,weights=w)
    return (mass.cumsum()-.5*mass)[inv]/mass.sum()
def summary(z,w):
    r=corr(z,w)
    sp=corr(np.column_stack([rank(v,w) for v in z.T]),w)
    err=np.sqrt(np.average((z[:,1:]-z[:,[0]])**2,weights=w,axis=0))
    return np.column_stack([r,sp,err])
def panel_null(folder):
    details=[];fits=[]
    for c in ('SWE','USA'):
        d=pd.read_parquet(folder/'02_exposure'/f'{c}.parquet').query('eligible').sort_values(['id','start']).reset_index(drop=True)
        assert (len(d),d.id.nunique(),d.Y.sum(),d.N.sum())=={'SWE':(336,21,76140,160203999),'USA':(239,49,31485,4783613696)}[c]
        x=d[products].to_numpy(); y=d.Y.to_numpy(); off=np.log(d.N.to_numpy())
        assert np.isfinite(x).all() and np.isfinite(off).all()
        for mode in ('adjusted','adjusted_trend'):
            a=design(d,mode)
            mod=sm.GLM(y,a,family=sm.families.Poisson(),offset=off).fit(maxiter=120,tol=1.e-10)
            mu=mod.mu
            assert mod.converged and min(mu)>0 and abs(mu.sum()-y.sum())<1e-5
            assert np.max(abs(a.T@(y-mu)))/sum(y)<1e-9
            fits.append([c,mode,len(d),a.shape[1],y.sum(),mu.sum(),mod.converged])
            for kind,w in [('Equal',np.ones(len(d))),('Null Poisson',mu)]:
                sw=np.sqrt(w)[:,None]
                v=x-a@np.linalg.lstsq(sw*a,sw*x,rcond=None)[0]
                assert np.max(np.abs(a.T@(w[:,None]*v)))/w.sum()<1e-9
                # Independent verification using QR projection.
                q=np.linalg.qr(a*sw,mode='reduced')[0]
                np.testing.assert_allclose(sw*v,sw*x-q@(q.T@(sw*x)),atol=2e-9)
                sd=np.sqrt(np.average(v*v,axis=0,weights=w))
                rawvar=np.average((x-np.average(x,axis=0,weights=w))**2,axis=0,weights=w)
                r=corr(v,w)[0]
                for j,key in enumerate(products):
                    details.append([c,mode,kind,len(d),key,r,sd[j],sd[j]**2/rawvar[j],np.sqrt(rawvar[j]),corr(x,w)[0]])
    cols='country mode weights n product r residual_SD variance_fraction raw_SD raw_r'.split()
    out=pd.DataFrame(details,columns=cols)
    ref=pd.read_csv(dest/'Exposure.csv')
    check=out.query("weights=='Equal'").merge(ref,on=['country','mode','product'],validate='1:1')
    assert len(check)==8
    np.testing.assert_allclose(check.r_x,check.r_y,atol=1e-11)
    np.testing.assert_allclose(check.variance_fraction,check.retained_vs_raw,atol=1e-11)
    out.to_csv(dest/'Null_weights.csv',index=False)
    pd.DataFrame(fits,columns='country mode n rank events fitted_total converged'.split()).to_csv(dest/'Null_QC.csv',index=False)
    print(out.round(5).to_string(index=False),flush=True)
def common_series(d):
    # The full cohort and the four historical summaries are left intact.
    d=d.sort_values(['site','year']).copy()
    assert d[['obs','CAMS','ACAG']].notna().all().all()
    assert not d.duplicated(['site','year']).any()
    while True:
        keep=(d.groupby('site').year.transform('size')>=3)&(d.groupby('year').site.transform('size')>=2)
        if keep.all():break
        d=d[keep].copy()
    assert d.site.nunique()==d.site_orig.nunique()
    return d
class Local:
    """Profile out the local basis, then solve for the shared year effects.
    Bootstrap multiplicities change both projections, not just the final metric.
    """
    def __init__(self,d,trend):
        n=len(d)
        self.x=d[['obs','CAMS','ACAG']].to_numpy()
        ids,self.idx=np.unique(d.site,return_inverse=True)
        self.G=len(ids); self.k=1+int(trend)
        self.times,yr=np.unique(d.year,return_inverse=True)
        t=d.year.to_numpy(dtype=float)-2013
        self.nn=np.bincount(self.idx)
        self.w=1/self.nn[self.idx]
        Y=np.eye(len(self.times))[yr]
        self.Q=Y.copy(); self.u=self.x.copy()
        self.low=np.zeros(n)
        X=np.column_stack([Y,self.x])
        # Station intercept (and optionally trend) with equal weight per site.
        for a,b in zip(np.r_[0,self.nn.cumsum()[:-1]],self.nn.cumsum()):
            v=np.ones((b-a,1))
            if trend:v=np.c_[v,t[a:b]]
            q=np.linalg.qr(v,mode='reduced')[0]
            X[a:b]-=q@(q.T@X[a:b])
            self.low[a:b]=np.sum(q*q,axis=1)
        self.Q=X[:,:-3];self.u=X[:,-3:]
        self.trend=trend
        self.ind=csr_matrix((np.ones(n),(np.arange(n),self.idx)),shape=(n,self.G))
        self.yr=csr_matrix(Y); self.t=t
    def project(self,m,verify=False):
        idx=self.idx; w=m[idx]*self.w
        fit=(self.Q.T*w)@self.Q
        pinv=np.linalg.pinv(fit,hermitian=True,rcond=1e-10)
        v=self.u-self.Q@(pinv@((self.Q.T*w)@self.u))
        leverage=self.low+w*np.sum((self.Q@pinv)*self.Q,axis=1)
        ok=(w>0)&(leverage<1-1e-8)
        if verify:
            from scipy.sparse import hstack
            mats=[self.ind,self.yr]
            if self.trend:mats.append(self.ind.multiply(self.t[:,None]))
            z=hstack(mats,format='csr'); sw=np.sqrt(w)
            z0=z.multiply(sw[:,None])
            for j in range(3):
                b=lsqr(z0,sw*self.x[:,j],atol=1e-13,btol=1e-13,iter_lim=1500)[0]
                np.testing.assert_allclose(self.x[:,j]-z@b,v[:,j],atol=1e-7)
            self.rank=self.k*self.G+int(np.linalg.matrix_rank(fit,tol=1e-8))
            self.df=len(v)-self.rank
            assert abs(leverage.sum()-self.rank)<1.e-7
            assert ok.all(),(sum(~ok),self.trend)
            assert np.abs(self.Q.T@(v*w[:,None])).max()<1e-7
        return v,ok
def paired_run(a,b,m,verify=False):
    u,ok1=a.project(m,verify)
    v,ok2=b.project(m,verify)
    mask=ok1&ok2
    counts=np.bincount(a.idx[mask],minlength=a.G)
    g=a.idx[mask]
    w=m[g]/counts[g]
    assert w.sum()>0
    return np.stack([summary(z[mask],w) for z in [u,v]])
def monitors(folder):
    d=pd.read_csv(folder/'03_monitor'/'Monitor_Eligibility.csv',low_memory=False)
    d=d[d.common & (d.country.eq('USA')|d.type.str.endswith('Background'))]
    rows=[];qc=[]
    for j,c in enumerate(['USA','SWE']):
        raw=d[d.country==c].copy()
        z=common_series(raw)
        a,b=Local(z,False),Local(z,True)
        point=paired_run(a,b,np.ones(a.G),True)
        print(c,len(z),a.G,a.df,b.df,point,flush=True)
        rng=np.random.default_rng(SEED+j)
        values=[]
        for i in range(B):
            m=np.bincount(rng.integers(a.G,size=a.G),minlength=a.G)
            values.append(paired_run(a,b,m))
        values=np.array(values)
        assert np.isfinite(values).all() and len(values)==B
        for j0,fit in enumerate([a,b]):
            mode=['site_year','site_year_trend'][j0]
            qc.append([c,mode,raw.site.nunique(),len(raw),fit.G,len(z),min(fit.times),max(fit.times),len(fit.times),fit.rank,fit.df,B,SEED+j])
            for i,p in enumerate(['CAMS','ACAG','ACAG-CAMS']):
                v=point[j0,i] if i<2 else point[j0,1]-point[j0,0]
                r=values[:,j0,i] if i<2 else values[:,j0,1]-values[:,j0,0]
                lo,hi=np.percentile(r,[2.5,97.5],axis=0)
                for k,label in enumerate(['Pearson','Spearman','RMSE']):
                    rows.append([c,mode,fit.G,len(z),fit.df,p,label,v[k],lo[k],hi[k]])
    tab=pd.DataFrame(rows,columns='country mode sites n df product metric estimate low high'.split())
    tab.to_csv(dest/'Monitor_residuals.csv',index=False)
    pd.DataFrame(qc,columns='country mode original_sites original_n sites n first last years rank df draws seed'.split()).to_csv(dest/'Monitor_QC.csv',index=False)
    print(tab.round(4).to_string(index=False),flush=True)
if __name__=='__main__':
    folder=Path(sys.argv[1])
    panel_null(folder)
    monitors(folder)


