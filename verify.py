"""Check the public summaries without access to any outcome counts."""
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
root=Path(__file__).resolve().parent
def table(k):
    return pd.read_csv(root/(k+'.csv'))
d=table('checks/Exposure')
p=table('checks/PlotPoints')
m=table('checks/Monitors')
assert len(p)==2875 and not p.duplicated(['country','mode','id','start']).any()
assert len(d)==20 and len(m)==16
for row in d.itertuples():
    a=p[p.country==row.country]
    v=a[a['mode']==row.mode]
    z=v[row.product]
    raw=a[a['mode']=='raw'][row.product]
    assert len(z)==row.n
    np.testing.assert_allclose([v.CAMS.corr(v.ACAG),z.quantile(.75)-z.quantile(.25),z.var()/raw.var()],
                               [row.r,row.iqr,row.retained_vs_raw],rtol=1e-9,atol=1e-10)
assert m.groupby(['country','metric']).size().eq(2).all()
assert (m.groupby(['country','metric'])[['locations','n']].nunique()==1).all().all()
assert m.n.ge(m.locations).all()
e=table('checks/EPA_selection')
assert e.sites_after_cert.sum()==8271
assert e[e.year==2011][['sites_before_cert','sites_after_cert']].values.tolist()==[[580,55]]
v=table('checks/EPA_windows')
assert v.certified_id_coord.tolist()==[19,0,34,189,177]
assert v.no_cert_filter_id_coord.iloc[1]==359
c=table('checks/Paired')
q=table('data/Paired_Contrasts')
b=table('data/Core_RR')
assert len(c)==len(q)==4
for h in c.itertuples():
    trend=h.mode=='adjusted_trend'
    t=q[(q.country==h.country)&(q.trend==trend)].iloc[0]
    vals=b[(b.country==h.country)&(b.trend==trend)].set_index('product')
    np.testing.assert_allclose([h.RR_CAMS,h.RR_ACAG,h.ratio,h.lo,h.hi,h.p,h.Holm4],
                     [vals.RR.CAMS,vals.RR.ACAG,t.ratio,t.lo,t.hi,t.p,t.Holm4],atol=1e-10,rtol=1e-9)
np.testing.assert_allclose(multipletests(c.p,method='holm')[1],c.Holm4)
print('Verified exposure diagnostics, monitor coverage, eight estimates and four contrasts.')

# Reconstruct the five-year means from all released annual PM2.5 values.
annual=table('data/Annual_PM25')
assert annual.shape==(1512,5) and not annual.duplicated(['id','year']).any()
assert annual.groupby('id').year.nunique().eq(21).all() and annual.id.nunique()==72
assert annual.coverage.min()>=.99 and annual.year.between(2003,2023).all()
from replicate import windows
windows(p[p['mode']=='raw'],annual)
z=table('checks/Monitor_residuals')
q=table('checks/Monitor_QC')
assert len(z)==36 and len(q)==4
assert np.isfinite(z[['estimate','low','high']]).all().all() and z.high.gt(z.low).all()
assert q.draws.eq(2000).all() and (q.df==q.n-q['rank']).all()
assert q.sites.tolist()==[980,980,18,18] and q.n.tolist()==[7727,7727,137,137]
assert q.df.tolist()==[6727,5748,103,86]
assert (q.groupby('country')[['sites','n','years','seed']].nunique()==1).all().all()
for _,g in z.groupby(['country','mode','metric']):
    v=g.set_index('product')
    assert len(v)==3 and g.sites.nunique()==g.n.nunique()==g.df.nunique()==1
    np.testing.assert_allclose(v.estimate['ACAG-CAMS'],v.estimate.ACAG-v.estimate.CAMS,atol=1e-12)
    if g.metric.iloc[0]!='RMSE': assert g[g['product']!='ACAG-CAMS'][['estimate','high','low']].abs().le(1).all().all()
w=table('checks/Null_weights')
q=table('checks/Null_QC')
assert len(w)==16 and len(q)==4 and q.converged.all()
np.testing.assert_allclose(q.fitted_total,q.events,rtol=1e-11)
assert w.variance_fraction.between(0,1).all()
np.testing.assert_allclose(w.variance_fraction,(w.residual_SD/w.raw_SD)**2,atol=1e-12)
assert (w.groupby(['country','mode','weights'])[['r','raw_r','n']].nunique()==1).all().all()
m=w[w.weights=='Equal'].merge(d,on=['country','product','mode'],validate='1:1')
assert len(m)==8
np.testing.assert_allclose(m.r_x,m.r_y,atol=1e-11)
np.testing.assert_allclose(m.variance_fraction,m.retained_vs_raw,atol=1e-11)
print('Verified 1,512 annual means per product, 575 five-year windows per product, 36 monitor summaries and 16 exposure summaries.')

