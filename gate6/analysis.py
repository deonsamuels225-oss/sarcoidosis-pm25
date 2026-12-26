"""Tables S3 and S8. Run from a v7 checkout with this directory added.

The default checks use only public results. --refit needs prepared local panels.
No health records, area-specific estimates or private inputs are written.
"""
from pathlib import Path
import argparse
import sys
import numpy as np
import pandas as pd
from scipy.stats import t
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PRODUCTS = ['CAMS', 'ACAG']
MODES = {'base': 'adjusted', 'trend': 'adjusted_trend'}
if not __debug__:
    raise RuntimeError('Run without -O so that input checks remain active.')


def close(a, b):
    np.testing.assert_allclose(np.asarray(a, float), np.asarray(b, float),
                               atol=1e-8, rtol=0)


def read(name, keys):
    return pd.read_csv(ROOT / name, float_precision='round_trip').set_index(
        keys.split(), verify_integrity=True)


def compare(beta, cov, q, df):
    a = q * np.array([1., -1.])
    delta = beta @ a
    se = np.sqrt(a @ cov @ a)
    assert se > 0
    half = se * t.ppf(.975, df)
    return [*np.exp(beta * q), delta, np.exp(delta), se,
            np.exp(delta-half), np.exp(delta+half), 2*t.sf(abs(delta/se), df)]


def terms(sd, corr):
    magnitude = (sd[0] - sd[1])**2
    pattern = 2*sd[0]*sd[1]*(1-corr)
    m = magnitude + pattern
    assert m > 1e-12 and abs(corr) <= 1
    return np.array([*sd, corr, magnitude, pattern, m,
                     100*magnitude/m, 100*pattern/m])


def measure(e, weights):
    z = e - np.average(e, axis=0, weights=weights)
    v = (z.T * weights) @ z / weights.sum()
    sd = np.sqrt(np.diag(v))
    summary = terms(sd, v[0, 1]/np.prod(sd))
    close(summary[5], np.average((z[:, 0]-z[:, 1])**2, weights=weights))
    return summary


def project(x, z, weights):
    sw = np.sqrt(weights[:, None])
    assert np.linalg.matrix_rank(z) == z.shape[1]
    b = np.linalg.lstsq(z * sw, x * sw, rcond=None)[0]
    return x - z @ b


def get_components(x, residuals):
    """Five sequential shares. The first two follow the specified entry order."""
    def ss(arr):
        return (np.c_[arr, arr[:, 0]-arr[:, 1]]**2).sum(0)
    rss = np.array([ss(x - x.mean(0)), *[ss(e) for e in residuals], np.zeros(3)])
    shares = -100*np.diff(rss, axis=0)/rss[0]
    close(shares.sum(0), 100)
    assert shares.min() >= -1e-8
    return shares.T


def public_check():
    coeff = read('data/Core_RR.csv', 'country trend product')
    unit = read('checks/Paired.csv', 'country mode')
    stats = read('checks/Null_weights.csv', 'country mode weights product')
    points = read('checks/PlotPoints.csv', 'country mode id start').sort_index()
    p, base_p = [], []
    for (country, model), row in paired.iterrows():
        mode = MODES[model]
        local = points.loc[country]
        raw = local.loc['raw', PRODUCTS].sort_index()
        for typ in ['FE', 'adjusted', 'adjusted_trend']:
            assert raw.index.equals(local.loc[typ].sort_index().index)
        assert len(raw) == row.n and raw.index.get_level_values('id').nunique()-1 == row.df
        e = local.loc[mode, PRODUCTS].sort_index().to_numpy()
        q = np.ptp(np.quantile(e, [.25, .75], axis=0, method='linear'), axis=0)
        beta = coeff.loc[(country, model == 'trend'), :].loc[PRODUCTS, 'beta'].to_numpy()
        v = np.array([[row.var_C, row.cov_CA], [row.cov_CA, row.var_A]])
        assert np.linalg.eigvalsh(v).min() >= 0
        close(q, [row.increment_C, row.increment_A])
        new = compare(beta, v, q, row.df)
        close(new, row[['rr_C','rr_A','log_ratio','ratio','jk_se','lo','hi','p']])
        original = compare(beta, v, np.ones(2), row.df)
        close(np.array(original)[[3,5,6,7]], unit.loc[(country, mode), ['ratio','lo','hi','p']])
        p.append(new[-1])
        base_p.append(original[-1])
        for label, key in [('Equal','equal'),('Null Poisson','expected_count')]:
            st = stats.loc[(country, mode, label), :].loc[PRODUCTS]
            cross = terms(st.residual_SD.to_numpy(), st.r.iloc[0])
            close(cross, disagreement.loc[(country,model,'primary',key), METRICS])
            if key == 'equal':
                close(cross, measure(e, np.ones(len(e))))
        if model == 'base':
            a = pd.get_dummies(raw.index.get_level_values('id'), dtype=float).values
            first = project(raw.values, a, np.ones(len(a)))
            es = [first] + [local.loc[k, PRODUCTS].sort_index().values
                            for k in ['FE','adjusted','adjusted_trend']]
            check_components(country, 'primary', 'area_time_cov_local', get_components(raw.values, es))
    adj = multipletests(p+base_p, method='holm')[1]
    close(multipletests(p, method='holm')[1], paired.holm_4)
    close(adj[:4], paired.holm_8_sensitivity)
    close(adj[4:], paired.unit_holm_8)
    print('Public checks passed for the paired contrasts, four- and eight-test '
          'adjustments, original area-first contributions and equal/count-weighted terms.')


def check_components(c, sample, order, values):
    columns = ['area','time','cov','local','remaining']
    if order.startswith('time'):
        columns[:2] = ['time','area']
    for var, row in zip(PRODUCTS + ['CAMS_minus_ACAG'], values, strict=True):
        close(row, components.loc[(c,sample,order,var), columns])


def refit(folder):
    import statsmodels.api as sm
    sys.path.insert(0, str(ROOT))
    import replicate as v7
    for c in ['SWE', 'USA']:
        raw = pd.read_parquet(folder/'02_exposure'/f'{c}.parquet')
        d = raw[raw.eligible].sort_values(['id','start']).reset_index(drop=True)
        pts = read('checks/PlotPoints.csv','country mode id start').sort_index()
        expected = pts.loc[(c,'raw'), PRODUCTS]
        assert not d.duplicated(['id','start']).any()
        assert d.set_index(['id','start']).index.equals(expected.index)
        close(d[PRODUCTS],expected)
        assert d.Y.ge(0).all() and d.N.gt(0).all()
        assert np.isfinite(d[v7.covariates+PRODUCTS+['N','Y']]).all().all()
        groups = [('primary',d)]
        if c=='USA':
            balanced = d[d.groupby('id').start.transform('size')==5]
            assert len(balanced)==230
            groups.append(('balanced',balanced))
        for sample, g in groups:
            x=g[PRODUCTS].values
            one=np.ones(len(g))
            for first, order in [('id','area_time_cov_local'),('start','time_area_cov_local')]:
                z0=pd.get_dummies(g[first], dtype=float).values
                es=[project(x,z0,one)]
                es.extend(project(x,v7.design(g,k),one) for k in ['FE','adjusted','adjusted_trend'])
                check_components(c,sample,order,get_components(x,es))
            for model, mode in MODES.items():
                z=v7.design(g,mode)
                e=project(x,z,one)
                close(measure(e,one),disagreement.loc[(c,model,sample,'equal'), METRICS])
                if sample!='primary':
                    continue
                null=sm.GLM(g.Y.values,z,offset=np.log(g.N.values),family=sm.families.Poisson()).fit(tol=1e-10,maxiter=120)
                assert null.converged and np.all(null.mu>0)
                close(measure(project(x,z,null.mu),null.mu),disagreement.loc[(c,model,sample,'expected_count'), METRICS])
                q=np.ptp(np.quantile(e,[.25,.75],axis=0),axis=0)
                rc=paired.loc[c,model]
                close(q,[rc.increment_C,rc.increment_A])
                beta=np.asarray(v7.fit(g,mode))
                slopes, recomputed, fractions=[],[],[]
                for omit in sorted(g.id.unique()):
                    sub=g[g.id!=omit]
                    b=np.asarray(v7.fit(sub,mode))
                    slopes.append(b)
                    w=np.ones(len(sub))
                    ed=project(sub[PRODUCTS].values,v7.design(sub,mode),w)
                    fractions.append(measure(ed,w)[-2:])
                    qd=np.ptp(np.quantile(ed,[.25,.75],axis=0),axis=0)
                    recomputed.append(np.exp((b*qd)@[1.,-1.]))
                cov=np.cov(np.asarray(slopes).T,ddof=0)*(len(slopes)-1)
                close(cov,[[rc.var_C,rc.cov_CA],[rc.cov_CA,rc.var_A]])
                close(compare(beta,cov,q,len(slopes)-1),rc[['rr_C','rr_A','log_ratio','ratio','jk_se','lo','hi','p']])
                fixed=np.exp((np.asarray(slopes)*q)@[1.,-1.])
                close([min(fixed),max(fixed),min(recomputed),max(recomputed)],
                      rc[['delete_min','delete_max','recomputed_min','recomputed_max']])
                close(np.array([np.min(fractions,0),np.max(fractions,0)]).T.ravel(),ranges.loc[c,model])
                if (c,model)==('USA','trend'):
                    share=100*np.square(e[g.id.eq('USA_06'),0]-e[g.id.eq('USA_06'),1]).sum()/np.square(e[:,0]-e[:,1]).sum()
                    assert round(share,1)==52.5
                    flips=[i for i,u in zip(sorted(g.id.unique()),fractions) if u[0]<u[1]]
                    assert flips==['USA_06']
    print('Full checks passed for 8 fits, 280 omitted-area fits, both entry orders, '
          'balanced panel, null weighting and deletion ranges.')


METRICS='sd_C sd_A r scale pattern centered_msd scale_pct pattern_pct'.split()
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refit',type=Path,help='Local analysis directory containing 02_exposure')
    args=parser.parse_args()
    paired=read('gate6/paired.csv','country model').sort_index()
    disagreement=read('gate6/disagreement.csv','country model sample weight').sort_index()
    components=read('gate6/components.csv','country sample order variable').sort_index()
    ranges=read('gate6/ranges.csv','country model').sort_index()
    assert tuple(map(len,[paired,disagreement,components,ranges]))==(4,10,18,4)
    public_check()
    if args.refit:
        refit(args.refit)

