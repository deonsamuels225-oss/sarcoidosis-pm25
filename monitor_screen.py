"""Check US EPA annual records for parameter 88101 without changing the analysis sample."""
from pathlib import Path
import hashlib,sys
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
out=root/'checks'
out.mkdir(exist_ok=True)
def audit(folder):
    states=set(pd.read_csv(root/'data'/'US_fips.csv')['fips'].astype(str).str.zfill(2))
    assert len(states)==51
    files=pd.read_csv(root/'data'/'epa_sha256.csv').set_index('file')
    steps=[];codes=[];kept=[];uncert=[]
    for yr in range(2003,2024):
        path=folder/f'us{yr}.csv'
        assert hashlib.sha256(path.read_bytes()).hexdigest()==files.loc[path.name,'sha256'],path.name
        raw=pd.read_csv(path,low_memory=False)
        a=raw.loc[raw['State Code'].astype(str).str.zfill(2).isin(states)&(raw['Parameter Code']==88101)&
            raw['Event Type'].isin(['No Events','Events Included'])&
            raw['Pollutant Standard'].eq('PM25 Annual 2012')&
            raw['Metric Used'].eq('Quarterly Means of Daily Means')&
            raw['Sample Duration'].isin(['24 HOUR','24-HR BLK AVG'])].copy()
        assert a.Year.eq(yr).all() and a['Units of Measure'].eq('Micrograms/cubic meter (LC)').all()
        a['id']=a['State Code'].astype(str).str.zfill(2).radd('USA_')+'_'+a['County Code'].astype(str)+'_'+a['Site Num'].astype(str)
        b=a[a['Completeness Indicator']=='Y']
        good=b.dropna(subset=['Method Name','Arithmetic Mean','Latitude','Longitude']).copy()
        good['loc']=good.id+'_'+good.Latitude.round(5).astype(str)+'_'+good.Longitude.round(5).astype(str)
        good=good.sort_values(['Valid Day Count','POC','Sample Duration'],ascending=[False,True,True])
        cert=good[good['Certification Indicator']=='Certified']
        one=cert.drop_duplicates('id')
        kept.append(one)
        uncert.append(good.drop_duplicates('id'))
        for flag,u in good.groupby('Certification Indicator',dropna=False):
            codes.append([yr,flag,len(u),u.id.nunique()])
        steps.append([yr,len(a),len(b),len(good),good.id.nunique(),len(cert),len(one),one['State Code'].nunique()])
    counts=pd.DataFrame(steps,columns='year standard_rows complete_rows required_fields sites_before_cert cert_rows sites_after_cert jurisdictions'.split())
    status=pd.DataFrame(codes,columns='year certification rows sites'.split())
    counts.to_csv(out/'EPA_selection.csv',index=False)
    status.to_csv(out/'EPA_certification.csv',index=False)
    u=pd.concat(kept)
    rows=[]
    for first in [2004,2007,2010,2013,2016]:
        vals=[first,first+4]
        for full in [u,pd.concat(uncert)]:
            w=full[full.Year.between(first,first+4)]
            vals.extend([sum(w.groupby(col).Year.nunique()==5) for col in ['id','loc']])
        rows.append(vals)
    windows=pd.DataFrame(rows,columns='first last certified_id certified_id_coord no_cert_filter_id no_cert_filter_id_coord'.split())
    assert windows.certified_id_coord.tolist()==[19,0,34,189,177],windows.to_string(index=False)
    windows.to_csv(out/'EPA_windows.csv',index=False)
    print(counts.query('2007 <= year <= 2013').to_string(index=False),status.query('year==2011').to_string(index=False),windows.to_string(index=False),sep='\n')
    return u
if __name__=='__main__':
    audit(Path(sys.argv[1]))



