# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas", "requests", "beautifulsoup4"]
# [tool.uv]
# exclude-newer = "2026-12-07T00:00:00Z"
# ///
"""Discover actual CDC filenames from cycle indexes; download relevant files."""
from pathlib import Path
import hashlib, re
import pandas as pd
import requests
from bs4 import BeautifulSoup
ROOT=Path(__file__).resolve().parents[1]; RAW=ROOT/'nhanes_data/raw'; OUT=ROOT/'results/09_reproduce_fib4'
PAT=r'alcohol use|smoking|body measures|blood pressure|diabetes|cholesterol|triglyceride|fasting glucose|plasma glucose|hepatitis [bc]|fasting questionnaire|fasting status|glucose and insulin|lipid profile'
BASE='https://wwwn.cdc.gov'; session=requests.Session(); session.headers['User-Agent']='NHANES replication research/1.0'
def main():
    OUT.mkdir(parents=True,exist_ok=True); rows=[]; inventory=[]; errors=[]
    for y in range(1999,2018,2):
        folder=RAW/str(y); folder.mkdir(parents=True,exist_ok=True); found={}
        for component in ['Questionnaire','Examination','Laboratory']:
            url=f'{BASE}/nchs/nhanes/search/datapage.aspx?Component={component}&CycleBeginYear={y}'
            try:
                r=session.get(url,timeout=90); r.raise_for_status(); soup=BeautifulSoup(r.text,'html.parser')
                for tr in soup.select('tr'):
                    title=tr.get_text(' ',strip=True)
                    if not re.search(PAT,title,re.I): continue
                    for a in tr.select('a[href]'):
                        m=re.search(r'/([^/]+)\.xpt(?:\?|$)',a['href'],re.I)
                        if m: found[m[1]]=(title,requests.compat.urljoin(url,a['href']))
            except Exception as e: errors.append(dict(year=y,file=component,error=str(e)))
        if not found: errors.append(dict(year=y,file='index',error='No matching XPT links discovered'))
        for name,(title,url) in found.items():
            p=folder/(name+'.xpt'); tmp=p.with_suffix('.tmp')
            try:
                if not p.exists():
                    r=session.get(url,timeout=120); r.raise_for_status(); tmp.write_bytes(r.content); pd.read_sas(tmp,format='xport'); tmp.replace(p)
                d=pd.read_sas(p,format='xport'); d.columns=d.columns.str.upper()
                if 'SEQN' not in d or d.SEQN.isna().any(): raise ValueError('Missing SEQN')
                rows.append(dict(year=y,file=name,title=title,url=url,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),rows=len(d),duplicate_seqn=int(d.SEQN.duplicated().sum())))
                inventory.extend(dict(year=y,file=name,variable=c,nonmissing=int(d[c].notna().sum())) for c in d)
            except Exception as e: errors.append(dict(year=y,file=name,error=str(e)))
            finally: tmp.unlink(missing_ok=True)
    pd.DataFrame(rows).to_csv(OUT/'download_manifest.csv',index=False); pd.DataFrame(inventory).to_csv(OUT/'variable_inventory.csv',index=False)
    pd.DataFrame(errors,columns=['year','file','error']).to_csv(OUT/'download_errors.csv',index=False)
    if errors: raise SystemExit('Download errors: inspect download_errors.csv before proceeding')
if __name__=='__main__': main()

