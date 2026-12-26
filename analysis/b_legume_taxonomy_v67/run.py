import argparse, importlib.util, json, re, sys
from pathlib import Path
import pandas as pd
import pyreadr
p66=Path(__file__).resolve().parents[1]/'b_legume_phylogeny_v66'/'run.py'
spec=importlib.util.spec_from_file_location('v66',p66); v66=importlib.util.module_from_spec(spec);spec.loader.exec_module(v66)
def norm(s):return s.astype('string').str.strip().str.replace(r'\s+',' ',regex=True).str.casefold()
def unique_map(df,key,value):
    d=df[[key,value]].dropna().drop_duplicates()
    return d[~d[key].duplicated(keep=False)].set_index(key)[value]
def registry(n):
    n=n[n.taxon_rank.eq('Species')].copy()
    acc=n[n.taxon_status.eq('Accepted')].copy()
    # WCVP IDs are read using the same pyreadr representation as v59.
    ids=unique_map(acc,'plant_name_id','taxon_name')
    acc['key']=norm(acc.taxon_name)
    a=unique_map(acc,'key','taxon_name')
    syn=n[n.taxon_status.isin(['Synonym','Orthographic'])].copy()
    syn['key']=norm(syn.taxon_name);syn['acc']=syn.accepted_plant_name_id.map(ids)
    # Any accepted-name collision (even ambiguous) cannot be rescued by synonym.
    s=unique_map(syn[~syn.key.isin(acc.key)],'key','acc')
    return pd.concat([a,s])
def reconcile(df,name,value,mapping,allowed=None):
    x=df[[name,value]].copy();x['acc']=norm(x[name]).map(mapping)
    if allowed is not None:x=x[x[value].isin(allowed)]
    z=x[['acc',value]].dropna().drop_duplicates()
    conflict=int(z[z.acc.duplicated(keep=False)].acc.nunique())
    out=z[~z.acc.duplicated(keep=False)].rename(columns={'acc':name})
    audit=dict(input_rows=len(df),eligible_rows=len(x),mapped_rows=int(x.acc.notna().sum()),mapped_species=x.acc.nunique(),conflicting_species=conflict,retained_species=len(out))
    return out,audit
def enhanced_match(mapping):
    def match(tree,aliases,last=False):
        acc=set(aliases.acc); choices={}
        for tip in tree.get_terminals():
            z=tip.name.split('_')
            if len(z)<3 or z[0] not in v66.SUB:continue
            nm=' '.join(z[1:3]); a=mapping.get(nm.strip().casefold())
            if a not in acc:continue
            choices.setdefault(a,[]).append((nm!=a,tip.name,tip,z[0]))
        return {a:sorted([z for z in v if z[0]==min(w[0] for w in v)],key=lambda z:z[1])[-1 if last else 0] for a,v in choices.items()}
    return match
def read_eudis(path):
    for enc in ['utf-8-sig','latin1']:
        try:d=pd.read_csv(path,sep=None,engine='python',encoding=enc);break
        except UnicodeDecodeError:continue
    d.columns=[re.sub('[^a-z0-9]+','_',str(c).strip().lower()).strip('_') for c in d.columns]
    req=['species_powo','thalassochorous','freshwater_hydrochorous','further_clarification_needed']
    if not set(req).issubset(d.columns):raise ValueError('EuDiS column mismatch: '+','.join(d.columns))
    # Schema probe confirmed POWO entries include taxonomic author strings.
    # Restrict to species binomials; exclude infraspecific taxa and hybrids.
    s=d.species_powo.astype('string')
    bad=s.str.contains(r'\\b(subsp|ssp|var|forma|f)\\.\\s|×|\\s[xX]\\s',regex=True,na=False)
    d=d[~bad].copy()
    d['species_powo']=d.species_powo.astype('string').str.extract(r'^\\s*([A-Z][a-zA-Z-]+\\s+[a-z][a-zA-Z-]+)\\b',expand=False)
    return d
def main():
    p=argparse.ArgumentParser()
    for name in ['native','geography','islands','symmetry','dispersal','tree','wcvp','output','eudis']:p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    work=a.output.parent/'harmonized';work.mkdir(exist_ok=True)
    n=pyreadr.read_r(str(a.wcvp)); mapping=registry(n[next(iter(n))]);del n
    v66.match_tree=enhanced_match(mapping)
    j=pd.read_csv(a.dispersal,low_memory=False)
    w=pd.read_csv(a.symmetry,low_memory=False)
    modes,jlog=reconcile(j,'Accepted_Name','Seed_Dispersal_Category',mapping,{'Hydrochory','Zoochory','Autochory','Anemochory'})
    sym,wlog=reconcile(w,'accepted_species','raw_symmetry',mapping,{'BiSymmetry','RadSymmetry'})
    sym.to_csv(work/'sym.csv',index=False);modes.to_csv(work/'jin.csv',index=False)
    audit=[dict(source='Jin',**jlog),dict(source='Wang',**wlog)]
    def replay(label,disp):
        sys.argv=['v66','--native',str(a.native),'--geography',str(a.geography),'--islands',str(a.islands),'--symmetry',str(work/'sym.csv'),'--dispersal',str(disp),'--tree',str(a.tree),'--output',str(a.output/label)]
        print('REPLAY',label,flush=True);v66.main()
    replay('JIN_HARMONIZED',work/'jin.csv')
    status={'source':'EuDiS v1','retrieved':a.eudis.is_file(),'schema_ok':False}
    if a.eudis.is_file():
        try:
            d=read_eudis(a.eudis);status['schema_ok']=True
            for typ,col,code in [('MARINE','thalassochorous','THA'),('FRESHWATER','freshwater_hydrochorous','HYD')]:
                z=d[~d.further_clarification_needed.fillna('').astype(str).str.upper().str.contains(code,regex=False)].copy()
                z['flag']=pd.to_numeric(z[col],errors='coerce')
                z,log=reconcile(z,'species_powo','flag',mapping,{0,1})
                z=z.rename(columns={'species_powo':'Accepted_Name'})
                jnames=set(modes.Accepted_Name);log['new_species_vs_jin']=int((~z.Accepted_Name.isin(jnames)).sum());log['positive_species']=int(z.flag.eq(1).sum())
                log['positive_new_vs_jin']=int((z.flag.eq(1)&~z.Accepted_Name.isin(jnames)).sum())
                audit.append(dict(source='EuDiS_'+typ,**log))
                z['Seed_Dispersal_Category']=z.flag.map({1:'Hydrochory',0:'Other'})
                file=work/(typ+'.csv');z[['Accepted_Name','Seed_Dispersal_Category']].to_csv(file,index=False)
                replay('EUDIS_'+typ,file)
        except (ValueError,KeyError) as e:
            if status['schema_ok']:raise
            status['schema_error']=str(e)
    else:status['blocker']='Public Figshare fetch did not produce a file'
    pd.DataFrame(audit).to_csv(a.output/'MATCH_AUDIT.csv',index=False)
    (a.output/'EUDIS_STATUS.json').write_text(json.dumps(status,indent=2))
    print('MATCH_AUDIT',pd.DataFrame(audit).to_string(index=False));print('EUDIS_STATUS',json.dumps(status))
if __name__=='__main__':main()
