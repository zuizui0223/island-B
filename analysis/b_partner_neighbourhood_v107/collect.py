import sys,re,time,collections,requests,pandas as pd,pyreadr
targets=[l.strip() for l in open(sys.argv[1]) if l.strip()];names=sys.argv[2];out=sys.argv[3]
n=pyreadr.read_r(names);n=n[list(n)[0]];n=n[n.taxon_rank.isin(['Species','Subspecies','Variety'])&n.family.eq('Fabaceae')];acc=n[n.taxon_status.eq('Accepted')].set_index('plant_name_id').genus
n['ag']=n.accepted_plant_name_id.map(acc);n=n.dropna(subset=['ag','taxon_name']);n['bi']=n.taxon_name.str.split().str[:2].str.join(' ')
# a binomial may be used by an accepted species and by a synonym: the accepted use wins
n['o']=n.taxon_status.ne('Accepted');M=n.sort_values('o').drop_duplicates('bi').set_index('bi').ag.to_dict();ts=set(targets);allg=set(n.ag)
s=n[n.ag.isin(ts)];sp=s.groupby(s.bi.str.split().str[0]).size();qs=sorted(ts|set(sp.index[sp>=3]));print('targets',len(ts),'names searched',len(qs))
R={'Allorhizobium':'','Aminobacter':'','Azorhizobium':'','Bradyrhizobium':'','Burkholderia':'','Paraburkholderia':'Burkholderia','Trinickia':'Burkholderia','Cupriavidus':'','Devosia':'','Ensifer':'','Sinorhizobium':'Ensifer','Mesorhizobium':'','Methylobacterium':'','Microvirga':'','Neorhizobium':'','Ochrobactrum':'','Pararhizobium':'','Phyllobacterium':'','Rhizobium':''}
org='('+' OR '.join(f'{r}[Organism]' for r in R)+')';U='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(f,**p):
    for k in range(6):
        try:
            r=requests.post(U+f,data=dict(p,db='nuccore',retmode='json',tool='island_b_hosts'),timeout=90);r.raise_for_status();j=r.json();time.sleep(.4);return j
        except Exception:
            if k==5:raise
            time.sleep(3*(k+1))
S=collections.defaultdict(set);SN=collections.defaultdict(set);seen=set();cap=0
for q in qs:
    e=get('esearch.fcgi',term=f'"{q}"[All Fields] AND {org}',retmax=4000)['esearchresult'];ids=[i for i in e.get('idlist',[]) if i not in seen];cap+=int(e.get('count',0))>4000;seen|=set(ids)
    for a in range(0,len(ids),300):
        d=get('esummary.fcgi',id=','.join(ids[a:a+300])).get('result',{})
        for u in d.get('uids',[]):
            x=d[u];k=x.get('subtype','').split('|');v=x.get('subname','').split('|')
            if len(k)!=len(v) or 'host' not in k:continue
            h=re.sub(r'[^A-Za-z .-]',' ',v[k.index('host')]).split()
            if not h:continue
            h=[h[0].capitalize()]+[y.lower() for y in h[1:]];g=M.get(' '.join(h[:2])) if len(h)>1 else None
            if g is None:g=h[0] if h[0] in allg and (len(h)==1 or h[1] in('sp.','sp','spp.','spp') or True) else None
            r=x.get('organism','').replace('uncultured ','').split()
            if g not in ts or not r or r[0] not in R:continue
            st=next((v[k.index(z)] for z in('strain','isolate','clone') if z in k),x.get('accessionversion',u));key=(g,R[r[0]] or r[0]);S[key].add(st)
            if re.search(r'nod[ABC]\b',x.get('title','')):SN[key].add(st)
print('records read',len(seen),'searches above cap',cap)
T=pd.DataFrame([(g,r,len(v),len(SN.get((g,r),()))) for (g,r),v in sorted(S.items())],columns=['genus','rhizobia','strains','nod_strains']);T.to_csv(out,index=False);print('TABLE_START')
for t in T.itertuples(index=False):print(*t,sep=',')
print('TABLE_END');k=T[T.strains>=2];print('genera with >=2 strains',k.genus.nunique(),'of',len(ts),'none:',sorted(ts-set(k.genus)))
