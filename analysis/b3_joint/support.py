import pandas as pd,numpy as np
d=pd.read_csv('event_private.csv')
def samples():
 for rule in ['tagged','strict','explicit','drop_conflict','range_proxy']:
    x=d.copy()
    if rule!='tagged':
        x.loc[(x.status=='U')&x['strict_explicit' if rule=='explicit' else 'strict'],'status']='I'
    if rule=='drop_conflict':x=x[~((x.status=='N')&x.strict)]
    if rule=='range_proxy':x.loc[(x.status=='U')&(x.range=='in'),'status']='N'
    x=x[x.status!='U']
    for geo in ['all','noHAW']:
        y=x if geo=='all' else x[x.region.fillna('')!='HAW']
        for exact in [True,False]:
            cols=['island','target']+['profile']*exact
            z=y[y.groupby(cols).status.transform('nunique')==2]
            yield rule,geo,exact,cols,z
if __name__=='__main__':
 for rule,geo,exact,cols,z in samples():
    print(rule,geo,exact,len(z),z.island.nunique(),z.block.nunique(),z.species.nunique(),z.groupby(cols).ngroups)
