import pandas as pd
cols=['island','target','profile']
def panel(tree,mode):
 d=pd.read_csv('v19/'+tree+'_private.csv')
 if mode!='tag':
    d.loc[d.strict & d.status.eq('U'),'status']='I'
 if mode not in ['old','tag']:
    conflict=(d.status!='U')&(d.ext!='U')&(d.ext!=d.status)|((d.status=='N')&d.strict)
    if mode!='retain':d=d[~conflict].copy()
    use=d.region.isin(['JAM','REU','MAU','NUE'])
    if mode=='regional':use=d.ext.ne('U')
    if mode=='clean':use=False
    if mode=='dual':d=d[d.status.eq(d.ext)].copy();use=False
    if mode=='full':d=d[d.full].copy()
    d.loc[(d.status=='U')&use,'status']=d.ext
 d=d[d.status!='U']
 return d[d.groupby(cols).status.transform('nunique')==2].copy()
