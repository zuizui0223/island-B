import json,csv,sys
from pathlib import Path
w=csv.writer(sys.stdout)
w.writerow('panel groups islands hits baseline_hits accuracy balanced_accuracy p_gain'.split())
for k,(g,rows,null) in json.loads(Path(__file__).with_name('summary.json').read_text()).items():
 n=sum(v for y,h,b,v in rows)
 hits=sum(h*v for y,h,b,v in rows)
 base=sum(b*v for y,h,b,v in rows)
 sensitivity=[sum(h*v for y,h,b,v in rows if y==i)/sum(v for y,h,b,v in rows if y==i) for i in (0,1)]
 assert sum(f for x,f in null)==2**g and 0<=hits<=n
 p=sum(f for x,f in null if x>=hits-base)/2**g
 w.writerow([k,g,n,hits,base,hits/n,sum(sensitivity)/2,p])
# One connected group is held out. Split votes equally for tied training accuracy.
for panel,groups in json.loads(Path(__file__).with_name('validation.json').read_text()).items():
 total=sum(n for n,_ in groups)
 aggregate=[sum(scores[i] for _,scores in groups) for i in range(8)]
 correct=baseline=0
 for n,scores in groups:
  train=[u-v for u,v in zip(aggregate,scores)]
  def held_out(indices):
   best=max(train[i] for i in indices)
   chosen=[i for i in indices if train[i]==best]
   return sum(scores[i] for i in chosen)/len(chosen)
  correct+=held_out(range(8));baseline+=held_out(range(2))
 w.writerow([panel+'/trained',len(groups),total,correct,baseline,correct/total,'',''])
