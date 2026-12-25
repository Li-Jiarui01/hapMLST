"""Independent output audit from paired ST abundance tables, without training inputs."""
import csv,json,collections
from pathlib import Path
d=Path(__file__).resolve().parents[1]/'validation/loso'
def records(file):
 with (d/file).open() as h:yield from csv.DictReader(h,delimiter='\t')
obs=collections.defaultdict(list)
keys=set()
for r in records('samples.tsv'):
 p,v,s,k,depth=[r[i] for i in ('protocol','view','species','sample','depth')]
 assert (p,v,s,k) not in keys
 keys.add((p,v,s,k))
 y=json.loads(r['truth']);t={i:w/sum(y.values()) for i,w in y.items()}
 for a in ('baseline_','loso_'):
  x=json.loads(r[a+'abundance'])
  assert x and min(x.values())>=0 and abs(sum(x.values())-1)<1e-8
  tv=1-sum(min(t.get(i,0),w) for i,w in x.items())
  f1=2*len(x.keys()&t.keys())/(len(x)+len(t))
  exact=int(x.keys()==t.keys())
  joint=int(exact and tv<=.050000001)
  ok=int(r[a+'confidence'] in ('high','moderate'))
  vals=[f1,tv,exact,joint,ok,ok*joint]
  for col,z in zip(('F1','TV','exact','joint05','report','resolved_joint05'),vals):assert abs(float(r[a+col])-z)<1e-8
 for sub in ('all',s)+(('non_ecoli',) if s!='ecoli' else ()):
  for dep in ('all',depth):obs[p,v,sub,dep].append(r)
assert len(keys)==4419
for z in records('summary.tsv'):
 rs=obs.pop(tuple(z[k] for k in ('protocol','view','species','depth')))
 assert len(rs)==int(z['n'])
 for name in ('F1','TV','exact','joint05','report','resolved_joint05'):
  for tag in ('baseline','loso'):
   assert abs(sum(float(r[tag+'_'+name]) for r in rs)/len(rs)-float(z[name+'_'+tag]))<1e-8
assert not obs
for row in records('folds.tsv'):
 if row['held']!='pooled':
  assert set(row['train_species'].split(','))=={'ecoli','kpn','efae','sau'}-{row['held']}
 assert int(row['group_overlap'])==0
print('PASS 4419 sample pairs, all strata, fold isolation, abundance sums, exact ST, F1, TV and joint outcomes')
