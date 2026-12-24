import os; H = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("WORK", "work")      # WORK: folder with the ChefNMR2 clone, its checkpoints and all intermediate files
import json,csv,glob,os
R=W+'/'; D=os.path.join(H,'../../inputs_and_rankings/')
data={}
for s in ('nmrexp','nmrshiftdb2','specteach','known_natural_products','taxanes','novel_natural_products'):
    for l in open(R+f'chefnmr2/data/{s}.jsonl'):
        r=json.loads(l); data[r['id']]=(s,r)
json.dump({'n_per_set':{s:sum(v[0]==s for v in data.values()) for s in {v[0] for v in data.values()}}},open(D+'counts.json','w'))
with open(D+'experimental_inputs_all.jsonl','w') as f:
    for k,(s,r) in data.items(): f.write(json.dumps({'set':s,**{q:r[q] for q in ('id','formula','smiles','c','h')}})+'\n')
full=[json.loads(l) for l in open(R+'run/rank100.jsonl')]; scr={}
for l in open(R+'run/screen.jsonl'):
    r=json.loads(l); scr.setdefault(r['id'],r)
sel=[x['id'] for x in json.load(open(R+'run/selected.json'))]
for n,rows in (('ranking_100_samples',full),('screen_12_samples',scr.values())):
    with open(D+n+'.jsonl','w') as f:
        for r in rows: f.write(json.dumps(r)+'\n')
print(list(next(iter(scr.values())).keys()))
with open(D+'ten_cases_ranked_candidates.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['case','formula','13C shifts (ppm)','1H peaks (ppm, nH, multiplicity)','reported structure','rank','candidate','votes','valid samples','candidate is reported','kept as hypothesis'])
    for i in sel:
        r=next(q for q in full if q['id']==i); d=data[i][1]; J=json.load(open(R+f'cases/{i}/case.json'))
        x=next(q for q in json.load(open(R+'run/selected.json')) if q['id']==i); keep={c[0] for c in x['cands']}
        for n,c in enumerate(r['candidates'],1):
            w.writerow([i,d['formula'],' '.join(map(str,d['c'])),'; '.join(f"{a} {b}H {m}" for a,b,m in d['h']),d['smiles'],n,c['smiles'],c['votes'],r['n_valid'],'yes' if n==x['reported_rank'] else '','yes' if c['smiles'] in keep else ''])
