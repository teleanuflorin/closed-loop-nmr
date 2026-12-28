import sys,json,csv,copy,os,numpy as np
ROOT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..'); os.makedirs('run',exist_ok=True)
sys.path.insert(0,ROOT+'/real_sample')
import rdkit.Chem.rdMolDescriptors
import make_case as M, real_sample as R
T="CC1=CCC(C)(C)C=CC(=O)C(C)=CCC1"
rows=[r for r in csv.reader(open(ROOT+'/chefnmr2_ten_cases/inputs_and_rankings/ten_cases_ranked_candidates.csv')) if r and r[0]=='NMRShiftDB2-257']
cd=[(r[6],int(r[7])) for r in rows if int(r[7])>=2]
c=json.load(open(ROOT+'/chefnmr2_ten_cases/cases/NMRShiftDB2-257/case.json'))
s={"id":"zerumbone rehearsal (published CDCl3 peak list)","h":c["input"]["h"],"c":c["input"]["c"],"candidates":cd}
json.dump(s,open('run/sample_rehearsal.json','w'),indent=1)
out=M.make(s); json.dump(out,open('run/case6.json','w'),default=lambda o:o.item() if hasattr(o,'item') else str(o))
R.main(["init","run/b6","run/case6.json","--snr","1000","--mhz", "599.86", "--no-add-scans"])
R.main(["next","run/b6","--workers","4"])
S=R.load('run/b6'); 
import os
for k in("tocsy","noesy"): R.library(S,k,4)
# without the true structure
o=json.load(open('run/case6.json')); ti=[i for i,x in enumerate(o["constitutions"]) if x["smiles"]==T][0]; print("truth constitution",ti)
keep=[i for i,h in enumerate(o["case"]["candidates"]) if h["constitution"]!=ti]
o["constitutions"].pop(ti); o["alternatives"]=[o["alternatives"][i] for i in keep]
H=[o["case"]["candidates"][i] for i in keep]
for h in H: h["constitution"]-=h["constitution"]>ti
o["case"]["candidates"]=H; json.dump(o,open('run/case5.json','w'))
R.main(["init","run/b5","run/case5.json","--snr","1000","--mhz", "599.86", "--no-add-scans"])
a=np.load('run/b6/library_tocsy.npy'); np.save('run/b5/library_tocsy.npy',np.delete(a,ti,0))
a=np.load('run/b6/library_noesy.npy'); np.save('run/b5/library_noesy.npy',a[keep])
