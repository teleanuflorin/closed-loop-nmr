import os,sys,json; v=sys.argv[1]; H=f"/tmp/w/rs/{v}"; os.environ["SBD"]=H; os.environ["SHIFTTAB"]=H+"/real_sample/shift_table_1H.pkl"; sys.path[:0]=[H+"/real_sample",H+"/chefnmr2_ten_cases/code"]
import ring_shapes as RS, time; assert RS.__file__.startswith(H) and RS.G.__file__.startswith(H),RS.G.__file__
C={"old":"/mnt/project-files/spynach_bayes_design/chefnmr2_ten_cases/cases/","new":"/tmp/w/full/cases/"}[v]; O=f"/tmp/w/rs/cases_{v}/"
for d in sorted(os.listdir("/tmp/w/full/cases")):
    if not os.path.exists(f"/tmp/w/full/cases/{d}/case.json") or os.path.exists(O+d+"/case.json"): continue
    t=time.time(); c=json.load(open(C+d+"/case.json")); RS.add(c,2); os.makedirs(O+d,exist_ok=True); json.dump(c,open(O+d+"/case.json","w")); print(d,round(time.time()-t),"s",flush=True)
print("done",flush=True)
