import os,sys,json; H="/tmp/w/rs/new"; os.environ["SBD"]=H; os.environ["SHIFTTAB"]=H+"/real_sample/shift_table_1H.pkl"; sys.path[:0]=[H+"/real_sample",H+"/chefnmr2_ten_cases/code"]
import ring_shapes as RS, numpy as np
o=RS.measure
def m(mh,cf,iso,g,J):
    h=cf.GetPositions()[:iso.GetNumAtoms()]; return o(mh,cf,iso,g,J)[0], np.linalg.norm(h[:,None]-h[None],axis=-1)      # duplicates judged before the renaming, as in the old program
RS.measure=m
O=json.load(open("/tmp/w/rs/cases_old/NMRShiftDB2-257/case.json")); c=json.load(open("/tmp/w/full/cases/NMRShiftDB2-257/case.json"))
for i in (2,9):
    h=c["case"]["candidates"][i]; q=RS.more_shapes((c["constitutions"][h["constitution"]],h["smiles"],i)); p=O["shapes"][i]
    print(i,"equal to the old list:",[[u["E_kJ"] for u in q[k]]==[u["E_kJ"] for u in p[k]] for k in ("minima","distorted")])
