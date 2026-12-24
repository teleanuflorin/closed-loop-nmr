import os; H = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get("WORK", "work")      # WORK: folder with the ChefNMR2 clone, its checkpoints and all intermediate files
import sys,json; sys.path[:0]=[os.path.join(H,".."),H]
import gencase as G, os
def rows():
    d={}
    for f in ["taxanes","known_natural_products","novel_natural_products","nmrshiftdb2","nmrexp","specteach"]:
        for l in open(W+f"/chefnmr2/data/{f}.jsonl"): x=json.loads(l); x["set"]=f; d[x["id"]]=x
    return d
def make(i,cands,out=W+"/cases",**k):
    r=rows()[i]; case,con,alts=G.build(i,r,cands,r["smiles"],**k); os.makedirs(f"{out}/{i}",exist_ok=True)
    f=lambda o:o.item() if hasattr(o,"item") else str(o)
    json.dump({"case":case,"constitutions":con,"alternatives":alts,"reported":r["smiles"],"set":r["set"],"input":{"formula":r["formula"],"h":r["h"],"c":r["c"]}},open(f"{out}/{i}/case.json","w"),default=f)
    return case,con
if __name__=="__main__":
    make("NMRShiftDB2-073",[("C=C1CCC=C(C)CCC2C1CC2(C)C",17),("C=C1CCC(C)=CCCC2CC(C)(C)C12",3)],out=W+"/test")
