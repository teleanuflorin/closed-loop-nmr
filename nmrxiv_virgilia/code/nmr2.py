import re,os,glob,numpy as np
def par(f): return {k:v.strip() for k,v in re.findall(r"^##\$(\w+)= *([^\n]*)",open(f,encoding='latin1').read(),re.M)}
DATA = os.environ.get("NMRXIV_DATA", "data")                     # where the downloaded nmrXiv samples are, one folder x<sample> each
def root(s): return [d for d in glob.glob(f'{DATA}/x{s}/data/*/') if 'meta' not in d][0]
def ax(p): n=int(p['SI']); return float(p['OFFSET'])-np.arange(n)*float(p['SW_p'])/float(p['SF'])/n
def two(s,e):
    d=f'{root(s)}{e}/pdata/1/'; a,b=par(d+'procs'),par(d+'proc2s'); n2,n1,x2,x1=int(a['SI']),int(b['SI']),int(a['XDIM']),int(b['XDIM'])
    q=np.fromfile(d+'2rr',('<' if a['BYTORDP']=='0' else '>')+'i4').astype(float).reshape(n1//x1,n2//x2,x1,x2).transpose(0,2,1,3).reshape(n1,n2)
    return ax(b),ax(a),q      # F1 ppm, F2 ppm, data[F1,F2]
def one(s,e):
    d=f'{root(s)}{e}/pdata/1/'; a=par(d+'procs'); return ax(a),np.fromfile(d+'1r',('<' if a['BYTORDP']=='0' else '>')+'i4').astype(float)
