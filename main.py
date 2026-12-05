import json,os
from math import log
from statistics import median as md
def classify_series(ts,vs):
 cut=0.4*md(vs);w=[(a,b) for a,b in zip(ts,vs) if b>cut]
 if 15<=len(w)<len(vs):ts,vs=[a for a,_ in w],[b for _,b in w]
 n=len(vs)
 if n<15 or ts[-1]-ts[0]<14:return"insufficient_data",None
 lg=[log(x) for x in vs];sm=[md(lg[max(0,i-1):i+2]) for i in range(n)]
 bs=md([md(lg[max(0,i-2):i+3]) for i in range(12)])
 dg=md(sm[-8:])-bs;pk=max(sm)-bs
 if pk>.3 and pk-dg>.3 and dg<.5*pk and sm[-1]<bs+.5*pk:
  k=next(i for i in range(n) if sm[i]>bs+.3*pk)
  return("spike_recovery",(ts[k-1]+ts[k])/2) if 5<=k<n else("no_change",None)
 if dg<.15:return"no_change",None
 dp=0
 for i,x in enumerate(sm):
  if x<=bs+.3*dg:dp=i+1
 while 0<dp<n and sm[dp-1]>bs+.03 and sm[dp-1]<=sm[dp]+.02:dp-=1
 if dp>=n:return"no_change",None
 if n-dp<=5 and ts[-1]-ts[dp]<7:return"insufficient_data",None
 on=(ts[dp-1]+ts[dp])/2 if dp else ts[0]
 z=sum(bs+.15*dg<x<bs+.85*dg for x in sm[dp:]);q=max(1,(n-dp)//4);ey=md(sm[dp:dp+q])
 if z>3 and md(sm[n-q:])-ey>.13:
  el=bs+.7*dg;k=next((i for i in range(dp,n) if sm[i]>el),n-1);at=ts[dp+q//2];ct=(ts[k-1]+ts[k])/2
  pa=at-(ey-bs)*(ct-at)/((el-ey) or 1e-9);pb=ts[dp]-(sm[dp]-bs)*(ts[k]-ts[dp])/((el-sm[dp]) or 1e-9)
  if abs(pa-pb)<=5 and ts[dp]-pa<=.5*(ts[-1]-ts[dp]):on=max(ts[0],pa)
  return"sustained_rise",on
 return"step_stable",on
_id=os.environ.get("MAKEFUN_INPUT_DIR","/input");_od=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
os.makedirs(_od,exist_ok=True)
for _f in os.listdir(_id):
 if _f.endswith(".in"):
  _d=json.load(open(_id+"/"+_f))
  try:_l,_o=classify_series([float(x) for x in _d["timestamps"]],[float(x) for x in _d["values"]])
  except Exception:_l,_o="no_change",None
  open(_od+"/"+_f[:-3]+".out","w").write(json.dumps({"label":_l,"onset_time":_o}))
