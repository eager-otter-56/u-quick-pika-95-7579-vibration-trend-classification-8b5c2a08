import json,os
from math import log
def md(a):
 s=sorted(a);n=len(s)
 return s[n//2]if n%2 else(s[n//2-1]+s[n//2])/2
def cl(t,v):
 m=md(v);k=[i for i,x in enumerate(v)if x>0.4*m]
 if 15<=len(k)<len(v):t,v=[t[i]for i in k],[v[i]for i in k]
 n=len(t)
 if n<15 or t[-1]-t[0]<14:return"insufficient_data",None
 L=[log(x)for x in v];s=[md(L[max(0,i-1):i+2])for i in range(n)]
 b=md([md(L[max(0,i-2):i+3])for i in range(12)]);d=md(s[-8:])-b;pk=max(s)-b
 if pk>0.3 and pk-d>0.3 and d<0.5*pk:
  j=next(i for i in range(n)if s[i]>b+0.3*pk)
  return("spike_recovery",(t[j-1]+t[j])/2)if 5<=j<n else("no_change",None)
 if d<0.15:return"no_change",None
 j=0
 for i in range(n):
  if s[i]<=b+0.3*d:j=i+1
 while 0<j<n and s[j-1]>b+0.03 and s[j-1]<=s[j]+0.02:j-=1
 if j>=n:return"no_change",None
 if n-j<=5 and t[-1]-t[j]<7:return"insufficient_data",None
 bd=sum(1 for x in s[j:]if b+0.15*d<x<b+0.85*d)
 q=max(1,(n-j)//4);qr=md(s[n-q:])-md(s[j:j+q])
 on=(t[j-1]+t[j])/2 if j>0 else t[0]
 return("sustained_rise"if bd>=4 and qr>0.13 else"step_stable"),on
def main():
 a=os.environ.get("MAKEFUN_INPUT_DIR","/input");o=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(o,exist_ok=True)
 for f in os.listdir(a):
  if f[-3:]==".in":
   d=json.loads(open(a+"/"+f).readline())
   try:l,on=cl([float(x)for x in d["timestamps"]],[float(x)for x in d["values"]])
   except Exception:l,on="no_change",None
   open(o+"/"+f[:-3]+".out","w").write(json.dumps({"label":l,"onset_time":on})+"\n")
if __name__=="__main__":main()
