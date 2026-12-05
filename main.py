import json,os
from math import log
from statistics import median as md
def cl(t,v):
 m=md(v)*.4;w=[u for u in zip(t,v)if u[1]>m]
 if 15<=len(w)<len(v):t,v=map(list,zip(*w))
 n=len(t)
 if n<15 or t[-1]-t[0]<14:return"insufficient_data",None
 L=list(map(log,v));s=[md(L[max(0,i-1):i+2])for i in range(n)]
 b=md([md(L[max(0,i-2):i+3])for i in range(12)]);d=md(s[-8:])-b;p=max(s)-b
 if p>.3 and p-d>.3 and d<.5*p:
  j=next(i for i in range(n)if s[i]>b+.3*p)
  return("spike_recovery",(t[j-1]+t[j])/2)if 5<=j<n else("no_change",None)
 if d<.15:return"no_change",None
 j=0
 for i in range(n):
  if s[i]<=b+.3*d:j=i+1
 while 0<j<n and s[j-1]>b+.03 and s[j-1]<=s[j]+.02:j-=1
 if j>=n:return"no_change",None
 if n-j<=5 and t[-1]-t[j]<7:return"insufficient_data",None
 on=(t[j-1]+t[j])/2 if j else t[0];z=sum(b+.15*d<x<b+.85*d for x in s[j:]);q=max(1,(n-j)//4);y=md(s[j:j+q])
 if z>3 and md(s[n-q:])-y>.13:
  e=b+.7*d;k=next((i for i in range(j,n)if s[i]>e),n-1);a=t[j+q//2];c=(t[k-1]+t[k])/2
  p1=a-(y-b)*(c-a)/(e-y or 1e-9);p2=t[j]-(s[j]-b)*(t[k]-t[j])/(e-s[j] or 1e-9)
  if abs(p1-p2)<=5 and t[j]-p1<=.5*(t[-1]-t[j]):on=max(t[0],p1)
  return"sustained_rise",on
 return"step_stable",on
a=os.getenv("MAKEFUN_INPUT_DIR","/input");o=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(o,511,1)
for f in os.listdir(a):
 if f[-3:]==".in":
  d=json.load(open(a+"/"+f))
  try:l,on=cl(list(map(float,d["timestamps"])),list(map(float,d["values"])))
  except:l,on="no_change",None
  open(o+"/"+f[:-3]+".out","w").write(json.dumps({"label":l,"onset_time":on}))
