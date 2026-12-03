import json,os
from math import exp,log
def md(a):
 if not a:return 0.0
 s=sorted(a);n=len(s)
 return s[n//2] if n%2 else (s[n//2-1]+s[n//2])/2
def rm(a,h):
 return [md(a[max(0,i-h):i+h+1]) for i in range(len(a))]
def sf(t,v):
 cap=min(v)*2.5
 L=[x for x in v if x<=cap];R=[x for x in v if x>cap]
 if not R or not L or len(L)==len(v) or len(R)<max(6,0.15*len(v)) or md(R)<=2*max(L):return t,v
 k=[i for i,x in enumerate(v) if x>cap]
 return [t[i] for i in k],[v[i] for i in k]
def seg(t,s,thr,gb,lt=None):
 n=len(s);raw=[];i=0
 while i<n:
  if s[i]>thr:
   j=i;pk=i
   while j<n and s[j]>thr:
    if s[j]>s[pk]:pk=j
    if j+1<n and t[j+1]-t[j]>gb:j+=1;break
    j+=1
   raw.append([i,j,pk]);i=j
  else:i+=1
 out=[]
 for g in raw:
  if out:
   p=out[-1];gi=g[0]-p[1];gt=t[g[0]]-t[p[1]-1];gl=min(s[p[1]:g[0]]) if gi>0 else thr
   if gi<=4 and gt<=gb and (lt is None or gl>lt):
    p[1]=g[1]
    if s[g[2]]>s[p[2]]:p[2]=g[2]
    continue
  out.append(g)
 return out
def wb(s,b,j):
 st=0;fl=0
 while j>0 and st<60 and s[j-1]>b+log(1.03) and s[j-1]<=s[j]+0.02:
  if s[j-1]>=s[j]-0.005:
   fl+=1
   if fl>=3:break
  else:fl=0
  j-=1;st+=1
 return j
def ot(t,j):
 return t[0] if j<=0 else (t[j-1]+t[j])/2
def cl(ta,va):
 t,v=sf(ta,va);n=len(t)
 if n<15 or t[-1]-t[0]<14.0:return "insufficient_data",None
 lv=[log(x) for x in v];s=rm(lv,2);s3=rm(lv,1)
 p=max(6,min(15,n//5));b=md(s[:p]);tail=md(s[-max(5,min(12,n//4)):])
 er=exp(tail-b);pi=max(range(n),key=lambda i:s[i]);pr=exp(s[pi]-b)
 sg=1.4826*md([abs(lv[i]-s[i]) for i in range(n)])
 th=min(log(1.35),max(log(1.11),1.6*sg));hi=b+th
 gp=sorted(t[i+1]-t[i] for i in range(n-1));mg=gp[len(gp)//2] if gp else 0.0
 gb=max(14.0,10.0*mg);runs=seg(t,s3,hi,gb,b+0.4*th)
 rt=b+log(1.22);lb=-1
 for i in range(n):
  if lv[i]<=rt:lb=i
 ti=list(range(lb+1,n))
 if 0<len(ti)<=7 and lb>=5:
  el=[]
  for pos,i in enumerate(ti):
   lone=(pos==0 or lv[ti[pos-1]]<=rt) and (pos==len(ti)-1 or lv[ti[pos+1]]<=rt)
   if not lone:el.append(i)
  if 2<=len(el)<=5:
   fe=el[0];mp=(t[fe-1]+t[fe])/2 if fe>0 else t[fe]
   eh=sum(1 for i in range(fe-1) if lv[i]>rt)
   if t[-1]-mp<7.0 and eh<6:return "insufficient_data",None
 if runs and pr>=1.32:
  st,en,pk=max(runs,key=lambda r:s3[r[2]])
  if s3[pk]>=s3[pi]-0.05:
   ht=b+0.5*(s3[pk]-b);sg2=[i for i in range(st,en) if s3[i]>ht]
   if sg2:
    af=md(s[sg2[-1]+1:sg2[-1]+13]) if sg2[-1]+1<n else None
    if pr>=1.35*max(er,1.0) and af is not None and af<=ht and len(sg2)>=3 and t[sg2[-1]]-t[sg2[0]]>=1.5:
     gpb=t[sg2[0]]-t[sg2[0]-1] if sg2[0]>0 else 0.0
     dec=all(s3[sg2[k+1]]<=s3[sg2[k]]+0.03 for k in range(len(sg2)-1))
     if (sg2[0]<=4 or gpb>max(7.0,6*mg)) and dec:return "no_change",None
     j=wb(s3,b,sg2[0])
     if j>=4:return "spike_recovery",ot(t,j)
 if er>=1.16 and runs:
  st,en,pk=runs[-1]
  if en>=n-1:
   j=st;cl2=max(0.08,0.7*th);fc=b+0.35*(tail-b)
   if s3[st]<=fc:
    for m in range(st,min(en-1,st+12)):
     ah=md(s3[m+3:m+8]) if m+3<n else 0.0
     if (m==st or s3[m]<=s3[m-1]) and s3[m]<=s3[m+1] and ah-s3[m]>=cl2 and s3[m]<=fc:j=m+1
   j=wb(s3,b,j)
   if j>=4 and n-j>=4:
    post=s[j:];q=max(1,len(post)//4);ea=md(post[:q])
    q3=md(post[2*q:3*q]) if len(post)>=8 else md(post[len(post)//2:])
    la=md(post[-q:])
    isr=exp(la-ea)>=1.15 and exp(la-q3)>=1.03 and q3>=ea
    if not isr:
     dl=tail-b
     if dl>0:
      lob=b+0.15*dl;hib=b+0.85*dl
      band=[i for i in range(st,en) if lob<s3[i]<hib]
      jf=max([s3[i+1]-s3[i] for i in range(st,en-1)]+[0.0])/dl
      rch=1.0;top=b+0.9*dl
      for i2 in range(j,n):
       if s[i2]>=top:
        rch=(t[i2]-t[j])/(t[-1]-t[j]) if t[-1]>t[j] else 1.0
        break
      if len(band)>=3 and t[band[-1]]-t[band[0]]>=max(4.0,2.0*mg) and jf<0.55 and rch>=0.34 and exp(la-ea)>=1.15:isr=True
    if isr:
     on=ot(t,j)
     if s3[st]<=b+1.5*th and len(post)>=12:
      ce=len(post);top=b+0.9*(tail-b)
      for i2,val in enumerate(post):
       if val>=top:ce=i2+1;break
      fit=post[2:2+max(6,min(ce,len(post)//2))];tt=t[j+2:j+2+len(fit)]
      mt=sum(tt)/len(tt);my=sum(fit)/len(fit);dn=sum((a-mt)**2 for a in tt)
      if dn>0:
       sl=sum((a-mt)*(c-my) for a,c in zip(tt,fit))/dn
       if sl>1e-6:
        cr=mt+(b-my)/sl;low=max(t[0],t[j]-0.5*(t[-1]-t[j]));anc=my+sl*(t[j]-mt)
        if low<=cr<on and abs(anc-s[j])<=0.1:on=cr
     return "sustained_rise",on
    return "step_stable",ot(t,j)
 return "no_change",None
def main():
 idr=os.environ.get("MAKEFUN_INPUT_DIR","/input");odr=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(odr,exist_ok=True)
 for nm in sorted(f for f in os.listdir(idr) if f.endswith(".in")):
  with open(os.path.join(idr,nm),encoding="utf-8") as fh:d=json.loads(fh.readline())
  t=[float(x) for x in d["timestamps"]];v=[float(x) for x in d["values"]]
  try:lab,on=cl(t,v)
  except Exception:lab,on="no_change",None
  op=os.path.join(odr,nm[:-3]+".out")
  with open(op,"w",encoding="utf-8") as fh:fh.write(json.dumps({"label":lab,"onset_time":on})+"\n")
  try:os.chmod(op,0o644)
  except OSError:pass
if __name__=="__main__":main()
