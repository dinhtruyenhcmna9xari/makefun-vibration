import json,os
from math import log10
from statistics import median as M
V=os.environ
def F(t,v):
 x=[log10(u)for u in v];p=list(zip(t,x));s=sorted(x);n=len(s)
 if n>1:
  g,k=max((s[i+1]-s[i],i)for i in range(n-1))
  if g>.15:
   h=(s[k]+s[k+1])/2;a=[q for q in p if q[1]>h];b=[q for q in p if q[1]<=h]
   S=len(b)>14 and b[-1][0]<a[0][0] and b[-1][0]-b[0][0]>13 and len(a)>6 and a[-1][0]-a[0][0]>13
   X=len(a)<15 and len(b)>14 and b[-1][0]>a[0][0]
   if not S and not X:p=a
 t=[q[0]for q in p];x=[q[1]for q in p];n=len(x)
 def O(l,o=None):return{"label":l,"onset_time":o}
 if n<15 or t[-1]-t[0]<14:return O("insufficient_data")
 lm=[M(x[max(0,i-2):i+3])for i in range(n)]
 def W(j,B,d):
  while j>6 and lm[j-1]>B+max(.05,.08*d):j-=1
  return j
 def SP(j,B):
  q=x[j:];z=sorted(q)
  return M(q[len(q)-max(3,len(q)//3):])<B+.5*(M(z[len(z)-max(3,len(z)//4):])-B)
 D=E=J=K=0
 for j in range(6,n-1):
  if t[j-1]-t[0]<10 or n-j<7 or t[-1]-t[j]<14:continue
  d=M(x[j:])-M(x[:j]);e=M(x[j:j+8])-M(x[:j])
  if d>D:D,J=d,j
  if e>E:E,K=e,j
 if E>=.15:
  B=M(x[:K])
  if SP(K,B):
   j=W(K,B,E);return O("spike_recovery",(t[j-1]+t[j])/2)
 if D>=.06:
  B=M(x[:J]);j=W(J,B,D)
  if SP(j,B):return O("spike_recovery",(t[j-1]+t[j])/2)
  b0=M(x[:max(6,n//5)])
  for j2 in range(6,j-5):
   g=x[j2:j];h=len(g)//2
   if t[j2-1]-t[0]>=10 and t[j-1]-t[j2]>=14 and lm[j2]>b0+.06 and M(g)>b0+.15 and abs(M(g[h:])-M(g[:h]))<.05 and M(x[j:])>M(g)+.12:j=j2;break
  q=x[j:]
  return O("sustained_rise"if M(q[len(q)//2:])-M(q[:len(q)//2])>.1 else"step_stable",(t[j-1]+t[j])/2)
 b0=M(x[:max(6,n//5)]);m=0
 while m<n and x[n-1-m]>b0+.15:m+=1
 if 2<=m<=5 and t[-1]-(t[n-m-1]+t[n-m])/2<7:return O("insufficient_data")
 return O("no_change")
I=V.get("MAKEFUN_INPUT_DIR","/input");U=V.get("MAKEFUN_OUTPUT_DIR","/output")
for f in os.listdir(I):
 if f.endswith(".in"):
  d=json.load(open(I+"/"+f));json.dump(F(d["timestamps"],d["values"]),open(U+"/"+f[:-3]+".out","w"))
