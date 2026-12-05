import json,math,os
from bisect import bisect_left,insort
NC=("no_change",None);ID=("insufficient_data",None)
def q(x,p):
 s=sorted(x);n=len(s)
 if not n:return 0
 z=p*(n-1);l=int(z)
 return s[l]+(s[min(l+1,n-1)]-s[l])*(z-l)
def m(x):return q(x,.5)
def r(v,w=5):
 n=len(v);h=w//2
 if w!=5:return[m(v[max(0,i-h):min(n,i+h+1)])for i in range(n)]
 o=[0]*n;o[0]=m(v[:3]);o[1]=m(v[:4]);win=sorted(v[:5]);o[2]=win[2]
 for i in range(3,n-2):
  del win[bisect_left(win,v[i-3])];insort(win,v[i+2]);o[i]=win[2]
 o[n-2]=m(v[n-4:]);o[n-1]=m(v[n-3:]);return o
def a(ts,vs):
 n=len(vs);sv=sorted(vs);zp=list(zip(ts,vs));bk=None;bg=.35
 for k in range(1,int(.9*n)+1):
  lo,hi=sv[k-1],sv[k]
  if lo<=0:continue
  g=math.log(hi/lo)
  if g<=bg or sv[0]<=0 or math.log(lo/sv[0])>1.5:continue
  u=n-k;p=.5*(u-1);l=int(p)
  if lo<.5*(sv[k+l]+(sv[k+min(l+1,u-1)]-sv[k+l])*(p-l)):bg,bk=g,k
 if bk is None or n-bk<.35*n:return zp
 thr=sv[bk-1];fh=next((i for i,v in enumerate(vs)if v>thr),n)
 if all(v>thr for v in vs[fh:]):return zp
 return[(t,v)for t,v in zp if v>thr]
def s3(a):
 (a1,b1,c1,d1),(a2,b2,c2,d2),(a3,b3,c3,d3)=a
 def d(x1,y1,z1,x2,y2,z2,x3,y3,z3):return x1*(y2*z3-y3*z2)-y1*(x2*z3-x3*z2)+z1*(x2*y3-x3*y2)
 e=d(a1,b1,c1,a2,b2,c2,a3,b3,c3)
 if abs(e)<1e-12:return
 return[d(d1,b1,c1,d2,b2,c2,d3,b3,c3)/e,d(a1,d1,c1,a2,d2,c2,a3,d3,c3)/e,d(a1,b1,d1,a2,b2,d2,a3,b3,d3)/e]
def sc(tt,tv):
 def e(v,c):return 1.2533*q([abs(x-c)for x in v],.5)/math.sqrt(len(v))
 m_=len(tt);t0,t1=tt[0],tt[-1];best=(-1,0,0)
 for j in range(6,m_-6):
  if tt[j-1]-t0<10 or t1-tt[j]<14:continue
  pre=tv[:j];pm=m(pre)
  if pm<=0:continue
  post=tv[j:];pmed=m(post);win=tv[j:j+10];wq=q(win,.7)
  cp=pmed>=1.2*pm;cw=wq>=1.32*pm
  if not(cp or cw):continue
  sp=e(pre,pm);score=-1
  if cp:score=max(score,(pmed-pm)/(sp+e(post,pmed)+1e-12))
  if cw:score=max(score,(wq-pm)/(sp+e(win,m(win))+1e-12))
  if score>best[0]:best=(score,j,pm)
 return best if best[0]>-1 else None
def lp(at,sm,jf,bl,tg):
 n=len(at);lo=jf;hb=1.05*bl;tb=1.35*bl
 while lo>0 and m(sm[max(0,lo-4):lo])>hb:lo-=1
 hi=next((i for i in range(lo,n-1)if m(sm[i:i+3])>=.9*tg),n-1)
 if at[hi]-at[lo]<4:return
 for i in range(max(lo,1),hi+1):
  pv=m(sm[max(lo,i-3):i])
  if 0<pv<=tb and sm[i]>=1.35*pv and m(sm[i:i+3])>=.75*tg:return
 return lo,hi
def lr(at,sm,jf,lv,bl,tg):
 z=lp(at,sm,jf,bl,tg)
 if z is None:return
 lo,hi=z
 thr=1.05*bl if lv<=1.15*bl else 1.1*lv
 pts=[(at[i],sm[i])for i in range(lo,hi+1)if sm[i]>=thr]
 np_=len(pts)
 if np_<6:return
 gp=sorted(pts[k+1][0]-pts[k][0]for k in range(np_-1))
 if gp[len(gp)//2]>4.5:return
 x0=pts[0][0];ue=pts[-1][0]-x0;py=pts[-1][1];s=[0]*5;ty=[0]*3
 for tt_,y in pts:
  u=tt_-x0;p=1;w=1/(1+2*u/ue)
  for k in range(5):
   s[k]+=w*p
   if k<3:ty[k]+=w*p*y
   p*=u
 cf=s3([[s[0],s[1],s[2],ty[0]],[s[1],s[2],s[3],ty[1]],[s[2],s[3],s[4],ty[2]]])
 if cf is None:return
 a,b,c=cf
 if abs(a+b*ue+c*ue*ue-py)>.3*py:return
 if abs(c)<1e-12:rt=[(bl-a)/b]if b>0 else[]
 else:
  d=b*b-4*c*(a-bl)
  if d<0:rt=[]
  else:
   sq=math.sqrt(d);rt=[(-b-sq)/(2*c),(-b+sq)/(2*c)]
 cd=[x for x in rt if-2.5*ue<=x<=.15*ue and b+2*c*x>0]
 if not cd:
  su=sum(tt_-x0 for tt_,_ in pts);sy=sum(y for _,y in pts)
  suu=sum((tt_-x0)**2 for tt_,_ in pts);suy=sum((tt_-x0)*y for tt_,y in pts)
  den=np_*suu-su*su
  if den<=0:return
  b=(np_*suy-su*sy)/den;a=(sy-b*su)/np_
  if b<=0 or abs(a+b*ue-py)>.3*py:return
  cd=[(bl-a)/b]
  if not(-2.5*ue<=cd[0]<=.15*ue):return
 return x0+max(cd)
def sv(A,b):
 k=len(b);M=[row[:]+[b[i]]for i,row in enumerate(A)]
 for c in range(k):
  p=max(range(c,k),key=lambda x:abs(M[x][c]))
  if abs(M[p][c])<1e-12:return
  M[c],M[p]=M[p],M[c]
  for x in range(k):
   if x!=c:
    f=M[x][c]/M[c][c]
    for cc in range(c,k+1):M[x][cc]-=f*M[c][cc]
 return[M[i][k]/M[i][i]for i in range(k)]
def mr(at,sm,jf,lv,bl,tg,otb,oa=None):
 z=lp(at,sm,jf,bl,tg)
 if z is None:return
 lo,hi=z;n=len(at);i0=max(0,lo-10);idx=list(range(i0,n))
 if len(idx)>220:
  st=(len(idx)-1)/219;idx=sorted({i0+min(len(idx)-1,int(round(k*st)))for k in range(220)})
 ts_=[at[i]for i in idx];ys=[sm[i]for i in idx]
 if len(ts_)<12:return
 te=at[-1];ol=max(at[i0],otb-50);oh=otb+12
 if oh-ol<1:return
 def fit(o,f):
  P=te-o
  if P<7:return
  xs=[(tt_-o)/P for tt_ in ts_]
  R=[[1,min(max(x,0),.5),max(x-.5,0)]for x in xs]if f==4 else[[1,(math.sqrt(x)if f==0 else x if f==1 else x*math.sqrt(x)if f==2 else x*x)if x>0 else 0]for x in xs]
  k=len(R[0]);w=[1]*len(ts_);cf=None;res=None
  for _ in range(2):
   A=[[0]*k for _ in range(k)];b=[0]*k
   for rw,y,wi in zip(R,ys,w):
    for i in range(k):
     u=wi*rw[i];b[i]+=u*y
     for j in range(i,k):A[i][j]+=u*rw[j]
   for i in range(k):
    for j in range(i):A[i][j]=A[j][i]
   cf=sv(A,b)
   if cf is None:return
   res=[]
   for rw,y in zip(R,ys):
    e=y
    for c,av_ in zip(cf,rw):e-=c*av_
    res.append(e)
   s=m([abs(x)for x in res])or 1e-9
   w=[1/(1+abs(x)/(3*s))for x in res]
  return sum(abs(x)for x in res)/len(ys),cf
 def bs(o):
  r=None
  for f in range(5):
   x=fit(o,f)
   if x is not None and(r is None or x[0]<r):r=x[0]
  return r
 step=max(.5,(oh-ol)/44);best=None;o=ol
 while o<=oh+1e-9:
  for f in range(5):
   rr_=fit(o,f)
   if rr_ is not None and(best is None or rr_[0]<best[0]):best=(rr_[0],o,f,rr_[1])
  o+=step
 if best is None:return
 o0,f0=best[1],best[2]
 for d in(-3,-2,-1,1,2,3):
  o=o0+d*step/4
  if ol<=o<=oh:
   rr_=fit(o,f0)
   if rr_ is not None and rr_[0]<best[0]:best=(rr_[0],o,f0,rr_[1])
 s,o,f,cf=best;Bv=cf[0]
 if Bv<=0 or s>.12*tg:return
 if f<4:
  if cf[1]<=0 or Bv+cf[1]<1.15*Bv:return
 elif Bv+.5*cf[1]+.5*cf[2]<1.15*Bv or cf[1]+cf[2]<=0:return
 sa=bs(oa)if oa is not None and ol<=oa<=oh else None
 return o,s,sa,bs(otb)
def cf(at,ot):
 k=bisect_left(at,ot);n=len(at)
 return k>=6 and at[k-1]-at[0]>=10 and n-k>=7 and at[-1]-at[k]>=14
def cr(at,ot):
 n=len(at);best=None
 for k in range(6,n-6):
  if at[k-1]-at[0]<10 or at[-1]-at[k]<14:continue
  lt,ht=at[k-1],at[k];cand=min(max(ot,lt+1e-6),ht);dist=abs(cand-ot)
  if dist>25.0:continue
  key=(dist,-min(lt-at[0]-10,at[-1]-ht-14))
  if best is None or key<best[0]:best=(key,cand)
 return None if best is None else best[1]
def bk(at,av,pm,tg,i0,qq=.5):
 ht=max(1.15*pm,pm+.22*(tg-pm));lt=pm+.06*(tg-pm);n=len(at)
 fa=next((i for i in range(i0,n)if av[i]>=ht and(n-i<2 or m(av[i:i+5])>=.97*ht)),None)
 if fa is None:return at[i0]
 lb=next((k for k in range(fa-1,-1,-1)if av[k]<=lt),None)
 return at[fa]if lb is None else at[lb]+qq*(at[fa]-at[lb])
def tr(at,av,base):
 n=len(at);e=n-1;tb=1.35*base
 if av[e]<=tb:e-=1
 if e<0 or av[e]<=tb or at[-1]-at[e]>2:return
 cnt=dips=0;s=i=e
 while i>=0:
  if av[i]>tb:cnt+=1;s=i
  else:
   dips+=1
   if dips>1:break
  i-=1
 if cnt<2:return
 if cnt>=3 and av[e]<1.25*base and m(av[s+cnt//2:e+1])<.85*m(av[s:s+cnt//2]):return
 return cnt,s,e
def rc(at,av,sm,base,run):
 cnt,s,e=run
 if not(2<=cnt<=5)or at[-1]-at[s]>=7:return False
 rm=m(av[s:e+1])
 if rm<1.45*base or(cnt==2 and rm<1.55*base):return False
 if s>=7:
  sust=max(r(sm[:s],7))
  if sust>0 and rm<=1.15*sust:return False
 return True
def ot_(at,sm,lv,ot,s,e):
 run=0;u=1.3*lv
 for i,tt_ in enumerate(at):
  if tt_<ot or s<=i<=e:continue
  if sm[i]>=u:
   run+=1
   if run>=3:return False
  else:run=0
 return True
def rr(at,sm,ot):
 n=len(at);span=at[-1]-ot
 if span<=0:return 1
 i0=min(bisect_left(at,ot),n-1)
 mid=[sm[i]for i in range(i0,n)if.15*span<=at[i]-ot<.35*span]
 last=[sm[i]for i in range(i0,n)if at[i]-ot>=.75*span]
 if not mid:mid=sm[i0:i0+max(1,(n-i0)//4)]
 if not last:last=sm[n-max(3,(n-i0)//4):]
 mm=m(mid)
 return m(last)/mm if mm>0 else 1
def cl(ts,vs):
 ac=a(ts,vs);n=len(ac)
 if n<15:return ID
 at,av=zip(*ac)
 if at[-1]-at[0]<14:return ID
 sm=r(av);base=q(sm,.25)
 if base<=0:return ID
 def clamp(ot):return min(max(ot,ts[0]),ts[-1])
 def lab(ot):return"sustained_rise"if rr(at,sm,ot)>=1.18 else"step_stable"
 if n<=260:tt,tv=at,sm
 else:
  st=(n-1)/259;idx=sorted({min(n-1,int(round(i*st)))for i in range(260)})
  tt=[at[i]for i in idx];tv=[sm[i]for i in idx]
 best=sc(tt,tv)
 if best is not None:
  j=best[1];jf=min(bisect_left(at,tt[j]),n-1);ps=sm[:jf]
  pm=q(ps,.5);lv=q(ps,.6)or pm;bl=q(ps,.3)or pm
  if pm>0:
   post=sm[jf:];en=max(3,len(post)//4);pe=post[-en:]
   em=m(pe);el=q(pe,.25)
   peak=max(post);pk=jf+post.index(peak)
   run=tr(at,av,lv);tc=run is not None and rc(at,av,sm,lv,run)
   if peak>=1.35*em and pk<n-en:
    lo=pk;u=1.15*pm
    while lo>0 and sm[lo-1]>u:lo-=1
    hi=pk
    while hi+1<n and sm[hi+1]>u:hi+=1
    rm=m(sm[lo:hi+1])
    sp=(peak>=1.55*pm and el<=1.35*pm and rm>=1.3*pm)or(peak>=1.45*pm and el<=1.15*pm and rm>=1.38*pm)or(peak>=1.35*pm and el<=1.1*pm and rm>=1.25*pm)
    if sp and hi-lo>=3 and at[hi]-at[lo]>=.4:
     ot=bk(at,av,pm,peak,lo);clo=cf(at,at[lo])
     if tc and ot_(at,sm,lv,ot,run[1],run[2]):return ID
     if not(cf(at,ot)or clo):
      rs=cr(at,ot)
      if rs is not None:ot=rs
     if cf(at,ot)or clo:return"spike_recovery",clamp(ot)
     return ID if tc else NC
   if em>=1.18*pm:
    jw=jf
    while jw>0:
     w=sm[max(0,jw-6):jw]
     if not w or m(w)<1.15*lv:break
     jw-=1
    ot=bk(at,av,pm,em,max(jw,0),.25);lrv=None
    if rr(at,sm,ot)>=1.1 or not cf(at,ot):
     lrv=lr(at,sm,jf,lv,bl,em);mrv=mr(at,sm,jf,lv,bl,em,ot,lrv)
     if mrv is not None:
      mo,msc,asc,osc=mrv
      if mo>ot:
       if mo-ot<=12 and osc is not None and msc<=.85*osc and cf(at,mo):lrv=mo
       else:lrv=None
      elif not(lrv is not None and asc is not None and mo<lrv-10 and msc>.85*asc):lrv=mo
    if lrv is not None and lrv>ot:ot=lrv
    elif lrv is not None and lrv<ot and ot-lrv<=45:
     lrv=max(lrv,at[0])
     if cf(at,lrv)or not cf(at,ot):ot=lrv
    if not cf(at,ot)and not tc and em>=1.3*pm:
     rs=cr(at,ot)
     if rs is not None:ot=rs
    if tc and ot_(at,sm,bl,ot,run[1],run[2]):return ID
    if not cf(at,ot):return ID if tc else NC
    return lab(ot),clamp(ot)
   return NC
 thr=1.15*base;i=0
 while i<n:
  if i+2<n and sm[i]>thr and sm[i+1]>thr and sm[i+2]>thr:
   j=i
   while j<n and sm[j]>thr:j+=1
   peak=max(sm[i:j]);em=m(sm[n-max(3,(n-j)//2):])if j<n else peak
   if peak>=1.5*base and em<=1.3*base and peak>=1.35*em and at[j-1]-at[i]>=1.5 and j-i>=4:
    ot=bk(at,av,base,peak,i)
    if cf(at,ot):return"spike_recovery",clamp(ot)
    i=j;continue
   if j>=n-3 and peak>=1.45*base:
    tail=av[i:j]
    if len(tail)>=2 and m(tail[-2:])<.85*peak:i=j;continue
    if n-i<7 or at[-1]-at[i]<14:return ID
    ot=bk(at,av,base,peak,i)
    if not cf(at,ot):return ID
    return lab(ot),clamp(ot)
   i=j
  else:i+=1
 run=tr(at,av,base)
 if run is not None and rc(at,av,sm,base,run):return ID
 return NC
def main():
 d=os.getenv("MAKEFUN_INPUT_DIR","/input");o=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(o,exist_ok=True)
 for name in os.listdir(d):
  if name.endswith(".in"):
   data=json.load(open(os.path.join(d,name)))
   try:label,onset=cl(data["timestamps"],data["values"])
   except:label,onset=ID
   with open(os.path.join(o,name[:-3]+".out"),"w")as f:f.write(json.dumps({"label":label,"onset_time":onset})+"\n")
if __name__=="__main__":main()
