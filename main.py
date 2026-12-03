import json,os
from math import log,exp
I="insufficient_data"
N="no_change"

def q(x,p=.5):
    s=sorted(x)
    i=(len(s)-1)*p; a=int(i); b=min(a+1,len(s)-1)
    return s[a]+(s[b]-s[a])*(i-a)

def f(v):
    n=len(v)
    if n<8: return
    y=sorted(map(log,v)); bg=bk=0
    for k in range(1,int(.85*n)+1):
        g=y[k]-y[k-1]
        if g<=.9 or y[k-1]-y[0]>log(12): continue
        if g>bg: bg=g; bk=k
    if not bk: return
    z=exp((y[bk-1]+y[bk])/2.)
    e=max(3,n//5); lf=hf=ll=hl=0
    for i in range(n):
        h=v[i]>z
        if i<e: hf+=h; lf+=1-h
        if i>=n-e: hl+=h; ll+=1-h
    return None if min(lf,hf,ll,hl)>=2 else z

def r(y):
    n=len(y)
    if n<24: return 0
    a,b=q(y,.25),q(y,.75)
    if b-a<1e-9: return 0
    c=[0 if abs(v-a)<=abs(v-b) else 1 for v in y]; d=[a,b]
    for _ in range(12):
        g=[[a for a,z in zip(y,c) if z==k] for k in (0,1)]
        if not g[0] or not g[1]: return 0
        d=[sum(x)/len(x) for x in g]; e=[0 if abs(v-d[0])<=abs(v-d[1]) else 1 for v in y]
        if e==c: break
        c=e
    s=abs(d[1]-d[0])
    if s<.25: return 0
    e=max(3,n//5)
    for k in (0,1):
        g=[[i,a] for i,a in enumerate(y) if c[i]==k]
        if q([abs(a-d[k]) for _,a in g])*1.4826>.5*s: return 0
        p=[a for i,a in g if i<e]; l=[a for i,a in g if i>=n-e]
        if len(p)<2 or len(l)<2: return 0
        if abs(sum(p)/len(p)-sum(l)/len(l))>.2: return 0
    return 1

def c(t,v,a,b):
    y=[log(v[i]) for i in b]; n=len(y)
    if n<15: return 0
    u=max(10,n-8); z=q(y[:u]); k=0
    while k<n and y[n-1-k]>z+.6: k+=1
    if k<2 or k>5: return 0
    p=y[:n-k]
    if len(p)<12: return 0
    d=max(4,len(p)//3)
    if abs(q(p[-d:])-q(p[:d]))>.3: return 0
    if max(p)>z+.8: return 0
    if y[-1]<y[n-k]-.3: return 0
    w=[log(v[i]) for i in a]; s=max(10,len(w)-8); z=q(w[:s]); h=0
    while h<len(w) and w[len(w)-1-h]>z+.6: h+=1
    if h<2: return 0
    e=[t[i] for i in a]
    return (e[-1]-(e[len(e)-h-1]+e[len(e)-h])/2.)<7.

def g(v,a):
    o=[]
    for i,x in enumerate(a):
        w=v[x]
        x1,y1,k=(v[a[1]],v[a[2]],4.) if i==0 else (v[a[-2]],v[a[-3]],4.) if i==len(a)-1 else (v[a[i-1]],v[a[i+1]],3.5)
        if (w>k*max(x1,y1) or w*k<min(x1,y1)) and max(x1,y1)<2.5*min(x1,y1): continue
        o.append(x)
    return o if len(o)>=3 else a

def b(s):
    n=len(s)
    if n<13: return
    z=sum(s); p=0.; j=None; v=-1.
    for k in range(1,n):
        p+=s[k-1]
        if k<6 or k>n-6: continue
        rr=z-p; sc=p*p/k+rr*rr/(n-k)
        if sc>v: v=sc; j=k
    return j

def p(x,y):
    n=len(x)
    if n<2: return 0.
    a=sum(x)/n; b=sum(y)/n; d=sum((z-a)**2 for z in x)
    return sum((z-a)*(w-b) for z,w in zip(x,y))/d if d>0 else 0.

def d(t,s,u,w):
    n=len(s); e=max(5,n//5); el=s[:e]; md=q(el)
    sd=q([abs(v-md) for v in el])*1.4826
    z=None; nth=u+2.*sd; ps=max(8,n//20)
    for k in range(2,n-ps):
        if all(s[k+j]>=nth for j in range(ps)): z=(t[k-1]+t[k])/2.; break
    bth=u+.12*w; j=None; bp=max(3,n//20)
    for k in range(2,n-bp):
        if all(s[k+j]>=bth for j in range(bp)): j=k; break
    if j is None: return z if z else t[0]
    fall=z if z else (t[j-1]+t[j])/2.
    gp=[t[k]-t[k-1] for k in range(1,e)]; dt=q(gp) if gp else 1.
    if dt<=0: dt=1.
    b=min(n,j+max(25,int(8./dt))); x=t[j:b]; y=s[j:b]; m=len(x)
    if m<4: return fall
    mx=sum(x)/m; my=sum(y)/m
    sl=p(x,y)
    if sl<=0: return fall
    ex=mx+(u-my)/sl; k=min(range(n),key=lambda i:abs(t[i]-ex))
    if s[k]>u+2.5*sd or (z and z-ex<=3.): return fall
    x2=t[b:b+(b-j)]; y2=s[b:b+(b-j)]
    s2=p(x2,y2)
    if len(x2)>=4 and s2<.7*sl:
        bd=u+3.*sd; h=j-1
        while h>0 and s[h]>bd: h-=1
        ex=max(ex,t[h])
    return ex

def h(y):
    n=len(y)
    if n<14: return n
    u=q(y[:max(6,n//5)])
    k=min(8,max(4,n//3))
    seg=y[-k:]
    pk=seg.index(max(seg))
    if pk==len(seg)-1: return n
    aft=seg[pk:]
    if len(aft)<3 or len(aft)>6: return n
    dec=sum(aft[i]<aft[i-1]-.04 for i in range(1,len(aft)))
    if dec<len(aft)-2: return n
    if seg[pk]<u+.35 or aft[-1]>u+.30: return n
    return n-len(aft)

def k(y,l,n):
    L=len(y)
    for i in range(max(1,L-n)):
        if min(y[i:i+n])>=l: return i
    return

def m(t,y,u,w,i):
    L=len(y); el=y[:max(5,L//6)]; md=q(el)
    sd=q([abs(v-md) for v in el])*1.4826
    bd=u+max(1.5*sd,.05*w)
    while i>0 and y[i]>bd: i-=1
    nx=t[i+1] if i+1<L else t[i]
    return t[i]+.10*(nx-t[i])

def n(t,y,u,w,i):
    a=k(y,u+.20*w,5); b=k(y,u+.80*w,3)
    if None not in (a,b) and b-a>=5: return m(t,y,u,w,a)
    gp=t[i]-t[i-1]; md=q([t[j]-t[j-1] for j in range(1,len(t))])
    if md<=0: md=1.
    if gp>5.*md: return t[i-1]+.10*gp
    return (t[i-1]+t[i])/2.

def w(t,v):
    z=f(v); a=[i for i,x in enumerate(v) if z is None or x>z]
    if len(a)<15 or t[a[-1]]-t[a[0]]<14.: return I,None
    cl=g(v,a); e=h([log(v[i]) for i in cl])
    if 0<e<len(cl): cl=cl[:e]
    tc=[t[i] for i in cl]; y=[log(v[i]) for i in cl]; m=len(tc)
    if m<8: return I,None
    t0,sp=tc[0],tc[-1]-tc[0]
    if sp<=0: return I,None
    pv=.7 if q(y,.75)-q(y,.25)>log(2.2) else .5
    rr=4 if m>=9 else (m-1)//2
    sg=[q(y[max(0,i-rr):i+rr+1],pv) for i in range(m)]
    el=[z for z,a in zip(y,tc) if a<=t0+.2*sp] or [y[0]]
    lt=[z for z,a in zip(y,tc) if a>=t0+.8*sp] or [y[-1]]
    base=q(el,pv); fin=q(lt,pv); dl=fin-base
    if r(y): return N,None
    if c(t,v,a,cl): return I,None
    pk=max([z for z,a in zip(y,tc) if t0+.15*sp<a<t0+.85*sp] or y); pr=pk-base
    ev=[a for a,z in zip(tc,y) if z>=base+.5*pr]
    sk=(pr>=.5 and dl>0. and dl<.55*pr and fin<pk-.25 and (fin-base)<.42*pr and len(ev)>=3 and ev[-1]-ev[0]>=2.)
    j=b(sg); mid=(tc[j-1]+tc[j])/2. if j else (t0+tc[-1])/2.
    if sk:
        la="spike_recovery"; on=mid
    elif dl<.10: return N,None
    else:
        tl=[(a,z) for a,z in zip(tc,sg) if a>=t0+.75*sp]
        sl=p([a for a,_ in tl],[z for _,z in tl]) if len(tl)>=4 else 0.
        ls=[q(s) for k in range(8) for s in [[a for a,z in zip(sg,tc) if t0+k*sp/8<=z<t0+(k+1)*sp/8]] if len(s)>1]
        df=[z-x for x,z in zip(ls,ls[1:])]; big=max(df) if df else dl
        if (dl>=.25 and big<.65*dl and sum(x>0 for x in df)>=2) or sl>.012:
            la="sustained_rise"; on=d(tc,sg,base,dl)
        else:
            la="step_stable"
            on=n(tc,y,base,dl,j) if j else mid
    pre=[t[i] for i in a if t[i]<on]; post=[t[i] for i in a if t[i]>=on]
    if len(pre)<6 or len(post)<7 or pre[-1]-pre[0]<10. or post[-1]-post[0]<14.: return I,None
    return la,on

def M():
    i=os.environ.get("MAKEFUN_INPUT_DIR","/input"); o=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
    os.makedirs(o,exist_ok=True)
    for fn in sorted(os.listdir(i)):
        if fn[-3:]!=".in": continue
        with open(i+"/"+fn) as fd: dd=json.loads(fd.readline())
        la,on=w(dd["timestamps"],dd["values"])
        with open(o+"/"+fn[:-3]+".out","w") as fd: fd.write('{"label":"'+la+'","onset_time":'+json.dumps(on)+'}\n')

if __name__=="__main__": M()
