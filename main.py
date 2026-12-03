import json,math,os

def q(xs,p):
    s=sorted(xs)
    if not s: return 0.0
    pos=(len(s)-1)*p; lo=int(pos); hi=min(lo+1,len(s)-1)
    return s[lo]+(s[hi]-s[lo])*(pos-lo)

def ft(vs,ts):
    n=len(vs)
    if n<8: return None
    ys=sorted(math.log(v) for v in vs); bg=bk=0.0
    for k in range(1,int(0.85*n)+1):
        g=ys[k]-ys[k-1]
        if g<=0.9 or ys[k-1]-ys[0]>math.log(12): continue
        if g>bg: bg=g; bk=k
    if not bk: return None
    thr=math.exp((ys[bk-1]+ys[bk])/2.0)
    e=max(3,n//5); lf=hf=ll=hl=0
    for i in range(n):
        hi=vs[i]>thr
        if i<e:
            if hi: hf+=1
            else: lf+=1
        if i>=n-e:
            if hi: hl+=1
            else: ll+=1
    return None if min(lf,hf,ll,hl)>=2 else thr

def rl(yc):
    n=len(yc)
    if n<24: return False
    c1,c2=q(yc,0.25),q(yc,0.75)
    if c2-c1<1e-9: return False
    a=[0 if abs(y-c1)<=abs(y-c2) else 1 for y in yc]; c=[c1,c2]
    for _ in range(12):
        g=[[yc[i] for i in range(n) if a[i]==k] for k in (0,1)]
        if not g[0] or not g[1]: return False
        c=[sum(x)/len(x) for x in g]; new=[0 if abs(y-c[0])<=abs(y-c[1]) else 1 for y in yc]
        if new==a: break
        a=new
    sep=abs(c[1]-c[0])
    if sep<0.25: return False
    for k in (0,1):
        grp=[yc[i] for i in range(n) if a[i]==k]
        if q([abs(y-c[k]) for y in grp],0.5)*1.4826>0.5*sep: return False
    e=max(3,n//5)
    for k in (0,1):
        ea=[yc[i] for i in range(n) if a[i]==k and i<e]; la=[yc[i] for i in range(n) if a[i]==k and i>=n-e]
        if len(ea)<2 or len(la)<2: return False
        if abs(sum(ea)/len(ea)-sum(la)/len(la))>0.2: return False
    return True

def rc(ts,vs,active,clean):
    yc=[math.log(vs[i]) for i in clean]; n=len(yc)
    if n<15: return False
    cut=max(10,n-8); base=q(yc[:cut],0.5); cnt=0
    while cnt<n and yc[n-1-cnt]>base+0.6: cnt+=1
    if cnt<2 or cnt>5: return False
    pre=yc[:n-cnt]
    if len(pre)<12: return False
    third=max(4,len(pre)//3)
    if abs(q(pre[-third:],0.5)-q(pre[:third],0.5))>0.3: return False
    if max(pre)>base+0.8: return False
    if yc[-1]<yc[n-cnt]-0.3: return False
    fv=[math.log(vs[i]) for i in active]; fcut=max(10,len(fv)-8); fbase=q(fv[:fcut],0.5); fc=0
    while fc<len(fv) and fv[len(fv)-1-fc]>fbase+0.6: fc+=1
    if fc<2: return False
    f=[ts[i] for i in active]
    return (f[-1]-(f[len(f)-fc-1]+f[len(f)-fc])/2.0)<7.0

def dg(vs,active):
    m=len(active)
    if m<5: return active
    out=[]
    for pos,idx in enumerate(active):
        x=vs[idx]
        if pos==0: a,b=vs[active[1]],vs[active[2]]; k=4.0
        elif pos==m-1: a,b=vs[active[-2]],vs[active[-3]]; k=4.0
        else: a,b=vs[active[pos-1]],vs[active[pos+1]]; k=3.5
        if (x>k*max(a,b) or x*k<min(a,b)) and max(a,b)<2.5*min(a,b): continue
        out.append(idx)
    return out if len(out)>=3 else active

def bs(sig,ms=6):
    n=len(sig)
    if n<2*ms+1: return None
    total=sum(sig); prefix=0.0; bj=None; bsc=-1.0
    for j in range(1,n):
        prefix+=sig[j-1]
        if j<ms or j>n-ms: continue
        right=total-prefix; sc=prefix*prefix/j+right*right/(n-j)
        if sc>bsc: bsc=sc; bj=j
    return bj

def do(ts,sig,base,amp):
    n=len(sig); e=max(5,n//5); el=sig[:e]; med=q(el,0.5)
    sd=q([abs(v-med) for v in el],0.5)*1.4826
    det=None; nth=base+2.0*sd; ps=max(8,n//20)
    for j in range(2,n-ps):
        if all(sig[j+k]>=nth for k in range(ps)): det=(ts[j-1]+ts[j])/2.0; break
    bth=base+0.12*amp; j12=None; bp=max(3,n//20)
    for j in range(2,n-bp):
        if all(sig[j+k]>=bth for k in range(bp)): j12=j; break
    if j12 is None: return det if det is not None else ts[0]
    gaps=[ts[i]-ts[i-1] for i in range(1,min(e,n))]; dt=q(gaps,0.5) if gaps else 1.0
    if dt<=0: dt=1.0
    b=min(n,j12+max(25,int(8.0/dt))); xs=ts[j12:b]; ys=sig[j12:b]; m=len(xs)
    if m>=4:
        mx=sum(xs)/m; my=sum(ys)/m; den=sum((x-mx)**2 for x in xs)
        if den>0:
            slope=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/den
            if slope>0:
                ex=mx+(base-my)/slope; jx=min(range(n),key=lambda i:abs(ts[i]-ex))
                if sig[jx]<=base+2.5*sd and (det is None or det-ex>3.0): return ex
    return det if det is not None else (ts[j12-1]+ts[j12])/2.0

def cf(ts,vs):
    thr=ft(vs,ts); active=[i for i,v in enumerate(vs) if thr is None or v>thr]
    if len(active)<15 or ts[active[-1]]-ts[active[0]]<14.0: return "insufficient_data",None
    clean=dg(vs,active); tc=[ts[i] for i in clean]; yc=[math.log(vs[i]) for i in clean]; m=len(tc)
    if m<8: return "insufficient_data",None
    t0,span=tc[0],tc[-1]-tc[0]
    if span<=0: return "insufficient_data",None
    p=0.7 if q(yc,0.75)-q(yc,0.25)>math.log(2.2) else 0.5
    w=9 if m>=9 else (m if m%2 else m-1); r=w//2
    sig=[q(yc[max(0,i-r):min(m,i+r+1)],p) for i in range(m)]
    early=[yc[i] for i in range(m) if tc[i]<=t0+0.2*span] or [yc[0]]
    late=[yc[i] for i in range(m) if tc[i]>=t0+0.8*span] or [yc[-1]]
    base=q(early,p); final=q(late,p); delta=final-base
    if rl(yc): return "no_change",None
    if rc(ts,vs,active,clean): return "insufficient_data",None
    peak=max([yc[i] for i in range(m) if t0+0.15*span<tc[i]<t0+0.85*span] or yc); prom=peak-base
    elev=[tc[i] for i in range(m) if yc[i]>=base+0.5*prom]
    spike=(prom>=0.5 and delta>0.0 and delta<0.55*prom and final<peak-0.25 and len(elev)>=3 and elev[-1]-elev[0]>=2.0)
    j=bs(sig); mid=(tc[j-1]+tc[j])/2.0 if j is not None else (t0+tc[-1])/2.0
    if spike:
        label="spike_recovery"; onset=mid
    elif delta<0.10: return "no_change",None
    else:
        tail=[(tc[i],sig[i]) for i in range(m) if tc[i]>=t0+0.75*span]; slope=0.0
        if len(tail)>=4:
            mx=sum(a for a,_ in tail)/len(tail); my=sum(b for _,b in tail)/len(tail); den=sum((a-mx)**2 for a,_ in tail)
            if den>0: slope=sum((a-mx)*(b-my) for a,b in tail)/den
        nb=8; levels=[]
        for b in range(nb):
            sel=[sig[i] for i in range(m) if t0+b*span/nb<=tc[i]<t0+(b+1)*span/nb]
            if len(sel)>=2: levels.append(q(sel,0.5))
        diffs=[b-a for a,b in zip(levels,levels[1:])]; biggest=max(diffs) if diffs else delta
        if (delta>=0.25 and biggest<0.65*delta and sum(d>0 for d in diffs)>=2) or slope>0.012:
            label="sustained_rise"; onset=do(tc,sig,base,delta)
        else:
            label="step_stable"; onset=mid
    pre=[ts[i] for i in active if ts[i]<onset]; post=[ts[i] for i in active if ts[i]>=onset]
    if len(pre)<6 or len(post)<7 or pre[-1]-pre[0]<10.0 or post[-1]-post[0]<14.0: return "insufficient_data",None
    return label,onset

def main():
    ind=os.environ.get("MAKEFUN_INPUT_DIR","/input"); outd=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
    os.makedirs(outd,exist_ok=True)
    for name in sorted(os.listdir(ind)):
        if not name.endswith(".in"): continue
        with open(os.path.join(ind,name)) as fh: data=json.loads(fh.readline())
        label,onset=cf(data["timestamps"],data["values"])
        with open(os.path.join(outd,name[:-3]+".out"),"w") as fh: fh.write(json.dumps({"label":label,"onset_time":onset},separators=(",", ":"))+"\n")

if __name__=="__main__": main()
