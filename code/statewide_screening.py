"""Per-district screening on statewide crash records under matched, relocated and filtered records."""
import os, sys, time, hashlib, numpy as np, pandas as pd, xgboost as xgb
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import screen_models as sm
CONT=["ADT_CUR","TRK_AADT_PCT","NUM_LANES","LANE_WIDTH","S_WID_O","SPD_MAX"]; CAT=["F_SYSTEM","RU","MED_TYPE"]
def chains(d):
    d=d.copy(); d["lo"]=(1000*d.FRM_DFO).round().astype(int); d["hi"]=(1000*d.TO_DFO).round().astype(int)
    d=d.sort_values(["DI","HWY","lo"],kind="stable"); k=d.groupby(["DI","HWY"],sort=False)
    d["chain"]=(d.lo-k.hi.shift()).ne(0).cumsum(); return d
def grid(d,o,vkey,vxy,w0=100):
    """Intervals of w0 at origin o (thousandths of a mile), clipped at gaps; vkey = chain*1000+measure per vertex."""
    s=(d.lo.values-o)//w0; e=-((-(d.hi.values-o))//w0); n=e-s; i=np.repeat(np.arange(len(d)),n); k=np.repeat(s,n)+np.arange(n.sum())-np.repeat(np.r_[0,n.cumsum()[:-1]],n)
    k=k*w0+o; l=np.maximum(k,d.lo.values[i]); h=np.minimum(k+w0,d.hi.values[i]); w=h-l; u=d.chain.values[i].astype(np.int64)*10000000+k
    p=pd.DataFrame(dict(uid=u,l=l,h=h,w=w,i=i)); g=p.groupby("uid"); a=g.agg(lo=("l","min"),hi=("h","max"),length=("w","sum")); assert (a.hi-a.lo==a.length).all()
    j=np.searchsorted(a.index.values,u); a["length"]=a.length/1000
    for c in CONT: v=d[c].values[i].astype(float); a[c]=np.bincount(j,v*w,len(a))/np.bincount(j,w,len(a))
    for c in CAT+["DI","HWY"]:
        q=pd.DataFrame(dict(u=u,v=d[c].values[i],w=w)).groupby(["u","v"],sort=True).w.sum().reset_index()
        a[c]=q.sort_values("w",kind="stable").drop_duplicates("u",keep="last").set_index("u").v
    ch=(a.index.values+w0)//10000000; t=np.linspace(a.lo.values,a.hi.values,5).T/1000; key=ch[:,None]*1000.+t
    X=np.interp(key,vkey,vxy[:,0]); Y=np.interp(key,vkey,vxy[:,1]); th=np.unwrap(np.arctan2(np.diff(Y,axis=1),np.diff(X,axis=1)),axis=1)
    a["bend"]=np.minimum(180,np.degrees(np.abs(np.diff(th,axis=1)).sum(1))*.1/a.length); z=a.index.values.astype(np.uint64)
    z=(z^(z>>np.uint64(30)))*np.uint64(0xbf58476d1ce4e5b9); z=(z^(z>>np.uint64(27)))*np.uint64(0x94d049bb133111eb); a["tie"]=(z^(z>>np.uint64(31)))>>np.uint64(1); a["chain"]=ch
    return a
def assign(d,o,row_chain,m,di,hwy,look,w0=100):
    """Segment id for mileage m on the crash's own district-route; -1 where the route has no such mileage."""
    k=np.floor(m*1000+1e-6); r=np.full(len(m),-1,np.int64)
    for key,ix in pd.DataFrame(dict(a=di,b=hwy)).groupby(["a","b"]).indices.items():
        if key not in look: continue
        lo,hi,ch=look[key]; j=np.searchsorted(lo,k[ix],"right")-1; ok=(j>=0)&(k[ix]<hi[np.maximum(j,0)]); q=ix[ok]
        r[q]=ch[j[ok]]*10000000+((k[q].astype(np.int64)-o)//w0)*w0+o
    return r
VAR=["Matched"]+[f"{t} {y}" for t in ("Relocated","Filtered") for y in (2018,2020,2021)]+["Random 2020"]
def run_district(D,a,c,o,pars=None,models=None):
    """a: segments of one district; c: its eligible crashes with uid columns. Returns rows of captured crashes by highway."""
    L=a.length.values; x=sm.features(a); x["log_AADT"]=np.log(np.maximum(a.ADT_CUR,1)/10000); x=x.loc[:,x.std()>1e-9]
    cnt=lambda u,m:pd.Series(u[m&(u>=0)]).value_counts().reindex(a.index,fill_value=0).values.astype(float)
    B=c.base.values; yr=c.year.values; S={y:cnt(B,yr==y) for y in range(2021,2026)}
    if pars is None:
        pars={}
        for T in (2023,2024,2025):
            v=T-1; n=v-2021; y=sum(S[k] for k in range(2021,v)); pars[T]=min((sm.deviance(S[v],np.maximum(sm.boost(x,y,n*L,(p,q)).predict(xgb.DMatrix(x))*L,1e-12)).mean(),p,q) for p in (2,3,4) for q in (40,80,160))[1:]
    out=[]; keep=np.ones(len(a),bool); ih=a.HWY.astype(str).str.startswith("IH").values
    for T in (2023,2024,2025):
        for k in VAR:
            y=cnt(c[k].values,yr<T); pr,al,ok=sm.fit(a,x,y,T-2021,pars[T])
            for m in pr:
                s=sm.pick(a,pr[m].values,keep); g=pd.Series(S[T]*s).groupby(a.HWY.values).sum(); g=g[g>0]
                out.append((D,o,T,k,m,(S[T]*s).sum(),S[T].sum(),L[s].sum(),L.sum(),L[s&ih].sum(),y.sum(),al,ok,";".join(f"{h}:{int(v)}" for h,v in g.items())))
    return out,pars
COL="district origin test_year records model captured events miles net_miles ih_miles train alpha ok by_hwy".split()
