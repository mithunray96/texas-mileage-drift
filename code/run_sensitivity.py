"""Loss from filtering on the 2020 inventory across tolerances, mileage budgets and segment lengths (empirical Bayes).
python run_sensitivity.py <input.pkl> <output.csv>"""
import os; os.environ["OMP_NUM_THREADS"]="1"
import sys, time, pickle, numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import statewide_screening as ss, screen_models as sm
TOL=(.01,.03,.05,.10); BUD=(.01,.05,.10); SEG=(100,250,500)
Z=pickle.load(open(sys.argv[1],"rb")); d,vkey,vxy,look,e=(Z[k] for k in ("d","vkey","vxy","look","e")); e=e.reset_index(drop=True); sh=e.s2020.fillna(0).abs().values; T0=time.time()
def job(a):
    w,o=a; A=ss.grid(d,o,vkey,vxy,w); B=ss.assign(d,o,None,e.m.values,e.DI.values,e.hwy.values,look,w); assert (B>=0).all(); assert np.isin(B,A.index.values).all(); rg=np.random.default_rng(5000+w*10+o//(w//10)); keepers={("Matched",0.):np.ones(len(e),bool)}
    for t in TOL:
        k=sh<=t; keepers[("Filtered",t)]=k; r=np.ones(len(e),bool)
        for _,i in e.groupby(["DI","year"]).indices.items(): r[rg.choice(i,int((~k[i]).sum()),replace=False)]=False
        keepers[("Random",t)]=r
    out=[]; ar=A.groupby("DI").indices; er=e.groupby("DI").indices
    for D in ar:
        a=A.iloc[ar[D]]; i=er[D]; L=a.length.values; x=sm.features(a); x=x.loc[:,x.std()>1e-9]; z=((x-x.mean())/x.std()).values; X=np.column_stack([np.ones(len(z)),z]); b_=np.searchsorted(a.index.values,B[i]); yr=e.year.values[i]; al1=np.ones(len(a),bool); h=a.HWY.values
        for T in (2023,2024,2025):
            n=T-2021; te=np.bincount(b_[yr==T],minlength=len(a))
            for (lab,t),k in keepers.items():
                y=np.bincount(b_[k[i]&(yr<T)],minlength=len(a)).astype(float); b,al,ok=sm.nb_fit(z,y,np.log(n*L)); mu=np.exp(X@b)*L; eb=mu*(1+al*y)/(1+al*n*mu)
                for q in BUD:
                    s=sm.pick(a,eb,al1,q); g=pd.Series(te[s]).groupby(h[s]).sum(); g=g[g>0]; out.append((w,o,D,T,lab,t,q,te[s].sum(),te.sum(),L[s].sum(),ok,";".join(f"{u}:{int(v)}" for u,v in g.items())))
    print(w,o,round(time.time()-T0),flush=True); return out
if __name__=="__main__":
    J=[(w,o) for w in SEG for o in range(0,w,w//10)]
    with Pool(2) as P: R=P.map(job,J,chunksize=1)
    pd.DataFrame([v for r in R for v in r],columns="segment origin district test_year records tolerance budget captured events miles ok by_hwy".split()).to_csv(sys.argv[2],index=False); print("done",round(time.time()-T0))
