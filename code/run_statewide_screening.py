"""python run_statewide_screening.py <input.pkl> <output.csv> : every district, ten grid origins, two processes."""
import os; os.environ["OMP_NUM_THREADS"]="1"
import sys, pickle, time, numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import statewide_screening as ss
Z=pickle.load(open(sys.argv[1],"rb")); d,vkey,vxy,look,e=(Z[k] for k in ("d","vkey","vxy","look","e"))
rng=np.random.default_rng(417)
def frames(o):
    A=ss.grid(d,o,vkey,vxy); q=e.copy(); f=lambda m:ss.assign(d,o,None,m,q.DI.values,q.hwy.values,look)
    q["base"]=f(q.m.values); q["Matched"]=q.base
    for Y in (2018,2020,2021):
        s=q[f"s{Y}"].fillna(0).values; q[f"Relocated {Y}"]=f(q.m.values-s); u=q.base.values.copy(); u[np.abs(s)>.03]=-1; q[f"Filtered {Y}"]=u
    u=q.base.values.copy(); r=np.random.default_rng(1000+o)      # same loss per district and year as Filtered 2020, at random
    for _,i in q.groupby(["DI","year"]).indices.items(): n=int((q["Filtered 2020"].values[i]<0).sum()); u[r.choice(i,n,replace=False)]=-1
    q["Random 2020"]=u; return A,q
def work(D):
    out,pars=[],None
    for o in range(0,100,10):
        a,q=FR[o]; r,pars=ss.run_district(D,a[a.DI==D],q[q.DI==D],o,pars); out+=r
    print(D,pars,round(time.time()-T0),flush=True); return out
if __name__=="__main__":
    T0=time.time(); FR={o:frames(o) for o in range(0,100,10)}; print("frames",round(time.time()-T0),flush=True)
    sizes=e.groupby("DI").size().sort_values(ascending=False).index.tolist()
    with Pool(2) as P: R=P.map(work,sizes,chunksize=1)
    pd.DataFrame([x for r in R for x in r],columns=ss.COL).to_csv(sys.argv[2],index=False); print("done",round(time.time()-T0))
