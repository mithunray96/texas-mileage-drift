"""One statewide model and one statewide 5% list, grid origin 0. python run_pooled_screening.py <input.pkl> <output.csv>"""
import os; os.environ["OMP_NUM_THREADS"]="1"
import sys, time, pandas as pd
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import run_statewide_screening as r, statewide_screening as ss
from multiprocessing import Pool
T0=time.time(); A,q=r.frames(0); VARS=list(ss.VAR); ss.VAR=[]; _,PARS=ss.run_district(0,A,q,0); print(PARS,round(time.time()-T0),flush=True)
def one(v): ss.VAR=[v]; o,_=ss.run_district(0,A,q,0,PARS); print(v,round(time.time()-T0),flush=True); return o
if __name__=="__main__":
    with Pool(2) as P: R=P.map(one,VARS,chunksize=1)
    pd.DataFrame([x for y in R for x in y],columns=ss.COL).to_csv(sys.argv[2],index=False); print("done",round(time.time()-T0))
