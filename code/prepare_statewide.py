"""Build the screening input from the six raw files.
python prepare_statewide.py <folder with the files> <input.pkl> <output folder>
Writes input.pkl for the screening scripts, statewide_dating.csv (Figure 4b) and district_exposure.csv.
Files: two CRIS exports whose names contain "my_list", and TxDOT_roads_2018/2020/2021/2024.jsonl.gz.
Road format: line 1 describes the fields; every other line is [attributes, paths], where a path is dx,dy,dm
in 1e-7 degree and 1e-5 mile and the first triple is absolute."""
import sys, os, gzip, json, glob, pickle, numpy as np, pandas as pd, shapely
from pyproj import Transformer
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import statewide_screening as ss
SYS={"STATE HIGHWAY":"SH","US HIGHWAY":"US","INTERSTATE":"IH","FARM TO MARKET":"FM","RANCH TO MKT":"RM","STATE LOOP":"SL","STATE SPUR":"SS","PARK ROAD":"PR","FM SPUR":"FS","BUSINESS IH":"BI","BUSINESS SH":"BS","BUSINESS US":"BU","US ALT":"UA","BUSINESS FM":"BF","REC ROAD":"RE","US SPUR":"UP","PRINCIPAL ARTERIAL":"PA"}
P=Transformer.from_crs(4326,3081,always_xy=True); YEARS=(2018,2020,2021,2024)
def load(f):
    A,X,ix,n=[],[],[],0
    with gzip.open(f,"rt") as h:
        hd=json.loads(next(h))
        for l in h:
            if len(l)<3: continue
            a,g=json.loads(l)
            for p in g: q=np.asarray(p,np.int64).reshape(-1,3).cumsum(0); X.append(q); ix.append(np.full(len(q),n)); A.append(a); n+=1
    d=pd.DataFrame(A,columns=hd["fields"]); X=np.concatenate(X); ix=np.concatenate(ix); xy=np.c_[P.transform(X[:,0]/1e7,X[:,1]/1e7)]; M=X[:,2]/1e5
    s=np.r_[0,np.hypot(*np.diff(xy,axis=0).T)]; st=np.r_[0,np.flatnonzero(np.diff(ix))+1]; s[st]=0; c=np.cumsum(s); S=c-c[st][ix]
    d["g"]=shapely.linestrings(xy,indices=ix); d["st"]=st; d["en"]=np.r_[st[1:],len(ix)]; d["cs"]=d.C_SEC.fillna("").str.replace("-","",regex=False); return d,xy,M,S
def crashes(folder):
    a=pd.concat([pd.read_csv(f,skiprows=11,dtype=str) for f in sorted(glob.glob(folder+"/*my_list*.csv"))],ignore_index=True).drop_duplicates("Crash ID"); num=lambda k:pd.to_numeric(a[k],errors="coerce"); code=lambda k:a[k].str.extract(r"^(\d+)")[0].astype(float)
    c=pd.DataFrame(dict(id=a["Crash ID"],year=a["Crash Year"].astype(int),K=a["Crash Severity"].str.startswith("K"),hwy=a["Highway System"].map(SYS).fillna("")+a["Highway Number"]+a["Highway Alpha Suffix"].replace("-1",""),cs=a["Control Section"],dfo=num("DFO"),lon=num("Longitude"),lat=num("Latitude")))
    c["fac"]=a["Intersection Related"].isin(["NON INTERSECTION","DRIVEWAY ACCESS"])&(code("Adjusted Roadway Part")==1)&(code("Roadway Part")==1)
    c=c[a["On System Flag"].eq("Yes")].reset_index(drop=True); ok=c.lat>20; x,y=P.transform(c.lon.fillna(0).values,c.lat.fillna(0).values); c["x"]=np.where(ok,x,np.nan); c["y"]=np.where(ok,y,np.nan); return c
def locate(road,c):
    """Distance to, mileage on and row of the nearest line of the same highway."""
    d,xy,M,S=road; g=d.g.values; D=np.full(len(c),np.nan); V=D.copy(); row=np.full(len(c),-1); k=np.flatnonzero(c.x.notna()); pts=shapely.points(c.x.values[k],c.y.values[k]); by=d.groupby("HWY").indices
    for h,i in pd.Series(c.hwy.values[k]).groupby(c.hwy.values[k]).indices.items():
        if h not in by: continue
        q=by[h]; near=q[shapely.STRtree(g[q]).nearest(pts[i])]; row[k[i]]=near; D[k[i]]=shapely.distance(pts[i],g[near])
        for a,b,s in zip(k[i],near,shapely.line_locate_point(g[near],pts[i])): u,v=d.st.values[b],d.en.values[b]; V[a]=np.interp(s,S[u:v],M[u:v])
    return D,V,row
if __name__=="__main__":
    folder,out,tables=sys.argv[1:4]; os.makedirs(tables,exist_ok=True); R={y:load(glob.glob(f"{folder}/*TxDOT_roads_{y}.jsonl.gz")[0]) for y in YEARS}; c=crashes(folder)
    for y in YEARS: c[f"d{y}"],c[f"m{y}"],c[f"r{y}"]=locate(R[y],c)
    z=c[c.dfo.notna()&(c.d2024<=50)]; T=[]
    for y in YEARS:
        k=z[z[f"d{y}"]<=50]; b=np.floor(k[f"m{y}"]*10+1e-6)!=np.floor(k.dfo*10+1e-6)
        for yy,g in k.groupby("year"): T.append((y,yy,len(g),int(((g[f"m{y}"]-g.dfo).abs()>.03).sum()),int(b[g.index].sum())))
    pd.DataFrame(T,columns="inventory crash_year crashes over_003 other_segment".split()).to_csv(tables+"/statewide_dating.csv",index=False)
    d0,xy,M,S=R[2021]; d=ss.chains(d0.drop(columns="g")); n=(d.en-d.st).values; vi=np.repeat(d.st.values,n)+np.arange(n.sum())-np.repeat(np.r_[0,n.cumsum()[:-1]],n)
    vkey=np.maximum.accumulate(np.repeat(d.chain.values,n)*1000.+M[vi]); look={k:(g.lo.values,g.hi.values,g.chain.values) for k,g in d.groupby(["DI","HWY"])}
    e=c[c.fac&(c.d2021<=50)].copy(); e=e[d0.cs.values[e.r2021]==e.cs.values]; e["DI"]=d0.DI.values[e.r2021]; e["m"]=np.minimum(e.m2021,d0.TO_DFO.values[e.r2021]-1e-6)
    for y in (2018,2020,2021): e[f"s{y}"]=np.where((e[f"d{y}"]<=50)&e.dfo.notna(),e[f"m{y}"]-e.dfo,np.nan)
    keep=["DI","HWY","FRM_DFO","TO_DFO","chain","lo","hi"]+ss.CONT+ss.CAT; pickle.dump(dict(d=d[keep],vkey=vkey,vxy=xy[vi],look=look,e=e[["id","year","K","DI","hwy","m","dfo","s2018","s2020","s2021"]]),open(out,"wb")); z=z.assign(DI=R[2024][0].DI.values[z.r2024]); X=pd.DataFrame({"severe":z.groupby("DI").size()}); q=e.groupby("DI")
    for y in (2018,2020,2021): k=z[z[f"d{y}"]<=50]; X[f"other_segment_{y}"]=(100*(np.floor(k[f"m{y}"]*10+1e-6)!=np.floor(k.dfo*10+1e-6)).groupby(k.DI).mean()).round(1)
    X["eligible"]=q.size()
    for y in (2018,2020,2021): X[f"filtered_{y}"]=(100*(e[f"s{y}"].abs()>.03).groupby(e.DI).mean()).round(1)
    X.rename_axis("district").to_csv(tables+"/district_exposure.csv"); print(len(c),"on-system crashes;",len(e),"eligible")
