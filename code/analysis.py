
import numpy as np, pandas as pd, itertools, math
from collections import defaultdict
AMZ_T = ["BR-AMZ","PE-AMZ","CO-AMZ","EC-AMZ","BO-AMZ","VE-AMZ","GF","SR","GY"]
SA_OTHER = {"AR","CL","UY","PY"}
COLONIAL = {"BR":"PT","PE":"ES","CO":"ES","EC":"ES","BO":"ES","VE":"ES","GF":"FR","SR":"NL","GY":"GB"}
EUROPE = {"DE","BE","CH","IT","SE","DK","NO","FI","AT","IE","PL","CZ","HU","GR","FR","NL","GB","ES","PT"}
def country_of(t): return t.split("-")[0]
def lang(t):
    c=country_of(t)
    return {"BR":"pt","PT":"pt","GF":"fr","FR":"fr","SR":"nl","NL":"nl","GY":"en","GB":"en","US":"en","CA":"en"}.get(c,"es" if c in {"PE","CO","EC","BO","VE","ES","AR","CL","UY","PY"} else "other")

def partner_class(T, U):
    cT, cU = country_of(T), country_of(U)
    if U == T: return "1 same unit"
    if T in ("GF",) and U == "FR": return "2 own country / metropole"
    if cU == cT: return "2 own country / metropole"
    if U in AMZ_T: return "3 other Amazonian unit"
    if U.endswith("-rest") or U in SA_OTHER: return "4 other South America"
    if U == COLONIAL.get(cT): return "5 former colonial power"
    if U in ("US","CA"): return "6 North America"
    if U in EUROPE: return "7 other Europe"
    return "8 other"

def build(A, y0=2000, y1=2025, maxauth=50):
    a = A[(A.year.between(y0,y1)) & (A.type.isin(["article","review"])) & (A.n_auth<=maxauth) & A.ter.notna()].copy()
    # node = OpenAlex institution, else unlinked raw affiliation (first segment) within territory
    seg = a.raw.fillna("").str.split(",").str[0].str.strip().str.lower().str[:60]
    a["node"] = np.where(a.inst.astype(bool), a.inst, "raw:" + a.ter + ":" + seg)
    # institution territory = majority over its occurrences
    nt = a.groupby("node").ter.agg(lambda s: s.value_counts().index[0])
    a["nter"] = a.node.map(nt)
    amzpapers = set(a.loc[a.nter.isin(AMZ_T), "work"])
    a = a[a.work.isin(amzpapers)]
    papers = a.groupby("work").agg(year=("year","first"), nodes=("node", lambda s: sorted(set(s))))
    return a, papers, nt

def edges(papers, key=None):
    E = defaultdict(float)
    for nodes in papers.nodes:
        k = len(nodes)
        if k < 2: continue
        w = 1.0/(k-1)
        for i in range(k):
            for j in range(i+1,k):
                E[(nodes[i],nodes[j])] += w
    return E

def territory_matrix(papers, nt):
    M = defaultdict(float)
    for nodes in papers.nodes:
        k=len(nodes)
        if k<2: continue
        w=1.0/(k-1)
        for i in range(k):
            for j in range(i+1,k):
                t1,t2 = sorted((nt[nodes[i]], nt[nodes[j]]))
                M[(t1,t2)] += w
    return M

def p2_table(M):
    s = defaultdict(float)
    for (t1,t2),w in M.items():
        s[t1]+=w; s[t2]+=w
    W2 = sum(s.values())
    rows=[]
    for T in AMZ_T:
        if s[T]==0: continue
        O=defaultdict(float); E=defaultdict(float)
        for U in s:
            key=tuple(sorted((T,U)))
            o = M.get(key,0.0) * (2 if U==T else 1)   # self pairs counted from T's side twice
            e = s[T]*s[U]/W2
            c = partner_class(T,U)
            O[c]+=o; E[c]+=e
        for c in sorted(O.keys()|E.keys()):
            rows.append((T,c,O[c],E[c]))
    df=pd.DataFrame(rows,columns=["unit","partner","obs","exp"])
    df["share_obs"]=df.obs/df.groupby("unit").obs.transform("sum")
    df["OE"]=df.obs/df.exp
    return df

import igraph as ig, leidenalg as la
from sklearn.metrics import normalized_mutual_info_score as NMI, adjusted_rand_score as ARI
def p1(papers, nt, seeds=20):
    E = edges(papers)
    names = sorted({n for e in E for n in e})
    idx = {n:i for i,n in enumerate(names)}
    g = ig.Graph(n=len(names), edges=[(idx[u],idx[v]) for u,v in E], edge_attrs={"weight":list(E.values())})
    g.vs["name"]=names
    g = g.connected_components().giant()
    ter = [nt[n] for n in g.vs["name"]]
    refs = {
      "territory (Amazonian part split)": ter,
      "country": [country_of(t) if t!="GF" else "FR" for t in ter],
      "language": [lang(t) for t in ter],
      "Amazonian vs not": ["AMZ" if t in AMZ_T else "non" for t in ter],
      "Amazonian block + countries": ["AMZ" if t in AMZ_T else country_of(t) for t in ter],
    }
    best=None
    for s in range(seeds):
        p = la.find_partition(g, la.ModularityVertexPartition, weights="weight", seed=s)
        if best is None or p.quality()>best.quality(): best=p
    memb = best.membership
    out = {"nodes":g.vcount(),"edges":g.ecount(),"leiden_Q":g.modularity(memb,weights="weight"),"n_comm":len(set(memb))}
    rows=[]
    for k,lab in refs.items():
        codes = pd.factorize(pd.Series(lab))[0]
        rows.append((k, g.modularity(list(codes),weights="weight"), NMI(lab,memb), ARI(lab,memb)))
    ref = pd.DataFrame(rows, columns=["reference partition","modularity Q","NMI vs Leiden","ARI vs Leiden"])
    # communities: which Amazonian units do they hold (by node strength)
    strength = g.strength(weights="weight")
    cm = pd.DataFrame({"comm":memb,"ter":ter,"s":strength})
    amz = cm[cm.ter.isin(AMZ_T)]
    comp = amz.pivot_table(index="comm",columns="ter",values="s",aggfunc="sum",fill_value=0)
    comp = comp.loc[comp.sum(1).sort_values(ascending=False).index]
    # where does each Amazonian unit's strength sit: share in its top community, and is that community shared with other units
    dom = {}
    for t in comp.columns:
        c = comp[t].idxmax(); dom[t]=(c, comp[t].max()/comp[t].sum())
    return out, ref, comp, dom, g, memb

import statsmodels.api as sm
COORD = {"BR-AMZ":(-3.1,-60.0),"BR-rest":(-22.9,-46.0),"PE-AMZ":(-3.75,-73.25),"PE-rest":(-12.05,-77.04),
 "CO-AMZ":(-0.5,-72.0),"CO-rest":(4.7,-74.1),"EC-AMZ":(-1.5,-77.9),"EC-rest":(-1.0,-79.0),"BO-AMZ":(-13.0,-65.5),
 "BO-rest":(-17.4,-66.2),"VE-AMZ":(6.0,-64.5),"VE-rest":(10.3,-67.5),"GF":(4.9,-52.3),"SR":(5.85,-55.2),"GY":(6.8,-58.15),
 "FR":(48.86,2.35),"NL":(52.37,4.9),"GB":(51.5,-0.13),"ES":(40.4,-3.7),"PT":(38.7,-9.1),"US":(38.9,-77.0),"CA":(45.4,-75.7),
 "DE":(50.9,10.0),"BE":(50.85,4.35),"CH":(46.95,7.45),"AR":(-34.6,-58.4),"CL":(-33.45,-70.65)}
BORDER = {frozenset(p) for p in [("BR-AMZ","PE-AMZ"),("BR-AMZ","CO-AMZ"),("BR-AMZ","BO-AMZ"),("BR-AMZ","VE-AMZ"),("BR-AMZ","GF"),
 ("BR-AMZ","SR"),("BR-AMZ","GY"),("BR-AMZ","BR-rest"),("PE-AMZ","CO-AMZ"),("PE-AMZ","EC-AMZ"),("PE-AMZ","BO-AMZ"),("PE-AMZ","PE-rest"),
 ("CO-AMZ","EC-AMZ"),("CO-AMZ","VE-AMZ"),("CO-AMZ","CO-rest"),("EC-AMZ","EC-rest"),("BO-AMZ","BO-rest"),("VE-AMZ","GY"),
 ("VE-AMZ","VE-rest"),("GY","SR"),("SR","GF"),("BR-rest","BO-rest"),("BR-rest","AR"),("PE-rest","EC-rest"),("PE-rest","BO-rest"),
 ("PE-rest","CL"),("BO-rest","AR"),("BO-rest","CL"),("CO-rest","EC-rest"),("CO-rest","VE-rest"),("AR","CL"),("US","CA"),
 ("FR","ES"),("ES","PT"),("FR","BE"),("FR","DE"),("FR","CH"),("NL","BE"),("NL","DE"),("DE","BE"),("DE","CH")]}
def hav(a,b):
    (la1,lo1),(la2,lo2)=a,b; R=6371
    p=math.radians; d=math.sin(p(la2-la1)/2)**2+math.cos(p(la1))*math.cos(p(la2))*math.sin(p(lo2-lo1)/2)**2
    return 2*R*math.asin(math.sqrt(d))
def colonial(t,u):
    c1,c2=country_of(t),country_of(u)
    return int(COLONIAL.get(c1)==c2 or COLONIAL.get(c2)==c1)
def pairs_df(M, period=None):
    T=sorted(COORD); rows=[]
    for t,u in itertools.combinations(T,2):
        y=M.get(tuple(sorted((t,u))),0.0)
        same=int(country_of(t)==country_of(u) or {t,u}=={"GF","FR"})
        rows.append(dict(t=t,u=u,y=y,logd=math.log(hav(COORD[t],COORD[u])),border=int(frozenset((t,u)) in BORDER),
             lang=int(lang(t)==lang(u) and lang(t)!="other"),col=colonial(t,u),same=same,
             bothamz=int(t in AMZ_T and u in AMZ_T),period=period))
    return pd.DataFrame(rows)
def gravity(df, extra=""):
    X=pd.get_dummies(pd.concat([df.t,df.u]).astype("category")).astype(float)  # placeholder
    T=sorted(set(df.t)|set(df.u))
    FE=pd.DataFrame(0.0,index=df.index,columns=T)
    for i,(t,u) in enumerate(zip(df.t,df.u)): FE.iloc[i,T.index(t)]+=1; FE.iloc[i,T.index(u)]+=1
    covs=["logd","border","lang","col","same","bothamz"]+([c for c in df.columns if c.startswith("bothamz_x")] if extra else [])
    Xm=pd.concat([df[covs].astype(float),FE.iloc[:,1:]],axis=1); Xm=sm.add_constant(Xm)
    m=sm.GLM(df.y,Xm,family=sm.families.Poisson()).fit(cov_type="HC1")
    ci=m.conf_int()
    return pd.DataFrame({"IRR":np.exp(m.params[covs]),"lo":np.exp(ci.loc[covs,0]),"hi":np.exp(ci.loc[covs,1]),"p":m.pvalues[covs]})

def run_theme(A, name, do_p1=True, B=200, seed=1):
    a,pp,nt_ = build(A)
    res={'theme':name,'papers':len(pp)}
    M_=territory_matrix(pp,nt_)
    t=p2_table(M_); x=t[t.partner=='3 other Amazonian unit'].set_index('unit')
    pooled=x.obs.sum()/x.exp.sum()
    rng=np.random.default_rng(seed); bp=[]
    for b in range(B):
        s=pp.iloc[rng.integers(0,len(pp),len(pp))]
        tb=p2_table(territory_matrix(s,nt_)); xb=tb[tb.partner=='3 other Amazonian unit']
        bp.append(xb.obs.sum()/xb.exp.sum())
    res['xborder_OE']=(pooled,*np.quantile(bp,[.025,.975]))
    g=gravity(pairs_df(M_)); res['gravity']=g
    per={}
    for y0,y1 in [(2000,2009),(2010,2017),(2018,2025)]:
        sub=pp[pp.year.between(y0,y1)]
        try: r=gravity(pairs_df(territory_matrix(sub,nt_))).loc['bothamz']; per[f'{y0}-{y1}']=(len(sub),r.IRR,r.lo,r.hi)
        except Exception as e: per[f'{y0}-{y1}']=(len(sub),np.nan,np.nan,np.nan)
    res['periods']=per; res['p2']=t
    if do_p1:
        out,ref,comp,dom,_,_=p1(pp,nt_); res['p1']=(out,ref,dom)
    return res
