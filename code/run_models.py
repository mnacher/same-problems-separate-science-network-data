
import os, sys, json, glob, gc, pickle, math, itertools, re, warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from collections import defaultdict, Counter
HERE=os.path.dirname(os.path.abspath(__file__))
DATA=os.path.join(HERE,"..","data","openalex_works")
OUT=os.environ.get("OUT_DIR",os.path.join(HERE,"..","results"))
os.makedirs(OUT,exist_ok=True)
exec(open(os.path.join(HERE,"classify.py"),encoding="utf-8").read())
CTRY_RX += [("AR",r"Argentina"),("CL",r"\bChile\b")]
exec(open(os.path.join(HERE,"analysis.py"),encoding="utf-8").read())   # AMZ_T, COORD, BORDER, lang, country_of, hav, p1 ...
import statsmodels.api as sm
CORE=re.compile(r"Manaus|Belem|Porto Velho|Rio Branco|Macapa|Boa Vista|Santarem|Ananindeua|Maraba|Altamira|Tefe|Parintins|Cruzeiro do Sul|Ji-?Parana|Amazonas|do Para|Para State|State of Para|Para, Brazil|Amapa|Roraima|Rondonia|do Acre|INPA|Evandro Chagas|Heitor Vieira|Leonidas|CEPEM|\b(AM|PA|RO|AC|AP|RR)\b")
PERI=re.compile(r"Palmas|Araguaina|Gurupi|Cuiaba|Sinop|Rondonopolis|Caceres|Sao Luis|Imperatriz|Maranhao|Tocantins|Mato Grosso|\b(TO|MT|MA)\b")
def cep_core(t):
    for m in re.finditer(r"\b(\d{5})-?\d{3}\b",t):
        c=int(m.group(1))
        if 66000<=c<=69999 or 76800<=c<=76999: return 1
        if 65000<=c<=65999 or 77000<=c<=78899: return -1
    return 0
def core_label(raw):
    t=strip(raw); cc=cep_core(t)
    if cc==1 or CORE.search(t): return "BR-AMZ"
    if cc==-1 or PERI.search(t): return "BR-rest"
    return "BR-AMZ"

def rows_from_work(w, rows, topics):
    y=w.get("publication_year"); tp=w.get("type"); A_=w.get("authorships") or []; wid=w["id"].rsplit("/",1)[-1]
    if not (y and 2000<=y<=2025 and tp in ("article","review")): return
    pt=w.get("primary_topic") or ((w.get("topics") or [None])[0])
    topics[wid]=(pt or {}).get("id","").rsplit("/",1)[-1] if pt else ""
    n=len(A_)
    for i,a in enumerate(A_):
        ic={(x.get("id") or "").rsplit("/",1)[-1]: x.get("country_code") for x in (a.get("institutions") or []) if x.get("id")}
        affs=a.get("affiliations") or [{"raw_affiliation_string":r,"institution_ids":[(x.get("id") or "") for x in (a.get("institutions") or [])]} for r in (a.get("raw_affiliation_strings") or [""])]
        for af in affs:
            raw=af.get("raw_affiliation_string") or ""
            iids=[x.rsplit("/",1)[-1] for x in (af.get("institution_ids") or []) if x]
            ccs=[ic.get(x) for x in iids if ic.get(x)] or list(a.get("countries") or [])
            ter=territory(raw,ccs) if (raw or ccs) else None
            if ter is None: continue
            terc=core_label(raw) if ter=="BR-AMZ" else ter
            seg=strip(raw).split(",")[0].strip().lower()[:60]
            for iid in (iids or [""]): rows.append((wid,y,n,i,iid,seg,ter,terc))

def load(theme):
    rows=[]; topics={}
    import gzip
    seen=set()
    with gzip.open(os.path.join(DATA,f"works_{theme}.jsonl.gz"),"rt",encoding="utf-8") as f:
        for line in f:
            w=json.loads(line)
            if w["id"] in seen: continue
            seen.add(w["id"]); rows_from_work(w,rows,topics)
    df=pd.DataFrame(rows,columns=["work","year","n_auth","pos","inst","seg","ter","terc"])
    df["node"]=np.where(df.inst.astype(bool),df.inst,"raw:"+df.ter+":"+df.seg)
    return df,topics

def papers_from(df, tcol="ter"):
    nt=df.groupby("node")[tcol].agg(lambda s:s.value_counts().index[0])
    df=df.assign(nter=df.node.map(nt))
    g=df.groupby("work")
    P=pd.DataFrame({"year":g.year.first(),"n_auth":g.n_auth.first(),
        "nodes":g.node.agg(lambda s:sorted(set(s))),
        "ters":g.nter.agg(lambda s:frozenset(s)),
        "first":df[df.pos==0].groupby("work").nter.agg(lambda s:frozenset(s)),
        "last":df[df.pos==df.n_auth-1].groupby("work").nter.agg(lambda s:frozenset(s))})
    P["first"]=P["first"].apply(lambda x: x if isinstance(x,frozenset) else frozenset())
    P["last"]=P["last"].apply(lambda x: x if isinstance(x,frozenset) else frozenset())
    P["amz"]=P.ters.apply(lambda s: frozenset(s & set(AMZ_T)))
    return P, nt

def tmatrix(P, nt, wmode="inst"):
    M=defaultdict(float)
    for nodes in P.nodes:
        k=len(nodes)
        if k<2: continue
        w=1.0/(k-1) if wmode=="inst" else 2.0/(k*(k-1))
        for i in range(k):
            ti=nt[nodes[i]]
            for j in range(i+1,k):
                a,b=sorted((ti,nt[nodes[j]])); M[(a,b)]+=w
    return M


def dyadic_se(X, y, mu, pairs_t):
    S=X*(y-mu)[:,None]
    B=np.linalg.pinv(X.T@(X*mu[:,None]))
    n=len(y); D=np.zeros((n,n))
    for i in range(n):
        ai=pairs_t[i]
        for j in range(n):
            if ai & pairs_t[j]: D[i,j]=1.0
    G=len(set().union(*pairs_t))
    V=B@(S.T@D@S)@B*G/(G-1)
    return np.sqrt(np.clip(np.diag(V),0,None))

TT=sorted(COORD)
def colonial2(t,u):
    if {t,u}=={"GF","FR"}: return 0
    c1,c2=country_of(t),country_of(u)
    return int(COLONIAL.get(c1)==c2 or COLONIAL.get(c2)==c1)
def same2(t,u): return int(country_of(t)==country_of(u) or {t,u}=={"GF","FR"})
def pairs2(M, drop=()):
    T=[t for t in TT if t not in drop]; rows=[]
    for t,u in itertools.combinations(T,2):
        rows.append(dict(t=t,u=u,y=M.get((t,u),0.0)+M.get((u,t),0.0) if t!=u else 0,logd=math.log(hav(COORD[t],COORD[u])),
            border=int(frozenset((t,u)) in BORDER),lang=int(lang(t)==lang(u) and lang(t)!="other"),
            col=colonial2(t,u),same=same2(t,u),bothamz=int(t in AMZ_T and u in AMZ_T)))
    return pd.DataFrame(rows)
COVS=["logd","border","lang","col","same","bothamz"]
def fitgrav(df):
    T=sorted(set(df.t)|set(df.u)); FE=np.zeros((len(df),len(T)))
    for i,(t,u) in enumerate(zip(df.t,df.u)): FE[i,T.index(t)]+=1; FE[i,T.index(u)]+=1
    X=np.column_stack([df[COVS].values.astype(float),FE[:,1:],np.ones(len(df))])
    m=sm.GLM(df.y.values,X,family=sm.families.Poisson()).fit(cov_type="HC1")
    sd=dyadic_se(X,df.y.values,m.mu,[frozenset((t,u)) for t,u in zip(df.t,df.u)])
    return m.params[:len(COVS)], m.bse[:len(COVS)], sd[:len(COVS)]
def gravity2(M, drop=(), jack=True):
    df=pairs2(M,drop); b,se,sd=fitgrav(df)
    out=pd.DataFrame({"b":b,"se":se,"se_dy":sd},index=COVS)
    out["se_use"]=np.fmax(out.se,out.se_dy)
    out["IRR"]=np.exp(out.b); out["lo"]=np.exp(out.b-1.96*out.se_use); out["hi"]=np.exp(out.b+1.96*out.se_use)
    return out

def partner_choice(P, nt):
    # origin = Amazonian unit; destination = every other territory in TT
    Mfull=tmatrix(P,nt)
    cnt=Counter(); pair=Counter()
    for s in P.ters:
        s2=[t for t in s if t in COORD]
        for t in s2: cnt[t]+=1
        for a,b in itertools.combinations(sorted(s2),2): pair[(a,b)]+=1
    rows=[]
    for o in AMZ_T:
        if cnt[o]==0: continue
        for d in TT:
            if d==o: continue
            avail=cnt[d]-pair[tuple(sorted((o,d)))]
            rows.append(dict(o=o,d=d,y=Mfull.get(tuple(sorted((o,d))),0.0),lav=math.log(avail+1),
                logd=math.log(hav(COORD[o],COORD[d])),border=int(frozenset((o,d)) in BORDER),
                lang=int(lang(o)==lang(d) and lang(o)!="other"),col=colonial2(o,d),same=same2(o,d),destamz=int(d in AMZ_T)))
    df=pd.DataFrame(rows); C=["lav","logd","border","lang","col","same","destamz"]
    def fit(d):
        O=sorted(d.o.unique()); FE=np.zeros((len(d),len(O)))
        for i,o in enumerate(d.o): FE[i,O.index(o)]=1
        X=np.column_stack([d[C].values.astype(float),FE])
        m=sm.GLM(d.y.values,X,family=sm.families.Poisson()).fit(cov_type="HC1")
        sd=dyadic_se(X,d.y.values,m.mu,[frozenset((a,b)) for a,b in zip(d.o,d.d)])
        return m.params[:len(C)],m.bse[:len(C)],sd[:len(C)]
    b,se,sd=fit(df)
    out=pd.DataFrame({"b":b,"se":se,"se_dy":sd},index=C); out["se_use"]=np.fmax(out.se,out.se_dy)
    out["IRR"]=np.exp(out.b); out["lo"]=np.exp(out.b-1.96*out.se_use); out["hi"]=np.exp(out.b+1.96*out.se_use)
    return out

CENTER={"BR-AMZ":"BR-rest","PE-AMZ":"PE-rest","CO-AMZ":"CO-rest","EC-AMZ":"EC-rest","BO-AMZ":"BO-rest","VE-AMZ":"VE-rest","GF":"FR","SR":"NL","GY":"GB"}
def descriptives(PA):
    n=len(PA); multi=PA.amz.apply(len)>1; ext=(PA.ters-PA.amz).apply(len)>0
    cats={"one unit, no outside partner":(~multi&~ext).sum(),"one unit, with outside partners":(~multi&ext).sum(),
          "several units, no outside partner":(multi&~ext).sum(),"several units, with outside partners":(multi&ext).sum()}
    # intermediaries among multi
    M_=PA[multi]
    fa=M_["first"].apply(lambda s: "Amazonian" if s & set(AMZ_T) else ("outside" if s else "unknown"))
    la=M_["last"].apply(lambda s: "Amazonian" if s & set(AMZ_T) else ("outside" if s else "unknown"))
    # per unit
    unit={}
    for u in AMZ_T:
        sub=PA[PA.amz.apply(lambda s:u in s)]
        if len(sub)==0: continue
        oth=sub.ters.apply(lambda s:s-{u})
        cu=country_of(u)
        def has(f): return round(100*oth.apply(f).mean(),1)
        unit[u]={"papers":len(sub),
          "other Amazonian unit":has(lambda s: bool(s & set(AMZ_T))),
          "own country / metropole":has(lambda s: any((country_of(t)==cu and t!=u) for t in s) or (u=="GF" and "FR" in s)),
          "former colonial power":has(lambda s: (u!="GF") and COLONIAL.get(cu) in s),
          "North America":has(lambda s: bool(s & {"US","CA"})),
          "Europe (other)":has(lambda s: bool(s & (EUROPE-{"FR" if u=="GF" else "",COLONIAL.get(cu,"")}))),
          "any outside partner":has(lambda s: bool(s - set(AMZ_T))),
          "no partner territory":has(lambda s: len(s)==0)}
    return {"n":n,"cats":cats,"multi_ext_pct":round(100*(multi&ext).sum()/max(multi.sum(),1),1),"n_multi":int(multi.sum()),
            "first":fa.value_counts().to_dict(),"last":la.value_counts().to_dict(),"unit":pd.DataFrame(unit).T}

def topic_vectors(P, topics):
    vec=defaultdict(Counter)
    for wid,row in P.iterrows():
        tp=topics.get(wid,"")
        if not tp: continue
        amz=row.amz
        if len(amz)==1: vec[next(iter(amz))][tp]+=1
        if len(amz)==0:
            for t in row.ters:
                if t in CENTER.values() or t in ("US",): vec["ext:"+t][tp]+=1
    return vec

def run(theme, do_p1=True):
    df,topics=load(theme)
    res={"theme":theme}
    for spec,tcol,maxa in [("main","ter",50),("consortia","ter",10**6),("core","terc",50)]:
        d=df[df.n_auth<=maxa]
        P,nt=papers_from(d,tcol)
        PA=P[P.amz.apply(len)>0]
        if spec=="main":
            res["n_all"]=len(P); res["n_amz"]=len(PA)
            Mf=tmatrix(P,nt); Ma=tmatrix(PA,nt)
            res["grav_full"]=gravity2(Mf); res["grav_full_pp"]=gravity2(tmatrix(P,nt,"paper"))
            res["grav_amz"]=gravity2(Ma)
            res["grav_noBR"]=gravity2(Mf,drop=("BR-AMZ",),jack=False); res["grav_noGF"]=gravity2(Mf,drop=("GF",),jack=False)
            res["grav_noBRGF"]=gravity2(Mf,drop=("BR-AMZ","GF"),jack=False)
            res["grav_2015"]=gravity2(tmatrix(P[P.year>=2015],nt),jack=False)
            res["periods"]={f"{a}-{b}":gravity2(tmatrix(P[P.year.between(a,b)],nt),jack=False).loc["bothamz",["IRR","lo","hi"]].tolist()+[int(P.year.between(a,b).sum())] for a,b in [(2000,2009),(2010,2017),(2018,2025)]}
            res["choice"]=partner_choice(P,nt)
            res["desc"]=descriptives(PA)
            res["topics"]=topic_vectors(P,topics)
            # pairwise papers between Amazonian units and unit paper counts
            pc=Counter(); uc=Counter()
            for s in PA.amz:
                for u in s: uc[u]+=1
                for a,b in itertools.combinations(sorted(s),2): pc[(a,b)]+=1
            res["amz_pairs"]=dict(pc); res["amz_units"]=dict(uc)
            # pooled weights for map: from Amazonian papers
            res["Ma"]=dict(Ma)
            if do_p1:
                o,ref,comp,dom,g,memb=p1(PA,nt)
                ter=[nt[n] for n in g.vs["name"]]
                from sklearn.metrics import normalized_mutual_info_score as NMI
                rng=np.random.default_rng(7)
                labs={"Amazonian vs not":np.array(["A" if t in AMZ_T else "N" for t in ter]),
                      "country":np.array([("FR" if t=="GF" else country_of(t)) for t in ter])}
                perm={}
                for k,lab in labs.items():
                    obs=NMI(lab,memb); null=[NMI(rng.permutation(lab),memb) for _ in range(200)]
                    perm[k]=(obs,float(np.mean(null)),float(np.std(null)),(obs-np.mean(null))/np.std(null))
                res["p1"]=(o,ref,{k:(int(v[0]),float(v[1])) for k,v in dom.items()},perm)
        elif spec=="consortia":
            res["grav_consortia"]=gravity2(tmatrix(P,nt),jack=False); res["n_consortia"]=len(P)
        else:
            res["grav_core"]=gravity2(tmatrix(P,nt),jack=False)
        del P; gc.collect()
    pickle.dump(res,open(os.path.join(OUT,f"res2_{theme}.pkl"),"wb"))
    g=res["grav_full"].loc["bothamz"]; c=res["choice"].loc["destamz"]
    print(theme,"all",res["n_all"],"amz",res["n_amz"],"| full-corpus IRR %.2f (%.2f-%.2f) | choice IRR %.2f (%.2f-%.2f)"%(g.IRR,g.lo,g.hi,c.IRR,c.lo,c.hi))
if __name__=="__main__":
    # usage: python run_models.py parasitology|pathology|mentalhealth|mch
    run(sys.argv[1])
