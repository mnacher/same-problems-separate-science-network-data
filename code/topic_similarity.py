"""Topic similarity between Amazonian territories (Figure 4 data).
Reads results/res2_<theme>.pkl written by run_models.py; writes results/similarity.pkl.
Usage: python topic_similarity.py"""
import os, pickle, math, itertools
from collections import Counter
import numpy as np, pandas as pd
from scipy.stats import spearmanr
OUT=os.environ.get("OUT_DIR",os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","results"))
R={t:pickle.load(open(os.path.join(OUT,f"res2_{t}.pkl"),"rb")) for t in ["parasitology","pathology","mentalhealth","mch"]}
AMZ_T=["BR-AMZ","PE-AMZ","CO-AMZ","EC-AMZ","BO-AMZ","VE-AMZ","GF","SR","GY"]
CENTER={"BR-AMZ":"BR-rest","PE-AMZ":"PE-rest","CO-AMZ":"CO-rest","EC-AMZ":"EC-rest","BO-AMZ":"BO-rest","VE-AMZ":"VE-rest","GF":"FR","SR":"NL","GY":"GB"}
V={}; pc=Counter(); uc=Counter()
for t,r in R.items():
    for k,c in r['topics'].items(): V.setdefault(k,Counter()).update(c)
    pc.update(r['amz_pairs']); uc.update(r['amz_units'])
def cos(a,b):
    ks=set(a)|set(b); num=sum(a[k]*b[k] for k in ks); return num/math.sqrt(sum(v*v for v in a.values())*sum(v*v for v in b.values()))
n={k:sum(v.values()) for k,v in V.items()}
units=[u for u in AMZ_T if n.get(u,0)>=30]
rows=[]
for a,b in itertools.combinations(units,2):
    p=pc.get(tuple(sorted((a,b))),0)
    rows.append((a,b,cos(V[a],V[b]),p,p/math.sqrt(uc[a]*uc[b])))
S=pd.DataFrame(rows,columns=['a','b','sim','copapers','salton']).sort_values('sim',ascending=False)
print(S.round(3).to_string(index=False))
print('Spearman similarity vs Salton:', spearmanr(S.sim,S.salton))
cmp=[]
for u in units:
    others=[cos(V[u],V[v]) for v in units if v!=u]
    c=CENTER[u]; cc=cos(V[u],V['ext:'+c]) if ('ext:'+c) in V and n['ext:'+c]>=30 else np.nan
    us=cos(V[u],V['ext:US']) if 'ext:US' in V else np.nan
    cmp.append((u,n[u],np.mean(others),cc,us))
C=pd.DataFrame(cmp,columns=['unit','solo papers','mean sim other Amazonian','sim own center/metropole','sim US']); print(C.round(3).to_string(index=False))
pickle.dump({'S':S,'C':C},open(os.path.join(OUT,'similarity.pkl'),'wb'))
