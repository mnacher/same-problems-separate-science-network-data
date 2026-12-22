"""Export model results to CSV and build Supplementary Tables S1-S4 (Excel).
Reads results/res2_<theme>.pkl, results/similarity.pkl and data/search_strategies/; writes results/csv/ and supplementary/.
Usage: python export_tables.py"""
import os, re, json, pickle
import pandas as pd
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.join(HERE,"..")
RES=os.path.join(ROOT,"results"); CSV=os.path.join(RES,"csv"); SUP=os.path.join(ROOT,"supplementary"); SS=os.path.join(ROOT,"data","search_strategies")
os.makedirs(CSV,exist_ok=True); os.makedirs(SUP,exist_ok=True)
TH={"parasitology":"Parasitology–mycology","pathology":"Pathology","mentalhealth":"Mental health","mch":"Maternal and child health"}
R={k:pickle.load(open(os.path.join(RES,f"res2_{k}.pkl"),"rb")) for k in TH}
SIM=pickle.load(open(os.path.join(RES,"similarity.pkl"),"rb"))
for k,r in R.items():
    for key,v in r.items():
        if isinstance(v,pd.DataFrame): v.to_csv(os.path.join(CSV,f"{k}_{key}.csv"))
    r["desc"]["unit"].to_csv(os.path.join(CSV,f"{k}_partner_shares.csv"))
    pd.DataFrame([(p,)+tuple(v) for p,v in r["periods"].items()],columns=["period","IRR_bothamz","lo","hi","papers"]).to_csv(os.path.join(CSV,f"{k}_periods.csv"),index=False)
    pd.DataFrame([(a,b,n) for (a,b),n in r["amz_pairs"].items()],columns=["territory_a","territory_b","copapers"]).to_csv(os.path.join(CSV,f"{k}_amazonian_pairs.csv"),index=False)
    r["p1"][1].to_csv(os.path.join(CSV,f"{k}_partition_comparison.csv"),index=False)
SIM["S"].to_csv(os.path.join(CSV,"topic_similarity_pairs.csv"),index=False); SIM["C"].to_csv(os.path.join(CSV,"topic_similarity_by_territory.csv"),index=False)

# ---- Supplementary tables
para_q=open(os.path.join(SS,"parasitology_openalex_query.txt"),encoding="utf-8").read().strip()
p=open(os.path.join(SS,"pathology_search_strategies.txt"),encoding="utf-8",errors="replace").read()
path_q=p[p.find("OpenAlex (2 December"):p.find("LILACS (VHL")].strip()
m=open(os.path.join(SS,"maternal_child_health_search_log.txt"),encoding="utf-8",errors="replace").read()
mch_q=m[m.find("=== OpenAlex queries"):m.find("=== Results")].strip()
s=open(os.path.join(SS,"mental_health_openalex_search.ps1"),encoding="utf-8",errors="replace").read()
geo=re.search(r"\$GEO = '(.*?)'",s).group(1)
blocks=re.findall(r'"(\d_[a-z_]+)" = @\(\s*(.*?)\s*\)\n',s,re.S)
mh_q="Each topic block AND geography (title_and_abstract.search; is_paratext:false); non-geographic 'Amazon' records removed afterwards.\nGEOGRAPHY: "+geo+"\n"+"\n".join(f"BLOCK {b}: "+re.sub(r"\s+"," ",t.replace("'","")) for b,t in blocks)
S1=pd.DataFrame([
 ["Parasitology–mycology","OpenAlex (title and abstract search)",para_q,R["parasitology"]["n_all"],R["parasitology"]["n_amz"]],
 ["Pathology","OpenAlex, 21 search arms (2 December 2026)",path_q,R["pathology"]["n_all"],R["pathology"]["n_amz"]],
 ["Mental health","OpenAlex (title and abstract search)",mh_q,R["mentalhealth"]["n_all"],R["mentalhealth"]["n_amz"]],
 ["Maternal and child health","OpenAlex (title and abstract search, 17 November 2026)",mch_q,R["mch"]["n_all"],R["mch"]["n_amz"]],
],columns=["Theme","Database and date","OpenAlex search string","Papers analysed (2000–2025, ≤50 authors)","Papers with an Amazonian author"])
S2=pd.concat([R[k]["desc"]["unit"].rename(columns={"papers":"Papers"}).rename_axis("Territory").reset_index().assign(Theme=t) for k,t in TH.items()],ignore_index=True)
S2=S2[["Theme"]+[c for c in S2.columns if c!="Theme"]]
SPEC=[("grav_full","Gravity, full corpus, fractional weights (main)"),("grav_full_pp","Gravity, one unit per paper"),("grav_amz","Gravity, Amazonian-only corpus"),
      ("grav_noBR","Gravity, without Brazilian Amazonia"),("grav_noGF","Gravity, without French Guiana"),("grav_noBRGF","Gravity, without both"),("grav_2015","Gravity, papers 2015–2025"),
      ("grav_consortia","Gravity, no author limit (consortia kept)"),("grav_core","Gravity, core Legal Amazon states only"),("choice","Partner choice (Amazonian origins)")]
LAB={"logd":"log distance","border":"shared border","lang":"shared language","col":"former colonial tie","same":"same country","bothamz":"both Amazonian","destamz":"destination Amazonian","lav":"log destination output"}
S3=pd.DataFrame([[t,lab,LAB.get(term,term),r.b,r.get("se_use",r.get("se_dy",r.se)),r.IRR,r.lo,r.hi] for k,t in TH.items() for key,lab in SPEC for term,r in R[k][key].iterrows()],
                columns=["Theme","Model","Term","Coefficient","Dyadic-robust SE","Rate ratio","95% CI low","95% CI high"])
S3b=pd.DataFrame([[t,pp]+list(v) for k,t in TH.items() for pp,v in R[k]["periods"].items()],columns=["Theme","Period","Rate ratio, both Amazonian","95% CI low","95% CI high","Papers"])
S3c=pd.DataFrame([[t,lab,v[0],v[1],v[2],float(v[3])] for k,t in TH.items() for lab,v in R[k]["p1"][3].items()],columns=["Theme","Reference partition","NMI vs Leiden communities","Mean NMI, 200 permutations","SD, permutations","z"])
S4=SIM["S"].rename(columns={"a":"Territory A","b":"Territory B","sim":"Topic similarity (cosine)","copapers":"Co-authored papers","salton":"Salton index"})
S4b=SIM["C"].rename(columns={"unit":"Territory","solo papers":"Single-territory papers","mean sim other Amazonian":"Mean similarity to other Amazonian territories","sim own center/metropole":"Similarity to own center or metropole","sim US":"Similarity to USA"})
with pd.ExcelWriter(os.path.join(SUP,"Supplementary_Tables_S1-S4.xlsx")) as xw:
    S1.to_excel(xw,"S1 Search strings",index=False); S2.to_excel(xw,"S2 Partner shares",index=False)
    S3.to_excel(xw,"S3a Model coefficients",index=False); S3b.to_excel(xw,"S3b Periods",index=False); S3c.to_excel(xw,"S3c Communities",index=False)
    S4.to_excel(xw,"S4a Pair similarity",index=False); S4b.to_excel(xw,"S4b Territory similarity",index=False)
print("written:", CSV, SUP)
