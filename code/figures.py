"""Figures 1-4 of the article (flow map, partner heatmap, model forest plots, topic similarity).
Reads results/res2_<theme>.pkl and results/similarity.pkl; writes figures/*.png.
Usage: python figures.py"""
import os, pickle, math
from collections import defaultdict
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr
HERE=os.path.dirname(os.path.abspath(__file__))
RES=os.environ.get("OUT_DIR",os.path.join(HERE,"..","results"))
FIG=os.path.join(HERE,"..","figures"); os.makedirs(FIG,exist_ok=True)

# minimal stand-ins for the figure-style helpers used when the figures were drawn
def apply_figure_style(sizes=(9,8,7)):
    plt.rcParams.update({"font.size":sizes[0],"axes.labelsize":sizes[0],"axes.titlesize":sizes[0],"legend.fontsize":sizes[1],
        "xtick.labelsize":sizes[2],"ytick.labelsize":sizes[2],"axes.spines.top":False,"axes.spines.right":False,
        "savefig.dpi":400,"savefig.bbox":"tight","legend.frameon":False,"axes.titlelocation":"left"})
def set_frame(ax,style="open"):
    if style=="none":
        for s in ax.spines.values(): s.set_visible(False)
def panel_letter(ax,letter,dx=-0.18,dy=1.02):
    ax.text(dx,dy,letter,transform=ax.transAxes,fontweight="bold",fontsize=plt.rcParams["font.size"]+1,va="bottom",ha="left")

TH=["parasitology","pathology","mentalhealth","mch"]
R={t:pickle.load(open(os.path.join(RES,f'res2_{t}.pkl'),'rb')) for t in TH}
AMZ_T=["BR-AMZ","PE-AMZ","CO-AMZ","EC-AMZ","BO-AMZ","VE-AMZ","GF","SR","GY"]

def fig_flows():
    NAME={"BR-AMZ":"Brazilian Amazonia","PE-AMZ":"Peruvian Amazonia","CO-AMZ":"Colombian Amazonia","EC-AMZ":"Ecuadorian Amazonia","BO-AMZ":"Bolivian Amazonia","VE-AMZ":"Venezuelan Amazonia","GF":"French Guiana","SR":"Suriname","GY":"Guyana",
          "BR-rest":"Rest of Brazil","PE-rest":"Rest of Peru","CO-rest":"Rest of Colombia","EC-rest":"Rest of Ecuador","BO-rest":"Rest of Bolivia","VE-rest":"Rest of Venezuela",
          "FR":"France","NL":"Netherlands","GB":"UK","ES":"Spain","PT":"Portugal","US":"USA","CA":"Canada","DE":"Germany","BE":"Belgium","CH":"Switzerland"}
    POS={"GY":(-62,11,0,1.6,'center'),"SR":(-55,11,0,1.6,'center'),"GF":(-47.5,9.5,1.5,0,'left'),"VE-AMZ":(-67,5,1.3,0.6,'left'),
         "CO-AMZ":(-71.5,-1,-1.3,0,'right'),"EC-AMZ":(-76,-6,-1.3,0,'right'),"PE-AMZ":(-71,-11.5,0,-1.9,'center'),"BR-AMZ":(-58,-3,1.6,-1.6,'left'),"BO-AMZ":(-63,-15.5,1.3,0,'left'),
         "VE-rest":(-71,15,-1.3,0,'right'),"CO-rest":(-80,3,-1.3,0,'right'),"EC-rest":(-84,-8,0,-1.7,'center'),"PE-rest":(-80,-18,-1.3,0,'right'),"BO-rest":(-68,-24,-1.3,0,'right'),"BR-rest":(-48,-24,1.6,0,'left'),
         "US":(-77,24,-1.3,0,'right'),"CA":(-68,25,1.3,0,'left'),
         "GB":(-28,22,1.3,0,'left'),"NL":(-28,16,1.3,0,'left'),"FR":(-28,10,1.6,0,'left'),"BE":(-28,4,1.3,0,'left'),"DE":(-28,-2,1.3,0,'left'),"CH":(-28,-8,1.3,0,'left'),"ES":(-28,-14,1.3,0,'left'),"PT":(-28,-20,1.3,0,'left')}
    COUNTRY=lambda t:t.split('-')[0]
    def cls(a,b):
        if a in AMZ_T and b in AMZ_T: return 'amz'
        if COUNTRY(a)==COUNTRY(b) or {a,b}=={"GF","FR"}: return 'nat'
        return 'int'
    W=defaultdict(float)
    for r in R.values():
        for (a,b),w in r['Ma'].items():
            if a==b or (a not in AMZ_T and b not in AMZ_T): continue
            W[tuple(sorted((a,b)))]+=w
    share=defaultdict(float)
    for k,w in W.items(): share[cls(*k)]+=w
    tw=sum(share.values()); pct={k:100*v/tw for k,v in share.items()}
    tot=defaultdict(float)
    for (a,b),w in W.items(): tot[a]+=w; tot[b]+=w
    COL={'amz':'#1a9850','nat':'#2c6db5','int':'#e6862e'}
    apply_figure_style(sizes=(9,8,7))
    fig,ax=plt.subplots(figsize=(7.2,6.0))
    for (a,b),w in sorted(W.items(),key=lambda kv:kv[1]):
        if a not in POS or b not in POS: continue
        c=cls(a,b)
        if c!='amz' and w<4: continue
        (x1,y1),(x2,y2)=POS[a][:2],POS[b][:2]
        ax.plot([x1,x2],[y1,y2],color=COL[c],lw=max(0.4,0.32*math.sqrt(w)),alpha=0.55 if c!='amz' else 1,solid_capstyle='round',zorder=2 if c!='amz' else 3)
    for t,(x,y,dx,dy,ha) in POS.items():
        amz=t in AMZ_T
        ax.scatter(x,y,s=14+2.6*math.sqrt(tot.get(t,0)),color='#1a9850' if amz else 'white',edgecolor='#222222',lw=0.8,zorder=4)
        ax.text(x+dx,y+dy,NAME[t],fontsize=7,ha=ha,va='center',zorder=5,fontweight='bold' if amz else 'normal',bbox=dict(boxstyle='round,pad=0.12',fc='white',ec='none',alpha=0.8))
    ax.text(-27,27.5,'Europe',fontsize=8,color='#555555',ha='left'); ax.text(-77,28,'North America',fontsize=8,color='#555555',ha='center')
    hd=[Line2D([0],[0],color=COL['amz'],lw=3,label=f"Between Amazonian territories ({pct['amz']:.1f}% of link weight)"),
        Line2D([0],[0],color=COL['nat'],lw=3,label=f"Same country, incl. French Guiana–France ({pct['nat']:.0f}%)"),
        Line2D([0],[0],color=COL['int'],lw=3,label=f"Other international ({pct['int']:.0f}%)")]
    ax.legend(handles=hd,loc='upper center',bbox_to_anchor=(0.5,-0.01),fontsize=7,frameon=False)
    ax.set_xlim(-92,-14); ax.set_ylim(-28,30); ax.set_aspect('equal'); set_frame(ax,'none'); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title('Amazonian collaboration runs outward, not across the region')
    fig.savefig(os.path.join(FIG,'fig_collab_flows.png')); plt.close(fig)
    pd.DataFrame([(a,b,cls(a,b),w) for (a,b),w in W.items()],columns=['territory_a','territory_b','class','weight']).to_csv(os.path.join(RES,'flows_pooled.csv'),index=False)

def fig_heatmap():
    THL=[('parasitology','Parasitology–mycology'),('pathology','Pathology'),('mentalhealth','Mental health'),('mch','Maternal and child health')]
    UNITS=["BR-AMZ","GF","PE-AMZ","SR","GY","VE-AMZ","CO-AMZ","EC-AMZ","BO-AMZ"]
    UL={"BR-AMZ":"Brazilian Amazonia","GF":"French Guiana","PE-AMZ":"Peruvian Amazonia","SR":"Suriname","GY":"Guyana","VE-AMZ":"Venezuelan Amazonia","CO-AMZ":"Colombian Amazonia","EC-AMZ":"Ecuadorian Amazonia","BO-AMZ":"Bolivian Amazonia"}
    COLS=["other Amazonian unit","own country / metropole","former colonial power","North America","Europe (other)"]
    CL=["Other Amazonian\nterritory","Own country\nor metropole","Former colonial\npower","North\nAmerica","Other\nEurope"]
    apply_figure_style(sizes=(9,8,7))
    fig,axs=plt.subplots(2,2,figsize=(7.2,7.4),gridspec_kw={'wspace':0.62,'hspace':0.42})
    for k,(ax,(t,lab)) in enumerate(zip(axs.flat,THL)):
        U=R[t]['desc']['unit']
        M=np.full((len(UNITS),len(COLS)),np.nan); N=[]
        for i,u in enumerate(UNITS):
            n=int(U.loc[u,'papers']) if u in U.index else 0; N.append(n)
            if n>=10: M[i]=U.loc[u,COLS].values.astype(float)
            if u=='GF': M[i,2]=np.nan
        ax.imshow(M,cmap='YlGnBu',vmin=0,vmax=70,aspect='auto')
        for i in range(len(UNITS)):
            for j in range(len(COLS)):
                if np.isfinite(M[i,j]): ax.text(j,i,f"{M[i,j]:.0f}",ha='center',va='center',fontsize=7,color='white' if M[i,j]>40 else '#222222')
                else:
                    ax.add_patch(plt.Rectangle((j-0.5,i-0.5),1,1,color='#e6e6e6',zorder=0))
                    if UNITS[i]=='GF' and j==2 and N[i]>=10: ax.text(j,i,'–',ha='center',va='center',fontsize=7,color='#6B6B6B')
        ax.set_xticks(range(len(COLS))); ax.set_xticklabels(CL,fontsize=7,rotation=45,ha='right',rotation_mode='anchor')
        ax.set_yticks(range(len(UNITS))); ax.set_yticklabels([f"{UL[u]} ({n:,})" for u,n in zip(UNITS,N)],fontsize=7)
        ax.tick_params(length=0); set_frame(ax,'none'); ax.set_title(lab,fontsize=9)
        panel_letter(ax,'abcd'[k],dx=-0.62,dy=1.03)
    fig.suptitle('Amazonian territories partner with their own country or former colonial power,\nrarely with each other (% of each territory’s papers with a co-author in each class)',fontsize=9,y=0.995)
    fig.savefig(os.path.join(FIG,'fig_partner_heatmap.png')); plt.close(fig)

def fig_models():
    THL=[('parasitology','Parasito-\nlogy–myco-\nlogy'),('pathology','Pathology'),('mentalhealth','Mental\nhealth'),('mch','Maternal\n& child\nhealth')]
    SPEC=[('grav_full','bothamz','Gravity, full corpus (main)','#1a9850','o'),('choice','destamz','Partner choice, Amazonian origins','#2c6db5','s'),
          ('grav_full_pp','bothamz','Gravity, one unit per paper','#7b3294','D'),('grav_noGF','bothamz','Gravity, without French Guiana','#e6862e','^')]
    apply_figure_style(sizes=(9,8,7))
    fig,(a1,a2)=plt.subplots(1,2,figsize=(7.2,3.7),gridspec_kw={'width_ratios':[1,1],'wspace':0.35})
    off=np.linspace(-0.27,0.27,4)
    for i,(t,lab) in enumerate(THL):
        for j,(k,v,sl,c,m) in enumerate(SPEC):
            g=R[t][k].loc[v]; lo,hi=max(g.lo,0.005),min(g.hi,50)
            a1.errorbar(i+off[j],g.IRR,yerr=[[g.IRR-lo],[hi-g.IRR]],fmt=m,color=c,ms=4.5,capsize=1.5,lw=1,label=sl if i==0 else None)
    a1.axhline(1,color='#6B6B6B',lw=0.8,ls='--'); a1.set_yscale('log'); a1.set_ylim(0.005,50)
    a1.set_yticks([0.01,0.1,1,10]); a1.set_yticklabels(['0.01','0.1','1','10']); a1.minorticks_off()
    a1.set_xticks(range(4)); a1.set_xticklabels([l for _,l in THL],fontsize=7)
    a1.set_ylabel('Rate ratio, both territories Amazonian'); a1.set_title('No regional effect once ties are accounted for',fontsize=8)
    a1.legend(loc='upper center',bbox_to_anchor=(0.5,-0.22),ncol=1,fontsize=6.5,frameon=False)
    panel_letter(a1,'a')
    VAR=[('same','Same country','#2c6db5','s'),('col','Former colonial tie','#e6862e','^'),('lang','Shared language','#7b3294','D'),('border','Shared border','#1a9850','o')]
    for i,(t,lab) in enumerate(THL):
        for j,(v,vl,c,m) in enumerate(VAR):
            g=R[t]['grav_full'].loc[v]; lo,hi=max(g.lo,0.05),min(g.hi,200)
            a2.errorbar(i+off[j],g.IRR,yerr=[[g.IRR-lo],[hi-g.IRR]],fmt=m,color=c,ms=4.5,capsize=1.5,lw=1,label=vl if i==0 else None)
    a2.axhline(1,color='#6B6B6B',lw=0.8,ls='--'); a2.set_yscale('log'); a2.set_ylim(0.1,200)
    a2.set_yticks([0.1,1,10,100]); a2.set_yticklabels(['0.1','1','10','100']); a2.minorticks_off()
    a2.set_xticks(range(4)); a2.set_xticklabels([l for _,l in THL],fontsize=7)
    a2.set_ylabel('Rate ratio (main gravity model)'); a2.set_title('Country and colonial ties drive collaboration',fontsize=8)
    a2.legend(loc='upper center',bbox_to_anchor=(0.5,-0.22),ncol=2,fontsize=6.5,frameon=False)
    panel_letter(a2,'b')
    fig.savefig(os.path.join(FIG,'fig_models.png')); plt.close(fig)

def fig_similarity():
    SIM=pickle.load(open(os.path.join(RES,'similarity.pkl'),'rb')); S,C=SIM['S'],SIM['C']
    AB={"BR-AMZ":"BR","PE-AMZ":"PE","CO-AMZ":"CO","EC-AMZ":"EC","BO-AMZ":"BO","VE-AMZ":"VE","GF":"GF","SR":"SR","GY":"GY"}
    UL={"BR-AMZ":"Brazilian Amazonia","GF":"French Guiana","PE-AMZ":"Peruvian Amazonia","SR":"Suriname","GY":"Guyana","VE-AMZ":"Venezuelan Amazonia","CO-AMZ":"Colombian Amazonia","EC-AMZ":"Ecuadorian Amazonia","BO-AMZ":"Bolivian Amazonia"}
    rho=spearmanr(S.sim,S.salton); nz=(S.copapers==0).sum()
    apply_figure_style(sizes=(9,8,7))
    fig,(a1,a2)=plt.subplots(1,2,figsize=(7.2,3.6),gridspec_kw={'width_ratios':[1,1],'wspace':0.85})
    a1.scatter(S.sim,S.salton,s=12+2.5*np.sqrt(S.copapers),color='#1a9850',edgecolor='#222222',lw=0.5,alpha=0.85,zorder=3)
    off={('BR-AMZ','PE-AMZ'):(4,-8)}
    for _,r in S.iterrows():
        if r.salton>0.02: a1.annotate(f"{AB[r.a]}–{AB[r.b]}",(r.sim,r.salton),xytext=off.get((r.a,r.b),(4,2)),textcoords='offset points',fontsize=6.5)
    a1.text(0.0,-0.006,f'{nz} pairs with no co-authored paper',fontsize=6.5,color='#555555')
    a1.text(0.0,0.088,f'Spearman ρ = {rho.statistic:.2f}\np = {rho.pvalue:.2f}, 36 pairs',fontsize=6.5,color='#333333')
    a1.set_xlabel('Similarity of research topics (cosine)'); a1.set_ylabel('Co-authorship intensity (Salton index)')
    a1.set_title('Similar pairs collaborate a little more',fontsize=8)
    a1.set_ylim(-0.009,0.1); a1.set_xlim(-0.03,0.86); panel_letter(a1,'a',dy=1.06)
    C=C.sort_values('mean sim other Amazonian'); y=np.arange(len(C))
    cols=['mean sim other Amazonian','sim own center/metropole','sim US']
    a2.hlines(y,C[cols].min(axis=1),C[cols].max(axis=1),color='#bbbbbb',lw=1,zorder=1)
    a2.scatter(C[cols[0]],y,color='#1a9850',s=22,label='Other Amazonian territories (mean)',zorder=3,marker='o')
    a2.scatter(C[cols[1]],y,color='#2c6db5',s=22,label='Own national center or metropole',zorder=3,marker='s')
    a2.scatter(C[cols[2]],y,color='#e6862e',s=24,label='USA',zorder=3,marker='^')
    a2.set_yticks(y); a2.set_yticklabels([f"{UL[u]} ({n:,})" for u,n in zip(C.unit,C['solo papers'])],fontsize=7)
    a2.set_xlabel('Similarity of research topics (cosine)'); a2.set_xlim(0,1)
    a2.set_title('Topics resemble the center’s more than the neighbors’',fontsize=8)
    a2.legend(loc='upper center',bbox_to_anchor=(0.3,-0.2),fontsize=6.5,frameon=False)
    panel_letter(a2,'b',dx=-0.08,dy=1.06)
    fig.savefig(os.path.join(FIG,'fig_similarity.png')); plt.close(fig)

if __name__=="__main__":
    fig_flows(); fig_heatmap(); fig_models(); fig_similarity(); print("figures written to", FIG)
