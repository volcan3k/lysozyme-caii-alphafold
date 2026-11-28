"""Draws Figures 1-4 of the report from the sequences and from af_results.json.
Run parse_alphafold.py and sequence_analysis.py first.
Figures 5-8 are ChimeraX / TM-align screenshots and are not produced by code here."""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from collections import Counter
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); SCRIPTS=os.path.join(ROOT,"scripts")
os.chdir(os.path.join(ROOT,"data"))
exec(open(os.path.join(SCRIPTS,"props.py")).read().split("out={}")[0])   # sequences and the Kyte-Doolittle scale
seqs={"Lysozyme C (130 aa)":seqs["LYZ_mature"],"Carbonic anhydrase II (260 aa)":seqs["CA2"]}
R=json.load(open("af_results.json"))
plt.rcParams.update({"font.family":"serif","font.size":10,"axes.spines.top":False,"axes.spines.right":False})
aa="ACDEFGHIKLMNPQRSTVWY"
# Figure 1: amino acid composition
fig,ax=plt.subplots(figsize=(8.75,4.2)); w=.4; cols=["#1f4e79","#c55a11"]
for k,(n,s) in enumerate(seqs.items()):
    c=Counter(s); ax.bar(np.arange(20)+(k-.5)*w,[100*c[a]/len(s) for a in aa],w,label=n,color=cols[k])
ax.set_xticks(range(20)); ax.set_xticklabels(list(aa)); ax.set_ylabel("Composition (%)"); ax.set_xlabel("Amino acid (one-letter code)")
ax.set_ylim(0,13); ax.legend(loc="lower center",bbox_to_anchor=(.5,1.0),ncol=2,frameon=False)
fig.tight_layout(); fig.savefig("fig1_composition.png",dpi=200); plt.close()
# Figure 2: Kyte-Doolittle hydropathy, windows 9 and 19
def kd(s,w):
    h=w//2; return [sum(KD[c] for c in s[max(0,i-h):i+h+1])/len(s[max(0,i-h):i+h+1]) for i in range(len(s))]
fig,ax=plt.subplots(2,1,figsize=(8.75,5.5))
for a_,(n,s),marks in zip(ax,seqs.items(),({"Glu35":35,"Asp53":53},{"His64":64,"His94":94,"His96":96,"Glu106":106,"His119":119})):
    a_.plot(range(1,len(s)+1),kd(s,9),lw=1.4,label="window 9"); a_.plot(range(1,len(s)+1),kd(s,19),"--",lw=1.4,label="window 19")
    a_.axhline(1.6,color="#888",lw=.6,ls=":"); a_.axhline(0,color="#bbb",lw=.5); a_.set_ylabel("Hydropathy"); a_.set_title(n,loc="left",fontsize=11)
    for j,(m,x) in enumerate(marks.items()): a_.axvline(x,color="#c1121f",lw=.7,alpha=.6); a_.text(x+1,-3.8+0.7*(j%2),m,color="#c1121f",fontsize=9)
    a_.set_ylim(-4.5,4.5)
ax[0].legend(frameon=False,ncol=2,loc="upper right"); ax[1].set_xlabel("Residue position (UniProt numbering)")
fig.tight_layout(); fig.savefig("fig2_hydropathy.png",dpi=200); plt.close()
# Figure 3: pLDDT per residue
fig,ax=plt.subplots(2,1,figsize=(10,5.8))
for a_,tag,t,c,marks in ((ax[0],"lyz","Lysozyme C (mature, 130 aa)","#2a6f97",{"Glu35":35,"Asp53":53}),(ax[1],"ca2","Carbonic anhydrase II (260 aa, with Zn²⁺)","#bc6c25",{"His64":64,"His94":94,"His96":96,"Glu106":106,"His119":119})):
    y=R[tag]["plddt"]; a_.plot(range(1,len(y)+1),y,color=c,lw=1.6)
    for v in (90,70): a_.axhline(v,color="#888",lw=.6,ls="--")
    a_.set_ylim(40,100); a_.set_ylabel("pLDDT"); a_.set_title(t,loc="left",fontsize=11)
    for j,(n,x) in enumerate(marks.items()):
        a_.axvline(x,color="#c1121f",lw=.7,alpha=.6)
        a_.text(x+1.5,44+j*10,n,color="#c1121f",fontsize=10.5,va="bottom",ha="left",bbox=dict(fc="white",ec="none",pad=.5,alpha=.85))
ax[1].set_xlabel("Residue position (UniProt numbering)"); fig.tight_layout(); fig.savefig("fig3_plddt.png",dpi=200); plt.close()
# Figure 4: PAE matrices
fig,ax=plt.subplots(1,2,figsize=(10,4.4))
for a_,tag,t in ((ax[0],"lyz","Lysozyme C"),(ax[1],"ca2","Carbonic anhydrase II")):
    im=a_.imshow(np.array(R[tag]["pae"]),cmap="viridis_r",vmin=0,vmax=30); a_.set_title(t,loc="left",fontsize=11); a_.set_xlabel("Scored residue"); a_.set_ylabel("Aligned residue")
fig.colorbar(im,ax=ax,label="Predicted aligned error (Å)",shrink=.85); fig.savefig("fig4_pae.png",dpi=200,bbox_inches="tight"); plt.close()
print("figures written to data/")
