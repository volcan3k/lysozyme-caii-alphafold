import os
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS=os.path.join(ROOT,"scripts")
os.chdir(os.path.join(ROOT,"data"))  # outputs are written into data/, next to the inputs
import json
seqs={
"LYZ_mature":"KVFERCELARTLKRLGMDGYRGISLANWMCLAKWESGYNTRATNYNAGDRSTDYGIFQINSRYWCNDGKTPGAVNACHLSCSALLQDNIADAVACAKRVVRDPQGIRAWVAWRNRCQNRDVRQYVQGCGV",
"LYZ_precursor":"MKALIVLGLVLLSVTVQG"+"KVFERCELARTLKRLGMDGYRGISLANWMCLAKWESGYNTRATNYNAGDRSTDYGIFQINSRYWCNDGKTPGAVNACHLSCSALLQDNIADAVACAKRVVRDPQGIRAWVAWRNRCQNRDVRQYVQGCGV",
"CA2":"MSHHWGYGKHNGPEHWHKDFPIAKGERQSPVDIDTHTAKYDPSLKPLSVSYDQATSLRILNNGHAFNVEFDDSQDKAVLKGGPLDGTYRLIQFHFHWGSLDGQGSEHTVDKKKYAAELHLVHWNTKYGDFGKAVQQPDGLAVLGIFLKVGSAKPGLQKVVDVLDSIKTKGKSADFTNFDPRGLLPESLDYWTYPGSLTTPPLLECVTWIVLKEPISVSSEQVLKFRKLNFNGEGEPEELMVDNWRPAQPLKNRQIKASFK"}
# average residue masses (ExPASy ProtParam avg), water 18.01524
M={'A':71.0788,'R':156.1875,'N':114.1038,'D':115.0886,'C':103.1388,'E':129.1155,'Q':128.1307,'G':57.0519,'H':137.1411,'I':113.1594,'L':113.1594,'K':128.1741,'M':131.1926,'F':147.1766,'P':97.1167,'S':87.0782,'T':101.1051,'W':186.2132,'Y':163.1760,'V':99.1326}
KD={'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
# EMBOSS pK set (used by Biopython/ProtParam-like)
pKpos={'K':10.0,'R':12.0,'H':5.98}; pKneg={'D':4.05,'E':4.45,'C':9.0,'Y':10.0}; pKNt,pKCt=8.6,3.6
def charge(s,pH):
    c=1/(1+10**(pH-pKNt))-1/(1+10**(pKCt-pH))
    for a,p in pKpos.items(): c+=s.count(a)/(1+10**(pH-p))
    for a,p in pKneg.items(): c-=s.count(a)/(1+10**(p-pH))
    return c
def pI(s):
    lo,hi=0,14
    for _ in range(100):
        m=(lo+hi)/2
        if charge(s,m)>0: lo=m
        else: hi=m
    return m
out={}
for k,s in seqs.items():
    n=len(s); mw=sum(M[a] for a in s)+18.01524
    comp={a:s.count(a) for a in sorted(M)}
    gravy=sum(KD[a] for a in s)/n
    ali=(comp['A']+2.9*comp['V']+3.9*(comp['I']+comp['L']))/n*100
    W,Y,C=comp['W'],comp['Y'],comp['C']
    e_red=W*5500+Y*1490; e_ox=e_red+(C//2)*125
    neg=comp['D']+comp['E']; pos=comp['R']+comp['K']
    out[k]=dict(length=n,mw=round(mw,1),pI=round(pI(s),2),gravy=round(gravy,3),aliphatic=round(ali,1),
      ext280_reduced=e_red,ext280_cystine=e_ox,neg=neg,pos=pos,cys=C,
      charge_pH7=round(charge(s,7.0),1),comp_pct={a:round(100*v/n,1) for a,v in comp.items()},comp=comp,
      top=sorted(comp.items(),key=lambda x:-x[1])[:5])
print(json.dumps(out,indent=1))
json.dump(out,open('props.json','w'))
