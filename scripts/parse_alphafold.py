import os
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS=os.path.join(ROOT,"scripts")
os.chdir(os.path.join(ROOT,"data"))  # outputs are written into data/, next to the inputs
import json, glob, math, re, numpy as np
def parse_cif(path):
    L=open(path).read().split("\n"); cols=[]; rows=[]; inloop=False
    for i,l in enumerate(L):
        if l.startswith("_atom_site."): cols.append(l.strip()[len("_atom_site."):]); continue
        if cols and not l.startswith("_") and not l.startswith("#") and l.strip() and not l.startswith("loop_"):
            toks=l.split()
            if len(toks)>=len(cols): rows.append(dict(zip(cols,toks)))
        elif cols and (l.startswith("#") or l.startswith("loop_")) and rows: break
    out=[]
    for r in rows:
        out.append(dict(grp=r["group_PDB"],el=r["type_symbol"],name=r["label_atom_id"].strip('"'),res=r["label_comp_id"],chain=r["label_asym_id"],
            seq=int(r["label_seq_id"]) if r["label_seq_id"] not in (".","?") else 0,xyz=np.array([float(r["Cartn_x"]),float(r["Cartn_y"]),float(r["Cartn_z"])]),b=float(r["B_iso_or_equiv"])))
    return out
def residues(atoms,chain="A"):
    d={}
    for a in atoms:
        if a["chain"]==chain and a["grp"]=="ATOM": d.setdefault(a["seq"],{})[a["name"]]=a
    return d
def kabsch(P,Q):
    Pc=P-P.mean(0); Qc=Q-Q.mean(0); H=Pc.T@Qc; U,S,Vt=np.linalg.svd(H); d=np.sign(np.linalg.det(Vt.T@U.T))
    D=np.diag([1,1,d]); R=Vt.T@D@U.T; rot=(R@Pc.T).T
    return math.sqrt(((rot-Qc)**2).sum()/len(P))
def dihedral(p0,p1,p2,p3):
    b0=p0-p1;b1=p2-p1;b2=p3-p2;b1/=np.linalg.norm(b1)
    v=b0-(b0@b1)*b1;w=b2-(b2@b1)*b1
    return math.degrees(math.atan2(np.cross(b1,v)@w,v@w))
def rama(res):
    keys=sorted(res); out={}
    for k in keys:
        if k-1 in res and k+1 in res:
            try:
                phi=dihedral(res[k-1]["C"]["xyz"],res[k]["N"]["xyz"],res[k]["CA"]["xyz"],res[k]["C"]["xyz"])
                psi=dihedral(res[k]["N"]["xyz"],res[k]["CA"]["xyz"],res[k]["C"]["xyz"],res[k+1]["N"]["xyz"])
                out[k]=(phi,psi)
            except KeyError: pass
    return out
def region(phi,psi):
    if -180<=phi<=-30 and -120<=psi<=50: return "alpha"
    if -180<=phi<=-40 and (psi>=90 or psi<=-150): return "beta"
    if -100<=phi<=-30 and 50<psi<90: return "ppii"
    if 30<=phi<=100 and -20<=psi<=90: return "left"
    return "outside"
def dssp(res):
    keys=sorted(res); n=len(keys); idx={k:i for i,k in enumerate(keys)}
    N=np.array([res[k]["N"]["xyz"] for k in keys]);C=np.array([res[k]["C"]["xyz"] for k in keys]);O=np.array([res[k]["O"]["xyz"] for k in keys])
    H=np.full((n,3),np.nan)
    for i in range(1,n):
        v=C[i-1]-O[i-1]; H[i]=N[i]+v/np.linalg.norm(v)
    hb=np.zeros((n,n),bool)  # hb[d,a]: NH of d -> CO of a
    for d in range(1,n):
        if res[keys[d]]["N"]["res"]=="PRO": continue
        for a in range(n):
            if abs(a-d)<2: continue
            rON=np.linalg.norm(O[a]-N[d]);rCH=np.linalg.norm(C[a]-H[d]);rOH=np.linalg.norm(O[a]-H[d]);rCN=np.linalg.norm(C[a]-N[d])
            E=0.084*332*(1/rON+1/rCH-1/rOH-1/rCN)
            if E<-0.5: hb[d,a]=True
    ss=["-"]*n
    def turn(nn,i): return i+nn<n and hb[i+nn,i]
    for nn,ch in ((5,"I"),(3,"G"),(4,"H")):
        for i in range(1,n):
            if turn(nn,i-1) and turn(nn,i):
                for j in range(i,min(i+nn,n)):
                    if ss[j]=="-" or ch=="H": ss[j]=ch if (ss[j] in "-" or ch=="H") else ss[j]
    bridged=set()
    for i in range(1,n-1):
        for j in range(i+3,n-1):
            par=(hb[j,i-1] and hb[i+1,j]) or (hb[i,j-1] and hb[j+1,i])
            anti=(hb[i,j] and hb[j,i]) or (hb[i-1,j+1] and hb[j-1,i+1])
            if par or anti: bridged.add(i);bridged.add(j)
    for i in bridged:
        if ss[i]=="-" or ss[i] in "GI":
            ss[i]="E" if ((i-1 in bridged) or (i+1 in bridged)) else "B"
    for i in range(n):
        if ss[i]=="-" and (turn(3,i) or turn(4,i) or turn(5,i)): ss[i]="T"
    return {keys[i]:ss[i] for i in range(n)}
def segs(ss,keys,chars):
    out=[];start=None
    for k in keys:
        if ss[k] in chars:
            if start is None: start=k
            last=k
        else:
            if start is not None: out.append((start,last)); start=None
    if start is not None: out.append((start,last))
    return out
R={}
for tag,d,pref in (("lyz","alphafold_lysozyme","fold_lyz_mature"),("ca2","alphafold_ca2_zn","fold_can2_zn")):
    models={}
    for m in range(5):
        at=parse_cif(f"{d}/{pref}_model_{m}.cif"); res=residues(at)
        summ=json.load(open(f"{d}/{pref}_summary_confidences_{m}.json"))
        pl=np.array([res[k]["CA"]["b"] for k in sorted(res)])
        models[m]=dict(atoms=at,res=res,pl=pl,summ=summ)
    r={"models":{}}
    ca0=lambda m: np.array([models[m]["res"][k]["CA"]["xyz"] for k in sorted(models[m]["res"])])
    for m in range(5):
        pl=models[m]["pl"]; s=models[m]["summ"]
        r["models"][m]=dict(ranking=s["ranking_score"],ptm=s["ptm"],iptm=s["iptm"],mean_plddt=round(float(pl.mean()),2),
           rmsd_to_model0=round(kabsch(ca0(m),ca0(0)),3) if m else 0.0,clash=s["has_clash"])
    pl=models[0]["pl"]; res=models[0]["res"]; keys=sorted(res)
    r["n_res"]=len(keys)
    r["bins"]=dict(vh=round(100*(pl>90).mean(),1),conf=round(100*((pl>70)&(pl<=90)).mean(),1),low=round(100*((pl>50)&(pl<=70)).mean(),1),vl=round(100*(pl<=50).mean(),1))
    r["min_plddt"]=(round(float(pl.min()),1),int(keys[int(pl.argmin())]))
    lowres=[k for k,v in zip(keys,pl) if v<70]; r["below70"]=lowres
    r["plddt_first10"]=[round(float(x),1) for x in pl[:10]]; r["plddt_last10"]=[round(float(x),1) for x in pl[-10:]]
    full=json.load(open(f"{d}/{pref}_full_data_0.json")); pae=np.array(full["pae"]); nres=len(keys)
    prot=pae[:nres,:nres]; r["mean_pae"]=round(float(prot.mean()),2); r["max_pae"]=round(float(prot.max()),2)
    r["pae_frac_lt5"]=round(100*float((prot<5).mean()),1)
    rm=rama(res); reg=[region(*rm[k]) for k in rm if res[k]["CA"]["res"] not in ("GLY","PRO")]
    from collections import Counter
    c=Counter(reg); tot=len(reg); r["rama"]=dict(n=tot,**{k:round(100*v/tot,1) for k,v in c.items()})
    r["rama_outside"]=[(k,res[k]["CA"]["res"],round(rm[k][0]),round(rm[k][1])) for k in rm if res[k]["CA"]["res"] not in ("GLY","PRO") and region(*rm[k])=="outside"]
    ss=dssp(res); r["ss"]="".join(ss[k] for k in keys)
    r["helix"]=segs(ss,keys,"H");r["strand"]=segs(ss,keys,"E");r["g310"]=segs(ss,keys,"G")
    cnt=Counter(ss.values()); r["ss_counts"]=dict(cnt)
    seq="".join({"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}[res[k]["CA"]["res"]] for k in keys)
    r["seq"]=seq
    # key residues
    kr={"lyz":{"Glu35":35,"Asp53":53},"ca2":{"His64":64,"His94":94,"His96":96,"Glu106":106,"His119":119,"Thr199(conv)=198":198}}[tag]
    r["key"]={n:(res[k]["CA"]["res"],round(float(res[k]["CA"]["b"]),1),ss[k]) for n,k in kr.items()}
    # disulfides in lyz
    if tag=="lyz":
        ds=[]
        for a,b in ((6,128),(30,116),(65,81),(77,95)):
            d_=np.linalg.norm(res[a]["SG"]["xyz"]-res[b]["SG"]["xyz"]); ds.append((a,b,round(float(d_),2)))
        r["ss_bonds"]=ds
    if tag=="ca2":
        zn=[a for a in models[0]["atoms"] if a["el"]=="ZN"][0]; r["zn_plddt"]=zn["b"]
        near=[]
        for a in models[0]["atoms"]:
            if a is zn: continue
            dd=np.linalg.norm(a["xyz"]-zn["xyz"])
            if dd<3.0 and a["el"] in("N","O","S"): near.append((a["res"],a["seq"],a["name"],round(float(dd),2)))
        r["zn_near"]=sorted(near,key=lambda x:x[3])
        # zinc across all 5 models
        zs=[]
        for m in range(5):
            atm=models[m]["atoms"]; z=[a for a in atm if a["el"]=="ZN"][0]
            ds_={}
            for h,nm in ((94,"NE2"),(96,"NE2"),(119,"ND1")):
                ds_[h]=round(float(np.linalg.norm(models[m]["res"][h][nm]["xyz"]-z["xyz"])),2)
            zs.append(ds_)
        r["zn_his_dist"]=zs
    # templates
    tj=json.load(open(glob.glob(f"{d}/templates/*query_to_hit.json")[0])); tp=[]
    for i,t in enumerate(tj):
        tat=parse_cif(f"{d}/templates/{pref}_template_hit_{i}_chains_a.cif")
        tres={}
        for a in tat:
            if a["name"]=="CA": tres[a["seq"]]=a
        tkeys=sorted(tres)
        qi=t["queryIndices"]; ti=t["templateIndices"]
        P=[];Q=[]
        for q,tt in zip(qi,ti):
            if q+1 in res and tt<len(tkeys):
                P.append(res[q+1]["CA"]["xyz"]);Q.append(tres[tkeys[tt]]["xyz"])
        tp.append((t["name"].split("_")[-3] if False else tat[0]["chain"], open(f"{d}/templates/{pref}_template_hit_{i}_chains_a.cif").readline().strip(), len(P), round(kabsch(np.array(P),np.array(Q)),3) if len(P)>5 else None))
    r["templates"]=[(open(f"{d}/templates/{pref}_template_hit_{i}_chains_a.cif").readlines()[0].strip()[5:],) for i in range(len(tj))]
    r["tmpl_rmsd"]=[]
    for i,t in enumerate(tj):
        tat=parse_cif(f"{d}/templates/{pref}_template_hit_{i}_chains_a.cif")
        tres={a["seq"]:a for a in tat if a["name"]=="CA"}; tkeys=sorted(tres)
        P=[];Q=[]
        for q,tt in zip(t["queryIndices"],t["templateIndices"]):
            if q+1 in res and tt<len(tkeys): P.append(res[q+1]["CA"]["xyz"]);Q.append(tres[tkeys[tt]]["xyz"])
        r["tmpl_rmsd"].append((open(f"{d}/templates/{pref}_template_hit_{i}_chains_a.cif").readline().strip()[5:],len(P),round(kabsch(np.array(P),np.array(Q)),3) if len(P)>5 else None, t.get("keys",None)))
    R[tag]=r; R[tag]["plddt"]=[float(x) for x in pl]; R[tag]["pae"]=prot.tolist()
json.dump(R,open("af_results.json","w"))
for tag in R:
    r=dict(R[tag]); r.pop("plddt");r.pop("pae"); r.pop("templates",None)
    print("=====",tag); print(json.dumps(r,indent=0,default=str)[:4500])
