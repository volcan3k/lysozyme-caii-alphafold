import os
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS=os.path.join(ROOT,"scripts")
os.chdir(os.path.join(ROOT,"data"))  # outputs are written into data/, next to the inputs
import json,glob,numpy as np
exec(open(os.path.join(SCRIPTS,'parse_alphafold.py')).read().split("R={}")[0])
R=json.load(open("af_results.json"))
out={}
for tag,d,pref in (("lyz","alphafold_lysozyme","fold_lyz_mature"),("ca2","alphafold_ca2_zn","fold_can2_zn")):
    at=parse_cif(f"{d}/{pref}_model_0.cif"); res=residues(at)
    tj=json.load(open(glob.glob(f"{d}/templates/*query_to_hit.json")[0])); rows=[]
    for i,t in enumerate(tj):
        f=f"{d}/templates/{pref}_template_hit_{i}_chains_a.cif"; tat=parse_cif(f)
        tres={a["seq"]:a for a in tat if a["name"]=="CA"}
        P=[];Q=[]
        for q,tt in zip(t["queryIndices"],t["templateIndices"]):
            if q+1 in res and (tt+1) in tres: P.append(res[q+1]["CA"]["xyz"]);Q.append(tres[tt+1]["xyz"])
        ident=None
        tid=open(f).readline().strip()[5:]
        rows.append((tid,len(P),round(kabsch(np.array(P),np.array(Q)),3)))
        if i==(2 if tag=="lyz" else 0):
            tr=residues(tat,tat[0]["chain"]); 
            try:
                sst=dssp({k:v for k,v in tr.items() if "N" in v and "C" in v and "O" in v and "CA" in v})
                keys=sorted(sst); out[tag+"_tmpl_ss"]=(tid,"".join(sst[k] for k in keys),min(keys))
            except Exception as e: out[tag+"_tmpl_ss"]=str(e)
    out[tag+"_tmpl"]=rows
    # per-residue deviation model0 vs model1 after superposition (CA II)
    at1=parse_cif(f"{d}/{pref}_model_1.cif"); r1=residues(at1)
    ks=sorted(res); P=np.array([res[k]["CA"]["xyz"] for k in ks]); Q=np.array([r1[k]["CA"]["xyz"] for k in ks])
    Pc=P-P.mean(0);Qc=Q-Q.mean(0);U,S,Vt=np.linalg.svd(Pc.T@Qc);dd=np.sign(np.linalg.det(Vt.T@U.T));Rm=Vt.T@np.diag([1,1,dd])@U.T
    dev=np.linalg.norm((Rm@Pc.T).T-Qc,axis=1); out[tag+"_dev"]=[(int(ks[i]),round(float(dev[i]),2)) for i in np.argsort(-dev)[:8]]
print(json.dumps(out,default=str,indent=0))
a=out["lyz_tmpl_ss"];print(R["lyz"]["ss"]);print(a[1] if isinstance(a,tuple) else a)
a=out["ca2_tmpl_ss"];print(R["ca2"]["ss"]);print(a[1] if isinstance(a,tuple) else a, a[2] if isinstance(a,tuple) else "")
json.dump(out,open("af_extra.json","w"),default=str)
