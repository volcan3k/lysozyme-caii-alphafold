"""Compares the ChimeraX DSSP assignment of model 0 with the PSIPRED prediction (Tables 9 and 10 of the report).
Three states: helix = H or G (alpha and 3-10 helix), strand = E, coil = everything else."""
import os, re, glob
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.join(ROOT,"data"))
def read_dssp(f):
    d={}
    for l in open(f):
        m=re.match(r'^(\w{3}) /A:(\d+) (.)',l)
        if m: d[int(m.group(2))]=m.group(3).strip() or '-'
    return d
def read_ss2(f): return {int(l.split()[0]):(l.split()[2],max(map(float,l.split()[3:6]))) for l in open(f) if l.strip() and not l.startswith('#')}
def conf_string(f): return ''.join(l.split('Conf:')[1].strip() for l in open(f) if l.startswith('Conf:'))
def tri(c): return 'H' if c in 'HG' else ('E' if c=='E' else 'C')
def segs(d,labs):
    out=[];cur=None
    for i in sorted(d):
        if d[i] in labs:
            if cur and cur[1]==i-1: cur[1]=i
            else: cur=[i,i]; out.append(cur)
    return out
for name,dssp_f,ps_dir in (("Lysozyme C","chimerax_dssp/lysozyme_model0_dssp.txt","psipred/lysozyme"),("Carbonic anhydrase II","chimerax_dssp/ca2_model0_dssp.txt","psipred/ca2")):
    D=read_dssp(dssp_f); P=read_ss2(glob.glob(ps_dir+"/*.ss2")[0]); conf=conf_string(glob.glob(ps_dir+"/*.horiz")[0])
    T={i:tri(D[i]) for i in D}; n=len(D); same=sum(T[i]==P[i][0] for i in D)
    hi=[i for i in D if int(conf[i-1])>=7]
    print("=====",name,n,"residues")
    print("alpha helix (H):",sum(v=='H' for v in D.values()),segs(D,'H'))
    print("3-10 helix (G): ",sum(v=='G' for v in D.values()))
    print("strand (E):     ",sum(v=='E' for v in D.values()),"in",len(segs(D,'E')),"segments")
    print("same label in PSIPRED and model: %d (%.1f%%)"%(same,100*same/n))
    print("  only residues with PSIPRED confidence >= 7: %d of %d (%.1f%%)"%(sum(T[i]==P[i][0] for i in hi),len(hi),100*sum(T[i]==P[i][0] for i in hi)/len(hi)))
    print("helix residues PSIPRED / model:",sum(p[0]=='H' for p in P.values()),"/",sum(t=='H' for t in T.values()))
    print("strand residues PSIPRED / model:",sum(p[0]=='E' for p in P.values()),"/",sum(t=='E' for t in T.values()))
    print("model helix also helix in PSIPRED:",sum(T[i]=='H' and P[i][0]=='H' for i in D))
    print("model strand also strand in PSIPRED:",sum(T[i]=='E' and P[i][0]=='E' for i in D))
