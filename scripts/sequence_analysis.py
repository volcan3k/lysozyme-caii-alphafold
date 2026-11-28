import os
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS=os.path.join(ROOT,"scripts")
os.chdir(os.path.join(ROOT,"data"))  # outputs are written into data/, next to the inputs
import json
exec(open(os.path.join(SCRIPTS,'props.py')).read().split("out={}")[0])
lyz=seqs["LYZ_mature"]; ca=seqs["CA2"]
hew="KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL"
# BLOSUM62
import itertools
b62txt="""A R N D C Q E G H I L K M F P S T W Y V
4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4"""
rows=[r.split() for r in b62txt.split("\n")]; aa=rows[0]
S={}
for i,r in enumerate(rows[1:]):
    for j,v in enumerate(r): S[(aa[i],aa[j])]=int(v)

def nw(a,b,g=-6):
    n,m=len(a),len(b)
    F=[[0]*(m+1) for _ in range(n+1)]
    for i in range(1,n+1):F[i][0]=g*i
    for j in range(1,m+1):F[0][j]=g*j
    for i in range(1,n+1):
        for j in range(1,m+1):
            F[i][j]=max(F[i-1][j-1]+S[(a[i-1],b[j-1])],F[i-1][j]+g,F[i][j-1]+g)
    i,j=n,m;A=B=""
    while i>0 or j>0:
        if i>0 and j>0 and F[i][j]==F[i-1][j-1]+S[(a[i-1],b[j-1])]:
            A=a[i-1]+A;B=b[j-1]+B;i-=1;j-=1
        elif i>0 and F[i][j]==F[i-1][j]+g:
            A=a[i-1]+A;B="-"+B;i-=1
        else:
            A="-"+A;B=b[j-1]+B;j-=1
    return A,B
A,B=nw(lyz,hew)
ident=sum(x==y for x,y in zip(A,B) if x!='-' and y!='-')
pos=sum(S[(x,y)]>0 for x,y in zip(A,B) if x!='-' and y!='-')
L=len(A)
print("LYZ vs HEWL aligned len",L,"identity",ident,round(100*ident/L,1),"%  of 130:",round(100*ident/130,1),"pos",pos)
print(A);print("".join('|' if x==y else ('+' if '-' not in (x,y) and S[(x,y)]>0 else ' ') for x,y in zip(A,B)));print(B)
# functional residues
print("LYZ E35",lyz[34],"D53",lyz[52],"hew E35",hew[34],"hew D52",hew[51], "hew D53",hew[52])
cys=[i+1 for i,c in enumerate(lyz) if c=='C'];print("LYZ Cys",cys)
for n in (6,128,30,116,65,81,77,95): assert lyz[n-1]=='C'
# CA II: UniProt numbering = conventional numbering + 1 above residue 126 (conventional numbering skips 126)
for name,n in dict(His64=64,His94=94,His96=96,Glu106=106,His119=119,Pro30=30,Thr198=198,Pro201=201,Cys205=205).items():
    print(name,"UniProt position",n,"->",ca[n-1],end=" | ")
print()
print("CA2 Cys positions (UniProt):",[i+1 for i,c in enumerate(ca) if c=='C'])
# Kyte-Doolittle windows
def kd(s,w=9):
    h=w//2; return [sum(KD[c] for c in s[max(0,i-h):i+h+1])/len(s[max(0,i-h):i+h+1]) for i in range(len(s))]
import json
json.dump({"lyz":kd(lyz),"ca":kd(ca),"A":A,"B":B,"ident":ident},open("kd.json","w"))
for nm,s in (("lyz",lyz),("ca",ca)):
    k=kd(s); print(nm,"max window",round(max(k),2),"@",k.index(max(k))+1,"min",round(min(k),2),"@",k.index(min(k))+1, "n>1.6:",sum(v>1.6 for v in k))
open("sequences/LYZC_human_P61626_mature.fasta","w").write(">sp|P61626|LYSC_HUMAN Lysozyme C mature chain (res 19-148) OS=Homo sapiens GN=LYZ\n"+lyz+"\n")
open("sequences/LYZC_human_P61626_precursor.fasta","w").write(">sp|P61626|LYSC_HUMAN Lysozyme C precursor OS=Homo sapiens GN=LYZ\n"+seqs["LYZ_precursor"]+"\n")
open("sequences/CA2_human_P00918.fasta","w").write(">sp|P00918|CAH2_HUMAN Carbonic anhydrase 2 OS=Homo sapiens GN=CA2\n"+ca+"\n")
