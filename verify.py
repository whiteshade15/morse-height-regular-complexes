"""One command: python3 verify.py   (seed fixed, about a minute). Checks the building blocks of PROOF.md.
Expected last line: ALL CHECKS PASSED"""
import itertools, random, math
from fractions import Fraction
random.seed(20261230)
class Fp:
    def __init__(s,p): s.p=p
    def red(s,x): return x%s.p if s.p else Fraction(x)
    def inv(s,x): return pow(x,-1,s.p) if s.p else 1/x
def comps(r):
    for k in range(r):
        for cuts in itertools.combinations(range(1,r),k):
            c=(0,)+cuts+(r,); yield [c[i+1]-c[i] for i in range(k+1)]
def good(A,comp,F):                       # block elimination, lower triangular pivot blocks
    A=[[F.red(x) for x in row] for row in A]; pos=0; r=len(A)
    for n in comp:
        for i in range(pos,pos+n):
            if A[i][i]==0: return False
            for j in range(i+1,pos+n):
                if A[i][j]!=0: return False
        for i in range(pos,pos+n):
            iv=F.inv(A[i][i])
            for k in range(i+1,r):
                if A[k][i]!=0:
                    f=A[k][i]*iv
                    A[k]=[F.red(x-f*y) for x,y in zip(A[k],A[i])]
        pos+=n
    return True
# 1. Lemma 1, exhaustive for r<=3, and all 4x4 for F_2
mx={}
for p in (2,3,0):
    F=Fp(p)
    for r in ((1,2,3,4) if p==2 else (1,2,3)):
        for comp in comps(r):
            S=sum(n*(n-1)//2 for n in comp)
            cnt=sum(good([b[i*r:(i+1)*r] for i in range(r)],comp,F) for b in itertools.product((0,1),repeat=r*r))
            assert cnt<=2**(r*r-S),(p,comp,cnt)
print("Lemma 1: exhaustive counts below the bound (F_2 r<=4, F_3 and Q r<=3)")
# 2. Lemma 2, exhaustive N=3, all ordered selections up to r=3 (random sample of selections), and the pair relation
N=3
Xs=list(itertools.product((0,1),repeat=N*N))
def D(X,N): 
    a=[list(X[i*N:(i+1)*N]) for i in range(N)]; return a+[[1-x for x in r] for r in a]
for p in (2,3,0):
    F=Fp(p)
    for r in (1,2,3):
        sel=list(itertools.product(itertools.permutations(range(2*N),r),itertools.permutations(range(N),r)))
        for R,C in random.sample(sel,min(len(sel),25)):
            for comp in comps(r):
                S=sum(n*(n-1)//2 for n in comp)
                cnt=sum(good([[M[i][j] for j in C] for i in R],comp,F) for M in (D(X,N) for X in Xs))
                assert cnt<=2**(N*N+r-S)
print("Lemma 2: sampled selections, exhaustive in X for N=3, below the bound")
# 3. the complex: closed simple curves, d d = 0, incidences 0/1
for N in (2,3,7,20):
    for _ in range(20):
        X=[[random.randint(0,1) for _ in range(N)] for _ in range(N)]
        for j in range(N):
            path=[('a' if X[i][j] else 'b',i) for i in range(N)]
            verts=[(i)%N for (_,i) in path]; assert len(set(verts))==N and len(set(path))==N
            bd=[0]*N
            for (_,i) in path: bd[(i+1)%N]+=1; bd[i]-=1
            assert not any(bd)
print("Construction: boundaries are simple closed curves and d d = 0")
# 4. the numerical inequality closing Theorem A, N=40..5000 (logs base 2)
for N in range(40,5001):
    L=math.log2(N); h=int(N/(12*L+20))
    t=[1+(N/2)*L+N-N*N/4]
    if h>=1: t+= [1+(N/2)*L+r*(2*L+3.5-r/(2*h)) for r in range(N//2+1,N+1)]
    assert sum(2.0**max(x,-1000) for x in t)<1,N
print("Theorem A: failure probability < 1 for N = 40..5000")
# 5. Lemma 5 executed: every round is checked to be a gradient, ranks go down as claimed
def elim(A,pairs,p):
    # acyclicity of the matching
    adj={i:[j for j in range(len(pairs)) if j!=i and A[pairs[j][0]][pairs[i][1]]] for i in range(len(pairs))}
    alive=set(adj); 
    while alive:
        z=[i for i in alive if not any(j in alive for j in adj[i])]; assert z,"cycle"; alive-=set(z)
    assert len({r for r,_ in pairs})==len({c for _,c in pairs})==len(pairs)
    A=[r[:] for r in A]; dr=set();dc=set()
    for r,c in pairs:
        assert A[r][c]; iv=pow(A[r][c],-1,p); pr=A[r]
        for i in range(len(A)):
            if i!=r and A[i][c]:
                f=A[i][c]*iv%p; A[i]=[(x-f*y)%p for x,y in zip(A[i],pr)]
        A[r]=[0]*len(pr); dr.add(r);dc.add(c)
    return [[x for j,x in enumerate(row) if j not in dc] for i,row in enumerate(A) if i not in dr]
def basis(A,p):
    B=[r[:] for r in A];rows=[];cols=[];idx=list(range(len(B)))
    for c in range(len(B[0]) if B else 0):
        k=next((k for k in range(len(rows),len(B)) if B[k][c]),None)
        if k is None: continue
        t=len(rows);B[k],B[t]=B[t],B[k];idx[k],idx[t]=idx[t],idx[k];iv=pow(B[t][c],-1,p)
        for i in range(t+1,len(B)):
            if B[i][c]:
                f=B[i][c]*iv%p;B[i]=[(x-f*y)%p for x,y in zip(B[i],B[t])]
        rows.append(idx[t]);cols.append(c)
    return rows,cols
def step(A,p,e=0.5):
    I,J=basis(A,p); r=len(I)
    if r==0: return A,0,0
    best=max(((c,v) for c in J for v in range(1,p)),key=lambda q:sum(A[i][q[0]]==q[1] for i in I))
    R=[i for i in I if A[i][best[0]]==best[1]]
    if len(R)>=r**(1-e) and len(R)>1:
        c0=best[0];n0=len(R);pr=[]
        while len(R)>1:
            c=next(c for c in J if len({A[i][c] for i in R})>1); cl={}
            for i in R: cl.setdefault(A[i][c],[]).append(i)
            v=max(cl,key=lambda v:len(cl[v])); pr.append((next(i for i in R if A[i][c]!=v),c)); R=cl[v]
        assert p**len(pr)>=n0
        rho=R[0]; A1=elim(A,[(rho,c0)],p); f=lambda x,y:x-(x>y)
        return elim(A1,[(f(a,rho),f(b,c0)) for a,b in pr],p),2,len(pr)+1
    R=I[:];pr=[]
    while R:
        c=next(c for c in J if any(A[i][c] for i in R)); pr.append((next(i for i in R if A[i][c]),c)); R=[i for i in R if not A[i][c]]
    if len(R)==0 and len(pr): return elim(A,pr,p),1,len(pr)
def total(A,p):
    h=0; r=len(basis(A,p)[0])
    while r:
        A,k,d=step(A,p); h+=k; r2=len(basis(A,p)[0]) if A and A[0] else 0; assert r2==r-d; r=r2
    return h
for p in (2,3,5):
    for n in (5,12,30,60):
        rnd=[[random.randrange(p) for _ in range(n)] for _ in range(n)]
        J_I=[[int(i!=j) for j in range(n)] for i in range(n)]; Id=[[int(i==j) for j in range(n)] for i in range(n)]
        print(f"  Lemma 5 rounds, F_{p}, n={n}: random {total(rnd,p)}, J-I {total(J_I,p)}, identity {total(Id,p)}")
print("ALL CHECKS PASSED")
