# Referee's checks of the lemmas and constants of PROOF.md (own code; exact arithmetic unless said otherwise).
import itertools,random,math
from fractions import Fraction as Q
random.seed(99)
class K:
    def __init__(s,p): s.p=p
    def __call__(s,x): return x%s.p if s.p else Q(x)
    def inv(s,x): return pow(int(x),-1,s.p) if s.p else 1/Q(x)
def schur(M,f,i,j):  # cancel pivot (i,j)
    iv=f.inv(M[i][j]); return [[f(M[a][b]-iv*M[a][j]*M[i][b]) for b in range(len(M[0])) if b!=j] for a in range(len(M)) if a!=i]
def rank(M,p):
    f=K(p);M=[[f(x) for x in r] for r in M];r=0
    while M and M[0]:
        pv=next(((i,j) for i in range(len(M)) for j in range(len(M[0])) if M[i][j]!=0),None)
        if pv is None: break
        M=schur(M,f,*pv);r+=1
    return r
def good(A,comp,p):
    f=K(p);A=[[f(x) for x in r] for r in A]
    for n in comp:
        for i in range(n):
            if A[i][i]==0 or any(A[i][j]!=0 for j in range(i+1,n)): return False
        for _ in range(n): A=schur(A,f,0,0)
    return True
def comps(r):
    if r==0: yield ()
    for k in range(1,r+1):
        for c in comps(r-k): yield (k,)+c
# Lemma 1 ratio count/bound
for p in (2,3,5,0):
    for r in (1,2,3)+((4,) if p in(2,3) else ()):
        w=0
        allA=[[b[i*r:(i+1)*r] for i in range(r)] for b in itertools.product((0,1),repeat=r*r)]
        for c in comps(r):
            n=sum(good(A,c,p) for A in allA); S=sum(k*(k-1)//2 for k in c); assert n<=2**(r*r-S); w=max(w,n/2**(r*r-S))
        print(f'Lemma 1 F_{p or "Q"} r={r}: max count/bound {w:.3f}')
# Lemma 2: exhaustive over ALL ordered selections, N=2, and all unordered row sets x all orders for N=3 r=3 sampled 150
def DX(X,N): a=[X[i*N:(i+1)*N] for i in range(N)]; return a+[tuple(1-x for x in r) for r in a]
for N in (2,3):
    Ds=[DX(b,N) for b in itertools.product((0,1),repeat=N*N)]
    for p in (2,3,0):
        w=0;cnt=0
        for r in range(1,N+1):
            sel=list(itertools.product(itertools.permutations(range(2*N),r),itertools.permutations(range(N),r)))
            if len(sel)>150: sel=random.sample(sel,150)
            for R,C in sel:
                for c in comps(r):
                    n=sum(good([[M[i][j] for j in C] for i in R],c,p) for M in Ds);S=sum(k*(k-1)//2 for k in c)
                    assert n<=2**(N*N+r-S);w=max(w,n/2**(N*N+r-S));cnt+=1
        print(f'Lemma 2 N={N} F_{p or "Q"}: {cnt} selections, max count/bound {w:.3f}')
# two full pairs => singular, in char 2,3,0
for p in (2,3,0):
    for _ in range(200):
        r=random.randint(4,6);rows=[[random.randint(0,1) for _ in range(r)] for _ in range(r-2)]
        rows=[rows[0],[1-x for x in rows[0]],rows[1],[1-x for x in rows[1]]]+rows[2:]; assert rank(rows,p)<r
print('two full pairs {a_i,b_i} always singular: ok (char 2,3,0)')
# Lemma 3 exhaustive N=2,3,4
for N in (2,3,4):
    for p in (2,3,0):
        if N==4 and p!=2: continue
        n=sum(rank(DX(b,N),p)<=N/2 for b in itertools.product((0,1),repeat=N*N)); B=2.0**(N*N+N-N*N/4); assert n<=B
        print(f'Lemma 3 N={N} F_{p or "Q"}: {n} <= {B:.0f}')
# Constants of Theorem A, exact exponents, N=2..4000 : first N from which the union bound is <1 (own evaluation)
def total(N):
    L=math.log2(N);h=int(N/(12*L+20)); ch=1+N/2*L
    if h==0: return 0.0
    ex=[ch+N-N*N/4]+[ch+r*(2*L+3.5-r/(2*h)) for r in range(N//2+1,N+1)]
    return sum(2.0**max(-1000,min(x,1000)) for x in ex)
bad=[N for N in range(2,4001) if total(N)>=1]; print('Theorem A union bound >=1 for N in',bad[:5],'... (empty = none) ; first N with h>=1:',next(N for N in range(2,4001) if N>=12*math.log2(N)+20))
L=math.log2(40);print('N=40 paper form:',80*2**-30+2**(1+20*L+40-400))
def best(N):
    L=math.log2(N);ch=1+N/2*L;h=0
    while True:
        ex=[ch+N-N*N/4]+[ch+r*(2*L+3.5-r/(2*(h+1))) for r in range(N//2+1,N+1)]
        if sum(2.0**max(-1000,min(x,1000)) for x in ex)>=1: return h
        h+=1
for N in (50,75,100,150,200,500,1000): print(f'  N={N}: argument really gives height > {best(N)} (stated floor: {int(N/(12*math.log2(N)+20))}), cells {4*N}')
# Lemma 5 executed literally as written in the paper, on random invertible matrices, several e
def inv_random(r,q,kind):
    while True:
        if kind=='sparse':
            M=[[int(i==j)*random.randrange(1,q) for j in range(r)] for i in range(r)]
            for _ in range(r//2):
                i,j=random.sample(range(r),2) if r>1 else (0,0)
                if i!=j: M[i]=[(x+y)%q for x,y in zip(M[i],M[j])]
        else: M=[[random.randrange(q) for _ in range(r)] for _ in range(r)]
        if rank(M,q)==r: return M
def isgrad(M,pr):
    k=list(pr)
    if len({a for a,_ in k})<len(k) or len({b for _,b in k})<len(k) or any(M[a][b]==0 for a,b in k): return False
    while k:
        z=[p for p in k if all(M[o[0]][p[1]]==0 for o in k if o!=p)]
        if not z: return False
        k=[p for p in k if p not in z]
    return True
def lemma5(B,q,e):
    r=len(B); R=None
    for c0 in range(r):
        for v in range(1,q):
            S=[i for i in range(r) if B[i][c0]==v]
            if len(S)>=r**(1-e)-1e-12: R=S;break
        if R:break
    if R:
        n0=len(R);pr=[]
        while len(R)>1:
            c=next(c for c in range(r) if len({B[i][c] for i in R})>1)
            v=max(range(q),key=lambda v:sum(B[i][c]==v for i in R)); pr.append((next(i for i in R if B[i][c]!=v),c)); R=[i for i in R if B[i][c]==v]
        rho=R[0]; f=K(q); assert q**len(pr)>=n0
        B1=schur(B,f,rho,c0); p2=[(a-(a>rho),b-(b>c0)) for a,b in pr]; assert isgrad(B1,p2)
        d=1+len(pr)
        for t in range(len(p2)):
            a,b=p2[t]; B1=schur(B1,f,a,b); p2=[(x-(x>a),y-(y>b)) for x,y in p2]
        assert (rank(B1,q) if B1 and B1[0] else 0)==r-d; return 1,d
    R=list(range(r));pr=[]
    while R:
        c=next(c for c in range(r) if any(B[i][c] for i in R)); pr.append((next(i for i in R if B[i][c]),c)); R=[i for i in R if not B[i][c]]
    assert isgrad(B,pr); return 2,len(pr)
n=[0,0,0]
for q in (2,3,5):
    for r in (1,2,3,4,5,8,13,24):
        for e in (.05,.3,.5,.8,.95):
            for kind in ('rand','sparse'):
                for _ in range(3):
                    case,d=lemma5(inv_random(r,q,kind),q,e); g=min((1-e)*math.log(r,q),r**e/(q-1)); n[case]+=1; assert d>=max(1,g)-1e-9,(q,r,e,case,d,g)
print('Lemma 5 executed: case 1',n[1],'times, case 2',n[2],'times; bound max(1,g) always met')
print('DONE')
