# Over F_3 the same K_X has a two-round elimination: verify the witness of two_round on D_2, and the bases-count shortcut on small cases.
import random,subprocess,itertools
X=[12230,9395,29498,11616,22261,6926,11139,2286,11800,18319,4601,24943,23626,26137];p=3
D={}
for i,x in enumerate(X):
    for j in range(15): D['a%d'%(i+1),j]=x>>j&1; D['b%d'%(i+1),j]=1-(x>>j&1)
rows={r for r,_ in D};cols=set(range(15))
R1='b1 a2 a3 a4 b5 a8 b10 a13'.split();C1=[0,2,3,6,7,9,12,14];R2='a1 b6 a7 a9 b11 a12 a14'.split();C2=[c for c in range(15) if c not in C1]
def match(D,R,C):                       # free-face order -> acyclic perfect matching, returned as a list
    R=set(R);C=set(C);out=[]
    while C:
        r,c=next((r,[c for c in C if D[r,c]]) for r in sorted(R) if sum(D[r,c]!=0 for c in C)==1); out.append((r,c[0]));R.remove(r);C.remove(c[0])
    return out
def acyc(D,V):
    V=list(V)
    while V:
        z=[v for v in V if all(o==v or D[o[0],v[1]]==0 for o in V)]
        if not z: return False
        V=[v for v in V if v not in z]
    return True
for k,(R,C) in enumerate(((R1,C1),(R2,C2)),1):
    V=match(D,R,C); assert acyc(D,V) and len(V)==len(C); print('F_3 round',k,V)
    for s,t in V:
        iv=pow(D[s,t],-1,p); D={(r,c):(D[r,c]-iv*D[s,c]*D[r,t])%p for r,c in D if r!=s and c!=t}
print('remaining degree-2 columns:',len({c for _,c in D}),'=> two rounds suffice over F_3')
import os
random.seed(3)
for _ in range(40):
    N=random.choice((4,5));m=random.choice((N,N+1));x=[str(random.getrandbits(m)) for _ in range(N)]
    a=['/tmp/tr2','kx',random.choice('23'),str(m)]+x
    o=[subprocess.run(a,capture_output=True,text=True,env=e).stdout for e in (os.environ,{**os.environ,'ALLR':'1'})]
    f=lambda s:('YES' in s,'NO' in s,s.split('bases R')[1].split(',')[0] if 'NO' in s else '')
    assert f(o[0])==f(o[1]),(a,o)
print('shortcut on bases = all m-subsets of rows, 40 small cases')
