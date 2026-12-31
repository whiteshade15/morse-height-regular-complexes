# Find and verify a 3-round certificate for K_X over F_2, on the full 57-cell Lefschetz complex, from the raw definitions.
import random
X=[12230,9395,29498,11616,22261,6926,11139,2286,11800,18319,4601,24943,23626,26137]; N=14; m=15
cells=[('v',i) for i in range(N)]+[('a',i) for i in range(N)]+[('b',i) for i in range(N)]+[('D',j) for j in range(m)]
bd={c:set() for c in cells}                      # bd[t] = set of facets (F_2)
for i in range(N):
    for s in 'ab': bd[s,i]={('v',i),('v',(i+1)%N)}
    for j in range(m): bd['D',j].add(('a',i) if X[i]>>j&1 else ('b',i))
def ddzero(bd):
    for t in bd:
        z=set()
        for y in bd[t]: z^=bd[y]
        if z: return False
    return True
def cancel(bd,s,t):
    assert s in bd[t]
    bt=bd[t]; return {y:(b^bt if s in b else set(b))-{s,t} for y,b in bd.items() if y not in (s,t)}
def is_gradient(bd,V):                            # V: list of (s,t); no closed regular path
    if len({c for p in V for c in p})!=2*len(V) or any(s not in bd[t] for s,t in V): return False
    up=dict(V); arcs={x:[y for y in bd[x] if up.get(y)!=x]+([up[x]] if x in up else []) for x in bd}
    col={}
    def dfs(v):
        col[v]=1
        for w in arcs[v]:
            if col.get(w)==1 or (w not in col and not dfs(w)): return False
        col[v]=2; return True
    return all(v in col or dfs(v) for v in bd)
def rank(rows):
    r=0; rows=list(rows)
    while rows:
        p=rows.pop()
        if p: r+=1; l=p&-p; rows=[x^p if x&l else x for x in rows]
    return r
print('rank D_2 over F_2 =',rank(X+[x^(2**m-1) for x in X]),' dd=0:',ddzero(bd))
def rand_grad(bd,rng):                            # greedy random gradient in degree 2
    V=[]; Ds=[t for t in bd if t[0]=='D']; rng.shuffle(Ds)
    for t in Ds:
        c=[s for s in bd[t] if s not in {p[0] for p in V}]; rng.shuffle(c)
        # prefer edges with few cofacets
        c.sort(key=lambda s:sum(s in bd[u] for u in Ds)+rng.random()*4)
        for s in c[:6]:
            if is_gradient(bd,V+[(s,t)]): V.append((s,t)); break
    return V
def app(bd,V):
    for s,t in V: bd=cancel(bd,s,t)
    return bd
def collapse(bd):
    V=[]; D=[t for t in bd if t[0]=='D']
    while D:
        for e in bd:
            if e[0] in 'ab':
                c=[t for t in D if e in bd[t]]
                if len(c)==1: V.append((e,c[0])); D.remove(c[0]); break
        else: return None
    return V
rng=random.Random(5); tries=0
while True:
    tries+=1; V1=rand_grad(bd,rng); b1=app(bd,V1); V2=rand_grad(b1,rng); b2=app(b1,V2); V3=collapse(b2)
    if V3 is not None: break
# leftover 13 edges must form a spanning tree; match them with vertices in round 3
used={s for V in (V1,V2,V3) for s,_ in V}; left=[e for e in cells if e[0] in 'ab' and e not in used]
seen={('v',0)}; W=[]; L=left[:]
while L:
    for e in L:
        o=bd[e]-seen
        if len(o)==1: v=o.pop(); W.append((v,e)); seen.add(v); L.remove(e); break
    else: raise SystemExit('not a tree')
V3+=W
print('trial',tries)
b=bd
for k,V in enumerate((V1,V2,V3),1):
    assert is_gradient(b,V); 
    rev=V[::-1]; assert app(b,V)==app(b,rev)      # order independence
    b=app(b,V); assert ddzero(b)
    f=lambda c:f'{c[0]}{c[1]+1}' if c[0] in 'ab' else f'{c[0]}{c[1]}'
    print(f'round {k} ({len(V)} pairs):',' '.join(f'({f(s)},{f(t)})' for s,t in V))
assert all(not x for x in b.values()); print('final complex boundaryless; critical cells:',sorted(b))
print('edges a_i,b_i numbered 1..14, polygons D0..D14, v0..v13')
