# Compare two_round (fast decision "height<=2") with raw_height (raw definition) on many small complexes.
import random,subprocess,sys,collections,time
random.seed(777); T0=time.time(); stat=collections.Counter(); wonly=0
def run(a):
    return subprocess.run(a,capture_output=True,text=True,timeout=300).stdout
def one(kind,p,m,rows,env=None):
    a=[str(x) for x in (p,m,*rows)]
    t=run(['/tmp/tr2',kind]+a)
    if 'not applicable' in t: stat[kind,p,'rankdef']+=1; return
    h=int(run(['/tmp/rh',kind]+a).split()[1]); d='YES' in t
    assert d==(h<=2),(kind,p,m,rows,h,t)
    global wonly
    if d and 'in B^-1 0,' not in t: wonly+=1       # witness found through the inverse branch
    stat[kind,p,len(rows),m,h]+=1
if len(sys.argv)>1:
  for p in (2,3):
    for x in range(8**3): one('kx',p,3,[x&7,x>>3&7,x>>6])          # all K_X, N=3, m=3
    for _ in range(150): one('kx',p,4,[random.randrange(16) for _ in range(3)])
    for _ in range(25): one('kx',p,4,[random.randrange(16) for _ in range(4)])
for p,n,m,k in ((2,4,4,400),(3,4,4,200),(2,5,5,400),(3,5,5,150),(2,6,5,150),(2,6,6,300),(3,6,6,60),(2,7,6,60),(2,7,7,60)):
    for _ in range(k):
        if time.time()-T0>500: break
        w=random.choice((.4,.5,.6,.75)); one('mat',p,m,[sum((random.random()<w)<<j for j in range(m)) for _ in range(n)])
for k in sorted(stat,key=str): print(k,stat[k])
print('all agree; witnesses found only via B^-1:',wonly,'time %.0fs'%(time.time()-T0))
