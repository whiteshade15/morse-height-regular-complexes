# Height-3 cases: (a) random general matrices over F_5,F_7,F_3 ; (b) 0/1 matrices over F_2, hill-free random search, raw confirmation
import random,subprocess,collections,time
random.seed(4242);T=time.time();st=collections.Counter()
run=lambda a:subprocess.run([str(x) for x in a],capture_output=True,text=True).stdout
def cmp(kind,p,m,args):
    t=run(['/tmp/tr2',kind,p,m]+args)
    if 'not app' in t: return
    h=int(run(['/tmp/rh',kind,p,m]+args).split()[1]); assert ('YES' in t)==(h<=2),(kind,p,m,args,h,t); st[p,m,'height',h]+=1
for p,n,m,k in ((7,3,3,150),(5,4,4,300),(7,4,4,200),(3,5,5,150),(5,5,5,100),(5,5,4,100),(7,5,4,60)):
    for _ in range(k): cmp('gen',p,m,[random.randrange(p) if random.random()<.8 else 1 for _ in range(n*m)])
print(dict(st),'%.0fs'%(time.time()-T),flush=True)
for m in (6,7,8):
    seen=0;no=[]
    t0=time.time()
    while time.time()-t0<60:
        r=[sum((random.random()<.6)<<j for j in range(m)) for _ in range(m)]
        t=run(['/tmp/tr2','mat',2,m]+r)
        if 'not app' in t: continue
        seen+=1
        if 'NO' in t: no.append(r)
    print('F_2 random invertible',m,'x',m,':',seen,'tested, height>=3:',len(no),no[:3],flush=True)
    for r in no[:3]:
        if m<=7: print('  raw:',run(['timeout','100','/tmp/rh','mat',2,m]+r).strip(),flush=True)
print('all agree %.0fs'%(time.time()-T))
