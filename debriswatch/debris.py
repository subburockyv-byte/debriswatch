"""Space-debris conjunction screening. Usage: python debris.py [catalogue.tle]"""
import sys,json,time,numpy as np
from sgp4.api import Satrec,SatrecArray,WGS72
from scipy.spatial import cKDTree
from scipy.optimize import minimize_scalar
from scipy.stats import ncx2
MU,RE,J2=398600.8,6378.135,0.001082616
JD=2461404.5;HOURS,STEP,LIMIT=3,30,20.0;SIGMA,HBR=0.5,0.02   # km; assumed uncertainty and object size

def synthetic(n=300,seed=1):
    R=np.random.default_rng(seed);out=[]
    for i in range(n):
        a=RE+R.uniform(500,560);s=Satrec()
        s.sgp4init(WGS72,'i',i+1,JD-2433281.5,0,0,0,R.uniform(0,.002),R.uniform(0,6.283),np.radians(R.choice([53,70,82,97.5])+R.normal(0,.4)),R.uniform(0,6.283),np.sqrt(MU/a**3)*60,R.uniform(0,6.283))
        out.append(s)
    return out
def load(path):
    x=[l.rstrip() for l in open(path)]
    return [Satrec.twoline2rv(a,b) for a,b in zip(x,x[1:]) if a.startswith('1 ') and b.startswith('2 ')]
def propagate(sats,t):
    e,r,v=SatrecArray(sats).sgp4(np.full(len(t),JD),np.asarray(t)/86400)
    r[e!=0]=1e9+np.arange(len(sats))[:,None,None].repeat(len(t),1)[e!=0]*1e6
    return r,v
def refine(sats,i,j,t0,w):
    f=lambda t:np.linalg.norm(np.subtract(sats[i].sgp4(JD,t/86400)[1],sats[j].sgp4(JD,t/86400)[1]))
    m=minimize_scalar(f,bounds=(t0-w,t0+w),method='bounded',options={'xatol':.01})
    return float(m.x),float(m.fun)
def unique(events):
    out=[]
    for e in sorted(events):
        if not any(e[:2]==o[:2] and abs(e[2]-o[2])<60 for o in out): out.append(e)
    return [e for e in out if 60<e[2]<HOURS*3600-60]
def screen(sats):
    t=np.arange(0,HOURS*3600+1,STEP);r,_=propagate(sats,t);found=[];cand=0
    radius=LIMIT+15.8*STEP/2          # nothing closing at <15.8 km/s can slip between samples
    for k,tk in enumerate(t):
        for i,j in cKDTree(r[:,k]).query_pairs(radius):
            cand+=1;tca,d=refine(sats,i,j,tk,STEP)
            if d<LIMIT: found.append((i,j,tca,d))
    return unique(found),cand
def brute(sats):
    found=[];i,j=np.triu_indices(len(sats),1)
    for start in range(0,HOURS*3600,600):
        t=np.arange(start-1,start+601);r,_=propagate(sats,t);r=r.astype(np.float32)
        for a in range(len(sats)-1):
            d=np.linalg.norm(r[a+1:]-r[a],axis=2)
            low=(d[:,1:-1]<=d[:,:-2])&(d[:,1:-1]<d[:,2:])&(d[:,1:-1]<LIMIT+8)
            for b,k in zip(*np.nonzero(low)):
                tca,m=refine(sats,a,a+1+b,t[k+1],1.5)
                if m<LIMIT: found.append((a,int(a+1+b),tca,m))
    return unique(found)
def match(a,b): return sum(any(x[:2]==y[:2] and abs(x[2]-y[2])<5 for y in b) for x in a)
def model_error(sats,hours=6,dt=10):
    r,v=propagate(sats,[0]);start=np.hstack([r[:,0],v[:,0]]);out={}
    for name,j in (('two-body',0),('two-body + J2',J2)):
        def f(s):
            p=s[:,:3];n=np.linalg.norm(p,axis=1,keepdims=True);z=(p[:,2:]/n)**2
            k=1.5*j*(RE/n)**2
            acc=-MU*p/n**3*(1+k*(np.hstack([1-5*z,1-5*z,3-5*z])))
            return np.hstack([s[:,3:],acc])
        s=start.copy();out[name]={}
        for step in range(1,hours*3600//dt+1):
            a=f(s);b=f(s+a*dt/2);c=f(s+b*dt/2);d=f(s+c*dt);s=s+dt/6*(a+2*b+2*c+d)
            if step*dt in (3600,10800,21600):
                ref=propagate(sats,[step*dt])[0][:,0];out[name][f'{step*dt//3600} h']=round(float(np.median(np.linalg.norm(s[:,:3]-ref,axis=1))),2)
    return out
if __name__=='__main__':
    sats=load(sys.argv[1]) if len(sys.argv)>1 else synthetic()
    if len(sys.argv)>1: JD=max(s.jdsatepoch+s.jdsatepochF for s in sats);sats=sats[:300]
    t=time.time();found,cand=screen(sats);fast=time.time()-t
    t=time.time();truth=brute(sats);slow=time.time()-t
    ev=[{'a':i,'b':j,'min':round(tc/60,2),'km':round(d,3),'pc':float(ncx2.cdf((HBR/SIGMA)**2,2,(d/SIGMA)**2))} for i,j,tc,d in found]
    res={'source':'TLE file' if len(sys.argv)>1 else 'synthetic catalogue','objects':len(sats),'hours':HOURS,'limit_km':LIMIT,
      'events':sorted(ev,key=lambda e:e['km']),'candidates':cand,'truth':len(truth),
      'recall':round(100*match(truth,found)/max(len(truth),1),2),'precision':round(100*match(found,truth)/max(len(found),1),2),
      'fast_s':round(fast,1),'brute_s':round(slow,1),'error':model_error(sats[:100])}
    pos=propagate(sats,np.arange(0,5400,30))[0]
    json.dump(res,open('results.json','w'),indent=1)
    open('data.js','w').write('D='+json.dumps({**res,'pos':np.round(pos/RE,3).tolist()}))
    print({k:v for k,v in res.items() if k!='events'},len(ev),res['events'][:3])
