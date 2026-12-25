"""Lyra group (5 RR Lyrae within 0.33 deg at G0 20.00-20.13): is there a wide, faint galaxy? Field RR Lyrae rate, and an extended fit of giants (r_h free up to 0.7 deg) in 1.4 deg with 12 scrambled controls."""
import sys,numpy as np,pandas as pd;sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/darkhi/swarm/dwarfs');import fit_any as F;from scipy.optimize import minimize;from scipy.stats import gaussian_kde;from astropy.coordinates import SkyCoord
x=pd.read_parquet(F.W+'rrl/rrl.parquet').drop_duplicates('source_id').reset_index(drop=True);ra,de=285.32,27.03;c=np.cos(np.radians(de));r=np.hypot(((x.ra-ra+180)%360-180)*c,x.dec-de);g=SkyCoord(x.ra[r<5].values,x.dec[r<5].values,unit='deg').galactic;y=x[r<5].assign(r=r[r<5],e=F.search.ebv(F.maps,g.l.deg,g.b.deg));y['G0']=y.gm-2.3*y.e
for a,b in((19.6,19.8),(19.8,19.97),(19.97,20.17),(20.17,20.4),(20.4,20.7)):print('G0 %.2f-%.2f: RR Lyrae within 0.35 deg %d, 0.35-1 %d, 1-3 deg %d, 3-5 deg %d'%(a,b,*[(y.G0.between(a,b)&(y.r>=u)&(y.r<v)).sum() for u,v in((0,.35),(.35,1),(1,3),(3,5))]))
k=y[y.G0.between(19.9,20.25)&(y.r<2.2)].sort_values('r');print(k[['ra','dec','gm','G0','pf','p1_o','metallicity','pmra','pmdec','pmra_error','r']].round(2).to_string(index=False))
s=pd.read_parquet(F.W+'D1/R1_wide.parquet');g=SkyCoord(s.ra.values,s.dec.values,unit='deg').galactic;s['e']=F.search.ebv(F.maps,g.l.deg,g.b.deg);s['c0']=s.bp_rp-1.1*s.e;s['G0']=s.g-2.3*s.e;s['X']=(s.ra-ra)*c;s['Y']=s.dec-de;rg,rc=F.search.ridge();M=s.G0-19.65
s=s[(M>-3.2)&(M<1.2)&((abs(s.c0-np.interp(M,rg,rc))<.14)|((M>-.1)&(s.c0<.7)&(s.c0>-.4)))&(np.hypot(s.X,s.Y)<1.4)&(s.g<20.7)];X,Y=s.X.values,s.Y.values;R=1.4;xs=np.linspace(-R,R,57);GX,GY=[v.ravel() for v in np.meshgrid(xs,xs)];ins=np.hypot(GX,GY)<R;GX,GY=GX[ins],GY[ins];cell=(xs[1]-xs[0])**2
def fit(a,b,sa,sb):
    q=np.log(sa*sb);ed=np.quantile(q,[0,.25,.5,.75,1]);pf=np.zeros(len(a));O=np.hypot(X,Y)>.7
    for i in range(4):
        m=(q>=ed[i])&(q<=ed[i+1]);pf[m]=gaussian_kde(np.c_[a[m&O],b[m&O]].T,.25)(np.c_[a[m],b[m]].T)
    def ll(t):
        f=1/(1+np.exp(-t[0]));rh=np.exp(np.clip(t[3],-3.5,-.35));P=lambda u,v:np.exp(-1.68*np.hypot(u-t[1],v-t[2])/rh);S=P(X,Y)/(P(GX,GY).sum()*cell);G=np.exp(-.5*((a-t[4])**2/(sa**2+.0009)+(b-t[5])**2/(sb**2+.0009)))/2/np.pi/np.sqrt((sa**2+.0009)*(sb**2+.0009));return -np.log(f*S*G+(1-f)/(np.pi*R*R)*pf+1e-300).sum()+1e3*max(0,np.hypot(t[1],t[2])-.3)
    z=min((minimize(ll,[np.log(n/len(a)),0,0,np.log(w),-.27,-.21],method='Nelder-Mead',options=dict(maxiter=2000,maxfev=2000,xatol=1e-3,fatol=1e-2)) for n,w in((20,.15),(40,.35))),key=lambda z:z.fun);return 2*(-np.log(pf/np.pi/R**2).sum()-z.fun),z.x,len(a)/(1+np.exp(-z.x[0]))
A=[s[k].values for k in('pmra','pmdec','pmra_error','pmdec_error')];d,t,N=fit(*A);rng=np.random.default_rng(1);C=[]
for _ in range(12):
    o=np.argsort(s.g.values+rng.normal(0,.05,len(s)));u=np.empty(len(s),int)
    for j in range(0,len(o),200):u[o[j:j+200]]=rng.permutation(o[j:j+200])
    C.append(fit(*[v[u] for v in A])[0])
print('giants',len(s),'2dlnL %.1f'%d,'scrambled',np.sort(C)[::-1].round(1),'centre %.2f %.2f r_h %.1f arcmin motion %.2f %.2f members %.0f'%(ra+t[1]/c,de+t[2],np.exp(t[3])*60,t[4],t[5],N))
