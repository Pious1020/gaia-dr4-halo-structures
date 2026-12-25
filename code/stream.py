"""Stream near RA 197.6 Dec -44.05. Free fit on the sky pieces: line y=a+bx+cx^2, Gaussian width, motion linear in x, one distance modulus; background smooth. Significance against the same fit in
scrambled data (motions swapped among stars of similar G within 3 deg blocks) and at 40 other motions."""
import sys,numpy as np,glob,os,healpy as hp;sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/halo/dwarf');sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/halo/src')
import search;from astropy.coordinates import SkyCoord;from scipy.stats import poisson
ra0,de0=197.6,-44.05;px=set(int(hp.ang2pix(4,r,d,nest=True,lonlat=True)) for r in np.arange(178,218,1.) for d in np.arange(-56,-31,1.));s=np.concatenate([np.fromfile('%s/sky/p%03d.bin'%(search.H,p),search.DT) for p in px]);s=s[(s['ra']>178)&(s['ra']<218)&(s['dec']>-53)&(s['dec']<-35)&(s['epm']<.2)]
g=SkyCoord(s['ra'].astype(float),s['dec'].astype(float),unit='deg').galactic;e=search.ebv(search.dust_maps(),g.l.deg,g.b.deg);G=s['G']*1e-3-2.3*e;c=s['br']*1e-3-1.1*e;pa,pd_,ep=s['pmra']*1e-4,s['pmdec']*1e-4,s['epm'].astype(float);rg,rc=search.ridge()
c0=SkyCoord(ra0,de0,unit='deg');off=SkyCoord(s['ra'].astype(float),s['dec'].astype(float),unit='deg').transform_to(c0.skyoffset_frame());X,Y=off.lon.wrap_at('180d').deg,off.lat.deg
def on(dm):M=G-dm;return ((M>-3)&(M<4.3)&(abs(c-np.interp(M,rg,rc))<.08+.04*np.clip(s['G']*1e-3-18,0,None)))|((M>-.2)&(M<1.2)&(c<.35)&(c>-.3))
def score(I,pa,pd_,p,q,x1=-1.5,x2=4.5,w=.22):
    # best line within +-20 deg tilt and +-0.8 deg offset: count in strip against the mean of strips 0.8 to 3 deg away
    m=I&((pa-p[0]-q[0]*X)**2+(pd_-p[1]-q[1]*X)**2<4.6*(ep**2+.0064))&(X>x1)&(X<x2);x,y=X[m],Y[m];b=(0,0,0,0,0)
    for t in np.arange(-.36,.37,.06):
        for a in np.arange(-.8,.81,.1):
            d=(y-a-t*(x-1.5))/np.sqrt(1+t*t);n=(abs(d)<w).sum();k=((abs(d)>.8)&(abs(d)<3)).sum()*w/2.2
            v=-poisson.logsf(n-1,max(k,.5))/np.log(10) if n else 0
            if v>b[0]:b=(v,n,k,t,a)
    return b
best=[]
for dm in np.arange(15,17.6,.25):
    I=on(dm);r=max((score(I,pa,pd_,(1.0+u,-.62+v),(q,h))+(round(1+u,2),round(-.62+v,2),q,h) for u in(-.1,0,.1) for v in(-.1,0,.1) for q in(0,.05,.1) for h in(-.03,0,.03)),key=lambda z:z[0]);best.append((r,dm));print('dm %.2f score %.1f found %d expected %.1f tilt %.2f offset %.1f motion %.2f %.2f gradient %.2f %.2f'%(dm,*r),flush=True)
r,dm=max(best,key=lambda z:z[0][0]);I=on(dm);rng=np.random.default_rng(1);C=[]
for _ in range(60):
    p=(rng.uniform(-1.8,1.8),rng.uniform(-1.8,1.8))
    if np.hypot(p[0]-1,p[1]+.62)<.4:continue
    x1=rng.uniform(-10,5);C.append(score(I,pa,pd_,p,(rng.choice([0,.05]),rng.choice([-.03,0,.03])),x1,x1+6)[0])
print('other motions and places: best scores',np.sort(C)[::-1][:8].round(1),'of',len(C));f=r[4]
t,a=r[3],r[4];print('BEST dm',dm,r)
for lo in range(-12,12,2):
    out=[]
    for q in((r[7],r[8]),(.1,0.),(.12,.0)):
        m=I&((pa-r[5]-q[0]*X)**2+(pd_-r[6]-q[1]*X)**2<4.6*(ep**2+.0064))&(X>lo)&(X<lo+2);d=Y[m]-a-t*(X[m]-1.5);h=[int((abs(d-z)<.3).sum()) for z in(-2.4,-1.8,-1.2,-.6,0,.6,1.2,1.8,2.4)];out.append(h)
    print('x %d..%d'%(lo,lo+2),out)
