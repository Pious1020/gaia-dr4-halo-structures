"""Orbit of the Lyra line in a standard Milky Way potential (disc 6.8e10, a 3, b 0.28; bulge 5e9, 1.0; NFW 5.4e11, rs 15.62; no LMC). Data: RR Lyrae positions, brightness, motions; mixture with a flat background.
Free: phi2, distance, two motions, radial velocity at phi1=0. Output: predicted velocity, peri/apocentre, and known systems near the orbit in position, distance and motion."""
import sys,numpy as np,pandas as pd;sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/darkhi/swarm/dwarfs');import fit_any as F;sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/halo/dwarf');import cands
from astropy.coordinates import SkyCoord,Galactocentric,galactocentric_frame_defaults;import astropy.units as u;from numba import njit;from scipy.optimize import minimize
galactocentric_frame_defaults.set('v4.0');GG=4.30091e-6
x=pd.read_parquet(F.W+'rrl/rrl.parquet').drop_duplicates('source_id').dropna(subset=['pmra']).reset_index(drop=True);n=SkyCoord(342.55805667382106*u.deg,-46.650753121463374*u.deg).cartesian.xyz.value;c0=SkyCoord(285.6*u.deg,27.2*u.deg).cartesian.xyz.value;e1=c0-n*(c0@n);e1/=np.linalg.norm(e1);e2=np.cross(n,e1)
def ph(ra,de):V=cands.vec(ra,de);return np.degrees(np.arctan2(V@e2,V@e1)),np.degrees(np.arcsin(V@n))
x['p1'],x['p2']=ph(x.ra.values,x.dec.values);x=x[(x.p1>-4)&(x.p1<21)&(abs(x.p2)<5)].copy();g=SkyCoord(x.ra.values,x.dec.values,unit='deg').galactic;x['e']=F.search.ebv(F.maps,g.l.deg,g.b.deg);x['G0']=x.gm-2.3*x.e;x=x[(x.G0>18.6)&(x.G0<20.7)&(x.e<.6)];print('RR Lyrae in the fit',len(x))
@njit
def orb(w,dt,N):
    o=np.empty((N+1,6));q=w.copy();o[0]=q
    def_a=0.
    def acc(p):
        X,Y,Z=p[0],p[1],p[2];R2=X*X+Y*Y;s=np.sqrt(Z*Z+.0784);D=(R2+(3+s)**2)**1.5;k=-GG*6.8e10/D;r=np.sqrt(R2+Z*Z);b=-GG*5e9/(r*(r+1)**2);h=-GG*5.4e11*(np.log(1+r/15.62)-r/(r+15.62))/r**3;t=b+h
        return np.array([(k+t)*X,(k+t)*Y,(k*(3+s)/s+t)*Z])
    a=acc(q[:3])
    for i in range(N):
        v=q[3:]+.5*dt*a*1.02271;q[:3]=q[:3]+dt*v*1.02271;a=acc(q[:3]);q[3:]=v+.5*dt*a*1.02271;o[i+1]=q
    return o
fr=Galactocentric()
def icrs(t):
    p2,d,m1,m2,rv=t;v=np.cos(np.radians(p2))*e1+np.sin(np.radians(p2))*n;ra,de=np.degrees(np.arctan2(v[1],v[0])),np.degrees(np.arcsin(v[2]));return SkyCoord(ra=ra*u.deg,dec=de*u.deg,distance=d*u.kpc,pm_ra_cosdec=m1*u.mas/u.yr,pm_dec=m2*u.mas/u.yr,radial_velocity=rv*u.km/u.s)
# fast matrix version of the frame change
def cart(sc):
    g=sc.transform_to(fr);return np.r_[g.cartesian.xyz.to_value(u.kpc),g.velocity.d_xyz.to_value(u.km/u.s)]
Z=np.array([cart(SkyCoord(ra=0*u.deg,dec=0*u.deg,distance=1e-9*u.kpc,pm_ra_cosdec=0*u.mas/u.yr,pm_dec=0*u.mas/u.yr,radial_velocity=0*u.km/u.s))]);O=Z[0]
Rm=np.array([(SkyCoord(x=v[0],y=v[1],z=v[2],unit='kpc',representation_type='cartesian').transform_to(fr).cartesian.xyz.to_value(u.kpc)-O[:3]) for v in np.eye(3)]).T
def togal(ra,de,d,m1,m2,rv):
    r,q=np.radians(ra),np.radians(de);U=np.array([np.cos(q)*np.cos(r),np.cos(q)*np.sin(r),np.sin(q)]);A=np.array([-np.sin(r),np.cos(r),0]);B=np.array([-np.sin(q)*np.cos(r),-np.sin(q)*np.sin(r),np.cos(q)]);return np.r_[Rm@(U*d)+O[:3],Rm@(U*rv+4.74047*d*(A*m1+B*m2))+O[3:]]
def tosky(w):
    p=(w[:,:3]-O[:3])@Rm;v=(w[:,3:]-O[3:])@Rm;d=np.linalg.norm(p,axis=1);U=p/d[:,None];ra=np.degrees(np.arctan2(U[:,1],U[:,0]))%360;de=np.degrees(np.arcsin(U[:,2]));r,q=np.radians(ra),np.radians(de);A=np.stack([-np.sin(r),np.cos(r),0*r],1);B=np.stack([-np.sin(q)*np.cos(r),-np.sin(q)*np.sin(r),np.cos(q)],1);return ra,de,d,(v*A).sum(1)/4.74047/d,(v*B).sum(1)/4.74047/d,(v*U).sum(1)
def track(t,T=.6,dt=.002):
    v=np.cos(np.radians(t[0]))*e1+np.sin(np.radians(t[0]))*n;w=togal(np.degrees(np.arctan2(v[1],v[0])),np.degrees(np.arcsin(v[2])),*t[1:]);a=orb(w,dt,int(T/dt));m=w.copy();b=orb(m,-dt,int(T/dt));return np.vstack([b[::-1],a[1:]])
P1,P2,G0=x.p1.values,x.p2.values,x.G0.values
def model(t):
    s=tosky(track(t));p,q=ph(s[0],s[1]);k=(abs(p)<30)&(abs(q)<20);i=np.argsort(p[k]);return [z[k][i] for z in(p,q,5*np.log10(s[2])+10+.45,s[3],s[4],s[5])]
def ll(t,full=False):
    if not(40<t[1]<120 and abs(t[4])<450):return 1e9
    try:p,q,gg,a,b,rv=model(t)
    except Exception:return 1e9
    if len(p)<5 or p.min()>-3 or p.max()<12:return 1e9
    f=lambda y:np.interp(P1,p,y);s2=.35;sg=.09;S=np.exp(-.5*((P2-f(q))/s2)**2)/s2/2.507*np.exp(-.5*((G0-f(gg))/sg)**2)/sg/2.507;ea,eb=np.hypot(x.pmra_error,.06),np.hypot(x.pmdec_error,.06);M=np.exp(-.5*(((x.pmra-f(a))/ea)**2+((x.pmdec-f(b))/eb)**2))/ea/eb/6.283;B=1/10/2.1*np.exp(-.5*(((x.pmra+.6)/1.1)**2+((x.pmdec+.9)/1.2)**2))/1.1/1.2/6.283
    w=.35;L=w*S*M+(1-w)*B;return (w*S*M/L).values if full else -np.log(L).sum()
best=None
for rv in(-250,-150,-50,50,150):
    for d in(80,):
        z=minimize(ll,[.2,d,-.4,-.35,rv],method='Nelder-Mead',options=dict(maxiter=900,maxfev=900,initial_simplex=np.array([[.2,d,-.4,-.35,rv]]+[[.2+(i==0)*.4,d+(i==1)*5,-.4+(i==2)*.1,-.35+(i==3)*.1,rv+(i==4)*60] for i in range(5)])));print('start rv',rv,'-lnL %.1f'%z.fun,z.x.round(3),flush=True)
        if best is None or z.fun<best.fun:best=z
t=best.x;rng=np.random.default_rng(1);cur,L=t.copy(),best.fun;ch=[];st=np.array([.08,1.5,.03,.03,25])
for i in range(5000):
    z=cur+st*rng.normal(size=5)*.7;Lz=ll(z)
    if np.log(rng.random())<L-Lz:cur,L=z,Lz
    if i>1000 and i%4==0:ch.append(cur.copy())
ch=np.array(ch);print('phi2, distance, pmra, pmdec, RV at phi1=0:',np.median(ch,0).round(3),'+-',ch.std(0).round(3));P=ll(t,True);print('members P>0.5:',(P>.5).sum(),'sum P %.1f'%P.sum());x.assign(P=P)[P>.3].sort_values('p1').to_csv(F.W+'rrl/L_members.csv',index=False)
A=[]
for c in ch[::60]:
    w=orb(track(c)[300].copy(),.004,1500);r=np.linalg.norm(w[:,:3],axis=1);A.append((r.min(),r.max(),np.linalg.norm(np.cross(w[0,:3],w[0,3:]))))
A=np.array(A);print('pericentre %.0f +- %.0f, apocentre %.0f +- %.0f kpc'%(np.median(A[:,0]),A[:,0].std(),np.median(A[:,1]),A[:,1].std()))
K=pd.read_csv(F.search.H+'/ref/comb_all.csv');K=K[(K.distance_modulus<21.5)&K.pmra.notna()];KD=10**(K.distance_modulus/5-2);H=[]
for c in ch[::60]:
    s=tosky(track(c,T=3.,dt=.004));V=cands.vec(s[0],s[1]);Q=cands.vec(K.ra.values,K.dec.values)@V.T;D=np.degrees(np.arccos(np.clip(Q,-1,1)));cost=(D/3)**2+((KD.values[:,None]-s[2])/(.1*KD.values[:,None]+2))**2+((K.pmra.values[:,None]-s[3])**2+(K.pmdec.values[:,None]-s[4])**2)/.15**2;H.append(cost.min(1))
H=np.median(np.array(H),0);o=np.argsort(H)[:10];print('known systems closest to the orbit (cost in sigma^2 for 3 deg, 10 percent, 0.15 mas/yr):',[(K.name.values[i],round(float(KD.values[i]),1),round(float(H[i]),1)) for i in o])
s=tosky(track(t,T=1.2));p,q=ph(s[0],s[1]);print('predicted track: ra dec dist pmra pmdec rv');[print('  ',*[round(float(v[i]),2) for v in s]) for i in range(0,len(p),75)]
