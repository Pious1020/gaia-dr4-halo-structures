"""Blind all-sky search for lines of RR Lyrae in Gaia DR4. Rule fixed 24 December 2026, 01:20 CST, before looking:
G0 18.0-20.9, E(B-V)<1.5, |b|>4; not within 14 deg of the LMC, 9 of the SMC, 3 of M31, 1.5 of M33, 12 of the Sgr core, 1 deg of any known dwarf or globular with RR Lyrae clumps (LVDB list, only stars within 0.5 deg).
Around every star: others within 6 deg; motion chi2 < 9 against that star; magnitude within 0.13 of a line through the star with slope -0.08 to 0.08 mag/deg (step 0.02); 36 angles; strip half-width 0.4 deg.
Expected from |offset| 0.8-4 deg on both sides, same cuts. Score -log10 Poisson, n>=5. Control: positions moved by random 2-4 deg, three times."""
import sys,numpy as np,pandas as pd;sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/darkhi/swarm/dwarfs');import fit_any as F;sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/halo/dwarf');import cands
from astropy.coordinates import SkyCoord;from scipy.spatial import cKDTree;from numba import njit,prange;from math import lgamma,log,exp
W=F.W+'rrl/';x=pd.read_parquet(W+'rrl.parquet').drop_duplicates('source_id').dropna(subset=['pmra','gm']).reset_index(drop=True);g=SkyCoord(x.ra.values,x.dec.values,unit='deg').galactic;x['l'],x['b']=g.l.deg,g.b.deg;x['e']=F.search.ebv(F.maps,x.l.values,x.b.values);x['G0']=x.gm-2.3*x.e;x['Bsgr']=cands.sgr_lat(x.ra.values,x.dec.values)
V=cands.vec(x.ra.values,x.dec.values);bad=(x.e>1.5)|(abs(x.b)<4)|(x.G0<18)|(x.G0>20.9)
for r,d,s in((80.9,-69.8,14),(13.2,-72.8,9),(10.68,41.27,3),(23.46,30.66,1.5),(283.8,-30.5,12)):bad|=V@cands.vec(r,d)>np.cos(np.radians(s))
K=cands.known();T=cKDTree(V);n0=np.zeros(len(x),bool)
for r,d in zip(K.ra,K.dec):
    n=T.query_ball_point(cands.vec(r,d),2*np.sin(np.radians(.5)/2));n0[n]|=len(n)>=4
x=x[~(bad.values|n0)].reset_index(drop=True);print('RR Lyrae used',len(x),flush=True)
@njit
def lsf(k,lam):
    t=-lam+k*log(lam)-lgamma(k+1);s=1.;u=1.
    for j in range(1,300):
        u*=lam/(k+j);s+=u
        if u<1e-12*s:break
    return -(t+log(s))/2.302585
@njit(parallel=True)
def run(ra,de,a,b,ea,eb,G,st,ix):
    n=len(ra);O=np.zeros((n,6));D=np.pi/180
    for i in prange(n):
        q=ix[st[i]:st[i+1]];m=0;X=np.empty(len(q));Y=np.empty(len(q));Z=np.empty(len(q));sd,cd=np.sin(de[i]*D),np.cos(de[i]*D)
        for j in q:
            if j==i:continue
            if (a[j]-a[i])**2/(ea[j]**2+ea[i]**2+.003)+(b[j]-b[i])**2/(eb[j]**2+eb[i]**2+.003)>9 or abs(G[j]-G[i])>.7:continue
            dr=(ra[j]-ra[i])*D;c=sd*np.sin(de[j]*D)+cd*np.cos(de[j]*D)*np.cos(dr);X[m]=np.cos(de[j]*D)*np.sin(dr)/c/D;Y[m]=(cd*np.sin(de[j]*D)-sd*np.cos(de[j]*D)*np.cos(dr))/c/D;Z[m]=G[j]-G[i];m+=1
        if m<4:continue
        for t in range(36):
            c,s=np.cos(t*5*D),np.sin(t*5*D)
            for k in range(-4,5):
                n1=0;n2=0
                for j in range(m):
                    u=X[j]*c+Y[j]*s;v=abs(-X[j]*s+Y[j]*c)
                    if abs(u)>5.5 or abs(Z[j]-k*.02*u)>.13:continue
                    if v<.4:n1+=1
                    elif v>.8 and v<4:n2+=1
                if n1<4:continue
                lam=max((n2+.5)*.4/2.75,.05);z=lsf(n1,lam)
                if z>O[i,0]:O[i,0]=z;O[i,1]=n1+1;O[i,2]=lam;O[i,3]=t*5;O[i,4]=k*.02;O[i,5]=m
    return O
def go(ra,de):
    V=cands.vec(ra,de);T=cKDTree(V);L=T.query_ball_point(V,2*np.sin(np.radians(6.)/2),workers=6);st=np.r_[0,np.cumsum([len(q) for q in L])].astype(np.int64);ix=np.concatenate([np.array(q,np.int64) for q in L]);return run(ra,de,x.pmra.values,x.pmdec.values,x.pmra_error.values,x.pmdec_error.values,x.G0.values,st,ix)
O=go(x.ra.values,x.dec.values);x['S'],x['n'],x['lam'],x['ang'],x['slope']=O[:,0],O[:,1],O[:,2],O[:,3],O[:,4];rng=np.random.default_rng(3);N=[]
def group(p,sm):
    p=p[p.S>=sm].sort_values('S',ascending=False).reset_index(drop=True);V=cands.vec(p.ra.values,p.dec.values);u=np.zeros(len(p),bool);o=[]
    for i in range(len(p)):
        if u[i]:continue
        u|=(V@V[i]>np.cos(np.radians(6)))&(abs(p.G0-p.G0[i])<.6).values;o.append(i)
    return p.iloc[o].reset_index(drop=True)
for _ in range(3):
    t,s=rng.uniform(0,2*np.pi,len(x)),rng.uniform(2,4,len(x));de=np.clip(x.dec.values+s*np.sin(t),-89.5,89.5);o=go((x.ra.values+s*np.cos(t)/np.cos(np.radians(de)))%360,de);N.append(group(x.assign(S=o[:,0]),3.5))
p=group(x,3.5);p.to_csv(W+'lines.csv',index=False);[print('S>=%.1f lines %d, control %s'%(t,(p.S>=t).sum(),[int((z.S>=t).sum()) for z in N])) for t in(3.5,4,4.5,5,6,7,8)]
print(p[['S','n','lam','ang','slope','ra','dec','l','b','Bsgr','G0','pmra','pmdec','pmra_error','metallicity']].head(40).round(2).to_string());print('control best',[z.S.head(4).round(1).tolist() for z in N])
