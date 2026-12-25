"""Blind search for compact groups of RR Lyrae in Gaia DR4. Rule fixed before looking (24 Dec 2026, 00:3x CST):
RR Lyrae with mean G0 (SFD, 2.3 E(B-V)) between 17.5 and 20.9, E(B-V)<1.2, not within 12 deg of the LMC, 7 of the SMC, 5 of M31, 2.5 of M33, 12 of the Sgr core.
For every star: others within R = 0.1, 0.2, 0.35 deg, |dG0| < 0.20, motion difference chi2 < 9 (2 d.o.f., errors of both stars). Expected number from the ring 0.6-4 deg with the same two conditions.
Score = -log10 Poisson P(>=k | expected, floor 0.002). Scrambled control: RR Lyrae moved by random 1.5-3 deg shifts (3 times)."""
import sys,os,numpy as np,pandas as pd;sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/halo/src');sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/halo/dwarf')
from common import q;import search,cands;from astropy.coordinates import SkyCoord;from scipy.spatial import cKDTree;from scipy.stats import poisson
O='/Users/piousvir/Documents/math/space/front/darkhi/swarm/dwarfs/rrl/';f=O+'rrl.parquet'
if not os.path.exists(f):
    L=[]
    for k in range(12):          # by sky pixel: source_id >> 59 is the level-0 HEALPix number
        a,b=k*2**59,(k+1)*2**59-1
        fk=O+'p%02d.parquet'%k
        if os.path.exists(fk):L.append(pd.read_parquet(fk));continue
        for z in range(3):
            try:
                v=q("select source_id,int_average_g as gm,pf,p1_o,metallicity from gaiadr4.vari_rrlyrae where int_average_g>17.5 and source_id between %d and %d"%(a,b));s=q("select g.source_id,g.ra,g.dec,g.pmra,g.pmdec,g.pmra_error,g.pmdec_error,g.ruwe,g.bp_rp from gaiadr4.vari_rrlyrae v join gaiadr4.gaia_source g using (source_id) where v.source_id between %d and %d and v.int_average_g>17.5"%(a,b));w=v.merge(s,on='source_id');w.to_parquet(fk);L.append(w);print(k,len(v),len(s),flush=True);break
            except Exception as e:print(k,'retry',str(e).strip()[:200],flush=True)
    assert len(L)==12;pd.concat(L).to_parquet(f)
x=pd.read_parquet(f).dropna(subset=['pmra','gm']);g=SkyCoord(x.ra.values,x.dec.values,unit='deg').galactic;x['l']=g.l.deg;x['b']=g.b.deg;x['e']=search.ebv(search.dust_maps(),x.l.values,x.b.values);x['G0']=x.gm-2.3*x.e
V=cands.vec(x.ra.values,x.dec.values);bad=np.zeros(len(x),bool)
for r,d,s in((80.9,-69.8,12),(13.2,-72.8,7),(10.68,41.27,5),(23.46,30.66,2.5),(283.8,-30.5,12)):bad|=V@cands.vec(r,d)>np.cos(np.radians(s))
x=x[~bad&(x.e<1.2)&(x.G0>17.5)&(x.G0<20.9)].reset_index(drop=True);print('RR Lyrae used',len(x),flush=True)
def run(ra,de):
    V=cands.vec(ra,de);T=cKDTree(V);G=x.G0.values;a,b,ea,eb_=(x[k].values for k in('pmra','pmdec','pmra_error','pmdec_error'));ch=lambda t:2*np.sin(np.radians(t)/2);S=np.zeros(len(x));K=np.zeros(len(x),int);RR=np.zeros(len(x));LL=np.zeros(len(x))
    big=T.query_ball_point(V,ch(4.),workers=6)
    for i,n in enumerate(big):
        n=np.array(n);n=n[n!=i];
        if not len(n):continue
        ok=(abs(G[n]-G[i])<.2)&((a[n]-a[i])**2/(ea[n]**2+ea[i]**2+.002)+(b[n]-b[i])**2/(eb_[n]**2+eb_[i]**2+.002)<9);n=n[ok];d=np.degrees(2*np.arcsin(np.linalg.norm(V[n]-V[i],axis=1)/2));bg=(d>.6).sum()+.3
        for R in(.1,.2,.35):
            k=(d<R).sum()
            if k:
                lam=max(bg*R*R/(16-.36),.0005);s=-poisson.logsf(k-1,lam)/np.log(10)
                if s>S[i]:S[i],K[i],RR[i],LL[i]=s,k,R,lam
    return S,K,RR,LL
x['S'],x['k'],x['R'],x['lam']=run(x.ra.values,x.dec.values);rng=np.random.default_rng(1);N=[]
for _ in range(3):
    t,s=rng.uniform(0,2*np.pi,len(x)),rng.uniform(1.5,3,len(x));de=np.clip(x.dec.values+s*np.sin(t),-89.9,89.9);ra=(x.ra.values+s*np.cos(t)/np.cos(np.radians(de)))%360;n=run(ra,de);N.append(n[0]);print('scrambled: best',np.sort(n[0])[::-1][:8].round(2),flush=True)
def group(p):
    p=p.sort_values('S',ascending=False).reset_index(drop=True);V=cands.vec(p.ra.values,p.dec.values);u=np.zeros(len(p),bool);o=[]
    for i in range(len(p)):
        if u[i]:continue
        u|=(V@V[i]>np.cos(np.radians(.7)))&(abs(p.G0-p.G0[i])<.5).values;o.append(i)
    return p.iloc[o].reset_index(drop=True)
p=group(x[x.S>2.2]);K=cands.known();KV=cands.vec(K.ra.values,K.dec.values);PV=cands.vec(p.ra.values,p.dec.values);nm=[]
for i in range(len(p)):
    s=np.degrees(np.arccos(np.clip(KV@PV[i],-1,1)));h=np.flatnonzero(s<np.maximum(.4,5*K.rhalf.fillna(2).values/60));nm.append('%s %.2f'%(K.name.values[h[s[h].argmin()]],s[h].min()) if len(h) else '')
p['known']=nm;p['Bsgr']=cands.sgr_lat(p.ra.values,p.dec.values);p.to_csv(O+'groups.csv',index=False);nn=[int((group(x.assign(S=n))[lambda z:z.S>=t]).shape[0]) for t in(3,) for n in N]
for t in(2.5,3,3.5,4,5):print('S>=%.1f groups %d, known %d, unexplained %d'%(t,(p.S>=t).sum(),((p.S>=t)&(p.known!='')).sum(),((p.S>=t)&(p.known=='')).sum()))
print('scrambled groups S>=3:',nn);c=['S','k','R','lam','ra','dec','l','b','Bsgr','G0','pmra','pmdec','metallicity','known'];print(p[p.known!=''][c].head(45).round(3).to_string());print(p[p.known==''][c].head(45).round(3).to_string())
