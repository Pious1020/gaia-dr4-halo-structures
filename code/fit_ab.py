"""Size, motion and member number of groups A and B (and Virgo IV as a check: published r_h 9.1 arcmin, motion -0.29 -1.12, 56 kpc, M_V -3.8).
Likelihood: Plummer + flat field in position; Gaussian motion with star errors + field motion density from the annulus."""
import numpy as np,pandas as pd;from scipy.optimize import minimize;from scipy.stats import gaussian_kde
D='/Users/piousvir/Documents/math/space/front/darkhi/swarm/dwarfs/D1/'
for n,ra,de,p,E,dm in(('cep',322.724,75.337,(.734,.061),.39,18.85),('vel',124.328,-50.979,(.525,-.559),.757,18.35),('gaia',221.558,-5.40,(-.29,-1.12),.07,18.74)):
    x=pd.read_parquet(D+n+'.parquet');x=x[(x.ruwe<1.4)&(abs(x.parallax)<3*x.parallax_error+.05)&x.bp_rp.notna()&(x.g<20.6)&(x.g>16)].copy();c=np.cos(np.radians(de));x['X']=(x.ra-ra)*c;x['Y']=x.dec-de
    x['c0']=x.bp_rp-1.1*E;x['G0']=x.g-2.3*E;x['M']=x.G0-dm;x=x[(np.hypot(x.X,x.Y)<.9)&(x.c0<1.5)&(x.c0>-.4)&(abs(x.pmra-p[0])<2.5)&(abs(x.pmdec-p[1])<2.5)]
    X,Y,a,b,sa,sb=(x[k].values for k in('X','Y','pmra','pmdec','pmra_error','pmdec_error'));F=np.hypot(X,Y)>.35;q=np.log(sa*sb)
    # field motion density in slices of measurement error
    edges=np.quantile(q,[0,.25,.5,.75,1]);pf=np.zeros(len(x))
    for i in range(4):
        s=(q>=edges[i])&(q<=edges[i+1]);pf[s]=gaussian_kde(np.c_[a[s&F],b[s&F]].T,.25)(np.c_[a[s],b[s]].T)
    A=np.pi*.9**2;N=len(x)
    def ll(t,full=False):
        lf,x0,y0,lr,m1,m2=t;f=1/(1+np.exp(-lf));r=np.exp(lr);d2=(X-x0)**2+(Y-y0)**2;S=r*r/np.pi/(r*r+d2)**2/(.81/(.81+r*r));G=np.exp(-.5*((a-m1)**2/(sa**2+.02**2)+(b-m2)**2/(sb**2+.02**2)))/2/np.pi/np.sqrt((sa**2+.02**2)*(sb**2+.02**2));u=f*S*G;v=(1-f)/A*pf
        return u/(u+v) if full else -np.log(u+v+1e-300).sum()
    best=min((minimize(ll,[np.log(k/N),0,0,np.log(r),*p],method='Nelder-Mead',options=dict(maxiter=6000,maxfev=6000,xatol=1e-4,fatol=1e-3)) for k in(15,40) for r in(.05,.12)),key=lambda z:z.fun);t=best.x;null=-np.log(pf/A).sum()
    rng=np.random.default_rng(1);from numpy.random import default_rng
    # errors by random walk
    cur=t.copy();L=best.fun;ch=[];st=np.array([.25,.015,.015,.22,.02,.02])
    for i in range(12000):
        z=cur+st*rng.normal(size=6)*.6;Lz=ll(z) if .01<np.exp(z[3])<.6 else 1e9
        if np.log(rng.random())<L-Lz:cur,L=z,Lz
        if i>2000:ch.append(cur.copy())
    ch=np.array(ch);Nm=N/(1+np.exp(-ch[:,0]));rh=np.exp(ch[:,3])*60;kpc=10**(dm/5-2);print('=====',n,'stars',N,'2 delta lnL %.1f'%(2*(null-best.fun)));o=lambda v:'%.3f +%.3f -%.3f'%(np.median(v),*(np.quantile(v,[.84])-np.median(v)),*(np.median(v)-np.quantile(v,[.16])))
    print('centre',ra+np.median(ch[:,1])/c,de+np.median(ch[:,2]),'members',o(Nm),'r_h arcmin',o(rh),'= pc',o(rh/60*np.pi/180*kpc*1000),'pm',o(ch[:,4]),o(ch[:,5]))
    P=ll(t,True);x['P']=P;m=x[P>.5].sort_values('g');print('likely members',len(m),'sum P %.1f'%P.sum(),'M_G<-1: %d, -1..0: %d, 0..1: %d'%((m.M<-1).sum(),m.M.between(-1,0).sum(),m.M.between(0,1).sum()));print(' '.join('%.2f/%.2f/%.2f'%z for z in zip(m.G0,m.c0,m.P)));m.to_csv(D+n+'_members.csv',index=False)
