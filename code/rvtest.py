import sys,os,time,io,contextlib,numpy as np,pandas as pd
src=open('/Users/piousvir/Documents/math/space/front/darkhi/swarm/dwarfs/rrl/orbit.py').read().split("best=None")[0];exec(src)
sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/halo/src');from common import q
t=np.array([.089,81.29,-.358,-.370,-297.]);s=tosky(track(t,T=1.0));p,pp=ph(s[0],s[1]);k=(p>-9)&(p<24)&(abs(pp)<8);i=np.argsort(p[k]);T=[z[k][i] for z in(p,pp,s[2],s[3],s[4],s[5],s[0],s[1])]
C=[]
for a in np.arange(-7,23,1.7):
    f=lambda j:np.interp(a,T[0],T[j]);C.append((float(f(6)),float(f(7))))
L=[]
from concurrent.futures import ThreadPoolExecutor as TP
def g_(c):
    fn=F.W+'rrl/rv_%.1f.parquet'%c[0]
    for z in range(5):
        if os.path.exists(fn):return pd.read_parquet(fn)
        try:q("select source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,phot_g_mean_mag as g,bp_rp,ruwe,radial_velocity as rv,radial_velocity_error as erv from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',%f,%f,4.0)) and radial_velocity<-150 and parallax<0.12 and abs(pmra+0.5)<1.2 and abs(pmdec+0.6)<1.2"%c).to_parquet(fn)
        except Exception as e:time.sleep(12)
    print('failed',c);return pd.DataFrame()
with TP(3) as e:y=pd.concat(list(e.map(g_,C))).drop_duplicates('source_id')
g=SkyCoord(y.ra.values,y.dec.values,unit='deg').galactic;y['e']=F.search.ebv(F.maps,g.l.deg,g.b.deg);y['p1'],y['p2']=ph(y.ra.values,y.dec.values);y=y[(y.p1>-7)&(y.p1<22)&(y.e<1.2)];h=lambda j:np.interp(y.p1,T[0],T[j]);y['d2']=y.p2-h(1);y['dv']=y.rv-h(5);y['M']=y.g-2.3*y.e-5*np.log10(h(2))-10;y['c0']=y.bp_rp-1.1*y.e
y['pm']=((y.pmra-h(3))**2/(y.pmra_error**2+.0036)+(y.pmdec-h(4))**2/(y.pmdec_error**2+.0036));ok=(y.pm<11.8)&(abs(y.parallax+.02)<3*y.parallax_error+.02)&(y.M>-4)&(y.M<-1.)&(y.c0>1.0)
print('stars with RV < -150:',len(y),'passing motion, parallax, brightness, colour:',ok.sum());z=y[ok];print('rows: distance from track; columns: RV minus prediction in 40 km/s bins from -140 to 140');b=np.arange(-140,141,40)
for u,v in((-3.6,-2.4),(-2.4,-1.2),(-1.2,1.2),(1.2,2.4),(2.4,3.6)):print('  %+.1f..%+.1f'%(u,v),np.histogram(z.dv[(z.d2>=u)&(z.d2<v)],b)[0])
print(z[(abs(z.d2)<1.5)&(abs(z.dv)<70)].sort_values('p1')[['source_id','ra','dec','g','c0','M','pmra','pmdec','rv','erv','dv','d2','p1','parallax','parallax_error','pm']].round(3).to_string(index=False))
