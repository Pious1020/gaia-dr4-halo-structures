"""New objects of arXiv 2612.39517 (names CCATS_*, types o a s) against Gaia DR4 RR Lyrae. Fixed before looking: RR Lyrae within max(0.06, 1.5 x half radius) deg (at most 0.3), motion chi2 < 9 with
the cluster motion (star error + cluster spread + 0.03), G > 14. Expected from the ring 0.5-2.5 deg with the same motion rule. Control: the same objects shifted by 1 deg in four directions."""
import sys,os,numpy as np,pandas as pd;sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/halo/src');sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/halo/dwarf')
from common import q;import search,cands;from astropy.coordinates import SkyCoord;from scipy.stats import poisson;from scipy.spatial import cKDTree;pd.set_option('display.width',240)
W='/Users/piousvir/Documents/math/space/front/darkhi/swarm/dwarfs/';x=pd.read_parquet(W+'rrl/rrl.parquet').drop_duplicates('source_id').dropna(subset=['pmra']).reset_index(drop=True);print('RR Lyrae G>17.5:',len(x))
c=pd.read_csv(W+'ccats_clusters.csv',low_memory=False);c=c[c.name.str.startswith('CCATS')&c.type.isin(['o','a','s'])&(c.smc_lmc.astype(str)=='False')&(c.sagittarius.astype(str)=='False')].reset_index(drop=True);print('objects',len(c))
T=cKDTree(cands.vec(x.ra.values,x.dec.values));ch=lambda t:2*np.sin(np.radians(t)/2)
def run(ra,de):
    V=cands.vec(ra,de);S=np.zeros(len(c));K=np.zeros(len(c),int);I=[[]]*len(c)
    for i in range(len(c)):
        n=np.array(T.query_ball_point(V[i],ch(2.5)),int)
        if not len(n):continue
        w=c.iloc[i];sa=x.pmra_error.values[n]**2+min(w.pmra_std,.15)**2+.0009;sb=x.pmdec_error.values[n]**2+min(w.pmdec_std,.15)**2+.0009;m=(x.pmra.values[n]-w.pmra)**2/sa+(x.pmdec.values[n]-w.pmdec)**2/sb<9;n=n[m];d=np.degrees(2*np.arcsin(np.linalg.norm(cands.vec(x.ra.values[n],x.dec.values[n])-V[i],axis=1)/2));R=min(max(.06,1.5*w.radius_50),.3);k=d<R
        lam=((d>.5).sum()+.5)*R*R/(6.25-.25);K[i]=k.sum();S[i]=-poisson.logsf(K[i]-1,lam)/np.log(10) if K[i] else 0;I[i]=n[k]
    return S,K,I
S,K,I=run(c.ra.values,c.dec.values);c['S'],c['k']=S,K;ctl=[run(c.ra.values+a/np.cos(np.radians(c.dec.values)),np.clip(c.dec.values+b,-89.9,89.9))[0] for a,b in((1,0),(-1,0),(0,1),(0,-1))]
for t in(2,2.5,3,4,5):print('S>=%.1f real %d, shifted mean %.1f'%(t,(S>=t).sum(),np.mean([(z>=t).sum() for z in ctl])))
g=SkyCoord(x.ra.values,x.dec.values,unit='deg').galactic;x['e']=search.ebv(search.dust_maps(),g.l.deg,g.b.deg);x['G0']=x.gm-2.3*x.e;c['RRL']=[' '.join('%.2f(e%.1f)'%(x.G0[j],x.e[j]) for j in i) for i in I];c=c.sort_values('S',ascending=False);c.to_csv(W+'rrl/ccats_rrl.csv',index=False);print(c[['name','type','S','k','significance','n_stars','ra','dec','l','b','pmra','pmdec','radius_50','distance_16','distance_50','distance_84','RRL']].head(40).round(2).to_string(index=False))
