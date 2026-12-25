"""Independent telescope: Pan-STARRS1 RR Lyrae (Sesar 2017, J/AJ/153/204). Rule fixed before looking: ab+c score > 0.5 (S3ab or S3c), distance modulus from their own light curves.
Q: strip from RA 327.4 Dec -7.1 to 330.0 +6.4, DM within 0.25 of 20.05, half-width 0.7 deg. L: orbit track, DM within 0.25 of the track. Compare with parallel strips."""
import sys,os,numpy as np,pandas as pd;sys.path.insert(0,'/Users/piousvir/Documents/math/space/front/darkhi/src');from polite import get
src=open('/Users/piousvir/Documents/math/space/front/darkhi/swarm/dwarfs/rrl/rvtest.py').read().split("C=[]")[0];exec(src)
def ps(n,ra,de,r):
    f=F.W+'rrl/ps1_%s.tsv'%n;z=get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':'J/AJ/153/204','-c':'%.4f %+.4f'%(ra,de),'-c.r':r*60,'-c.u':'arcmin','-out.max':'unlimited','-out':'RAJ2000,DEJ2000,S3ab,S3c,DM,Per,<rmag>,E(B-V)'},out=f,timeout=290,tries=3);print(n,z.get('ok'),z.get('error','')[:100])
    L=[l.rstrip('\n').split('\t') for l in open(f) if l.strip() and l[0]!='#'];x=pd.DataFrame(L[3:],columns=L[0]).apply(pd.to_numeric,errors='coerce');x.columns=['ra','dec','ab','c','DM','P','r','E'];return x[(x.ab>.5)|(x.c>.5)]
q=ps('Q',328.7,-1.,16);q['y']=q.dec;q['dx']=(q.ra-(327.75+(q.dec+4.5)*.2))*np.cos(np.radians(q.dec));print('PS1 RR Lyrae in the Q field',len(q),'with DM 19.8-20.3:',q.DM.between(19.8,20.3).sum())
b=np.arange(-9.1,9.2,1.4)
for lo,hi,nm in((-8,-1.5,'Dec -8..-1.5'),(-1.5,7,'Dec -1.5..7')):
    for d0,d1 in((19.8,20.3),(19.2,19.7),(20.3,20.8)):print('  Q',nm,'DM %.1f-%.1f across, 1.4 deg bins (line = middle):'%(d0,d1),np.histogram(q.dx[q.dec.between(lo,hi)&q.DM.between(d0,d1)],b)[0])
print(q[(abs(q.dx)<1.)&q.dec.between(-9,8)&(q.DM>19.6)].sort_values('dec').round(2).to_string(index=False))
l=pd.concat([ps('L1',286,27.5,9),ps('L2',276,18.5,9)]).drop_duplicates(['ra','dec']);l['p1'],l['p2']=ph(l.ra.values,l.dec.values);h=lambda j:np.interp(l.p1,T[0],T[j]);l['d2']=l.p2-h(1);l['dDM']=l.DM-(5*np.log10(h(2))+10);k=(l.p1>-5)&(l.p1<19);b=np.arange(-6.3,6.4,.9)
for d0,d1 in((-.25,.25),(-.9,-.4),(.4,.9)):print('  L DM offset %.2f..%.2f across, 0.9 deg bins (track = middle):'%(d0,d1),np.histogram(l.d2[k&l.dDM.between(d0,d1)],b)[0])
print(l[k&(abs(l.d2)<.8)&(abs(l.dDM)<.35)].sort_values('p1')[['ra','dec','ab','c','DM','P','E','p1','d2','dDM']].round(2).to_string(index=False))
