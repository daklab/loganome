"""Simulation check of the empirical-Bayes OU optimum test (loganome.ou.profile_grid / eb_prior / integrated_stat) on the
real species tree: 22 random tips, heterogeneous true half-lives (20-2000 My), theta 0 or 0.15; compares with the free LRT."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import numpy as np, polars as pl
from multiprocessing import Pool
from scipy.stats import chi2
from loganome import ou
d=pl.read_csv('results/evo/divergence_times.tsv',separator='\t'); T={}
for a,b,m in d.select('species_a','species_b','mya').iter_rows(): T[(a,b)]=T[(b,a)]=m
sp=sorted(set(d['species_a'])|set(d['species_b'])); TT,H=ou.divergence_matrix(sp,T)
def one(seed):
    rng=np.random.default_rng(seed); idx=np.sort(rng.choice(40,22,replace=False)); t=TT[np.ix_(idx,idx)]; n=len(idx)
    s2=rng.uniform(0.001,0.01,n); hl=rng.choice([20,100,400,2000]); th=0.15 if seed%2 else 0.0
    v=0.02*np.exp(rng.normal(0,0.7)); tau2=v*np.exp(rng.normal(np.log(0.2),1.0))  # heterogeneous scale and noise ratio
    y=ou.simulate(t,H,s2,hl,v,tau2,rng,theta=th)
    l1,_,_=ou.profile_grid(y,t,H,s2); l0,v0,t0=ou.profile_grid(y,t,H,s2,theta0=True)
    m1,_=ou.profile_grid2(y,t,H,s2); m0,_=ou.profile_grid2(y,t,H,s2,theta0=True)
    f=ou.fit(y,t,H,s2); g=ou.fit(y,t,H,s2,theta0=True)
    return th, hl, l1, l0, 2*(f['loglik']-g['loglik']), m1, m0
with Pool(32) as p: R=p.map(one, range(2000))
th=np.array([r[0] for r in R]); hl=np.array([r[1] for r in R]); L1=np.array([r[2] for r in R]); L0=np.array([r[3] for r in R]); lrt=np.clip([r[4] for r in R],0,None)
M1=np.array([r[5] for r in R]); M0=np.array([r[6] for r in R]); w2=ou.eb_prior(M1); S2=np.clip(ou.integrated_stat(M1,M0,w2),0,None)
lam2=np.median(S2[th==0])/chi2.ppf(0.5,1); a2=S2/max(lam2,1)
print('2D prior lambda', round(lam2,2), '| fp', np.mean(chi2.sf(a2[th==0],1)<0.05).round(3), 'p<0.001', np.mean(chi2.sf(a2[th==0],1)<0.001).round(4),
      '| power', np.mean(chi2.sf(a2[th>0],1)<0.05).round(2), 'p<0.001', np.mean(chi2.sf(a2[th>0],1)<0.001).round(2))
for h in (20,100,400,2000):
    m0=(th==0)&(hl==h); m1=(th>0)&(hl==h)
    print(f'  2D hl {h:5d}: fp {np.mean(chi2.sf(a2[m0],1)<0.05):.2f} power {np.mean(chi2.sf(a2[m1],1)<0.05):.2f}')
w=ou.eb_prior(L1); print('prior', dict(zip(ou.HL_GRID.astype(int), w.round(3))))
S=np.clip(ou.integrated_stat(L1,L0,w),0,None)
lam=np.median(S[th==0])/chi2.ppf(0.5,1); print('lambda',round(lam,2))
for h in (20,100,400,2000):
    m0=(th==0)&(hl==h); m1=(th>0)&(hl==h)
    print(f'hl {h:5d}: EB fp {np.mean(chi2.sf(S[m0],1)<0.05):.2f} (lambda-adj {np.mean(chi2.sf(S[m0]/max(lam,1),1)<0.05):.2f}) power {np.mean(chi2.sf(S[m1]/max(lam,1),1)<0.05):.2f} | free LRT fp {np.mean(chi2.sf(lrt[m0],1)<0.05):.2f} power {np.mean(chi2.sf(lrt[m1],1)<0.05):.2f}')
print('overall EB fp', np.mean(chi2.sf(S[th==0]/max(lam,1),1)<0.05).round(3), 'p<0.001', np.mean(chi2.sf(S[th==0]/max(lam,1),1)<0.001).round(4), '| power', np.mean(chi2.sf(S[th>0]/max(lam,1),1)<0.05).round(2), 'p<0.001', np.mean(chi2.sf(S[th>0]/max(lam,1),1)<0.001).round(2))
print('free LRT fp', np.mean(chi2.sf(lrt[th==0],1)<0.05).round(3), '| power', np.mean(chi2.sf(lrt[th>0],1)<0.05).round(2), 'p<0.001', np.mean(chi2.sf(lrt[th>0],1)<0.001).round(2))
