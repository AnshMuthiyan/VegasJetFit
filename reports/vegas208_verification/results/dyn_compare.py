import sys, numpy as np, VegasAfterglow as va
sys.path.insert(0,'/home/claude/repo/vjf/scripts/vegas208_verification')
import test_upstream_time_grid as T
jet=va.TophatJet(theta_c=0.1,E_iso=1e53,Gamma0=300)
med=va.ISM(n_ism=1.0)
obs=va.Observer(lumi_dist=1e28,z=0.0,theta_obs=0.0)
rad=va.Radiation(eps_e=0.1,eps_B=1e-2,p=2.3)
m=va.Model(jet,med,obs,rad,resolutions=(0.15,0.5,15.0))
d=m.details(1e2,1e7)
tsrc=np.asarray(d.t_src)[0,0]; G=np.asarray(d.fwd.Gamma)[0,0]; r=np.asarray(d.fwd.r)[0,0]
for tq in (1e3,1e5,1e7):
    k=np.argmin(abs(np.log(tsrc/tq)))
    print(va.__version__, f"t_src~{tsrc[k]:.3g}  Gamma={G[k]:.4g}  r={r[k]:.4g}")
t=np.array([1e3,1e5]); 
for nu in (1e9,1e14,1e18):
    print(va.__version__, 'ISM tophat onaxis z=0 nu',nu, np.asarray(m.flux_density(t,np.full(2,nu)).total))
for a in ('nu_m','nu_c','Y_c','B','I_nu_max','N_e','nu_a'):
    if hasattr(d.fwd,a):
        x=np.asarray(getattr(d.fwd,a)); print(va.__version__, a, np.array2string(x.reshape(-1)[[0,len(x.reshape(-1))//2]],precision=4))
