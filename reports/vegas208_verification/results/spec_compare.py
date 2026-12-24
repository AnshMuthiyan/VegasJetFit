import sys, numpy as np, VegasAfterglow as va
sys.path.insert(0,'/home/claude/repo/vjf/scripts/vegas208_verification')
import test_upstream_time_grid as T
def model(**radkw):
    jet=va.PowerLawJet(theta_c=T.THETA_C,E_iso=T.E_ISO,Gamma0=T.axis_gamma_for_core_average(2.0),k_e=2.0,k_g=2.0)
    try: med=va.Medium(rho=T.saved_density, isotropic=True)
    except TypeError: med=va.Medium(rho=T.saved_density)
    obs=va.Observer(lumi_dist=1e28,z=0.544,theta_obs=T.THETA_V)
    rad=va.Radiation(eps_e=T.EPS_E,eps_B=T.EPS_B,p=T.P,**radkw)
    return va.Model(jet,med,obs,rad,resolutions=(0.15,0.5,15.0))
t=np.array([6.0, 300.,3e3,3e4,3e5]); nus=[1e10,1e14,5e14,1e16,1e18]
for extra in ([{}] + ([{'smooth_fast_to_slow_transition':True},{'smooth_fast_to_slow_transition':False}] if 'vendored' in va.__version__ else [])):
    m=model(**extra)
    out=[]
    for nu in nus:
        f=np.asarray(m.flux_density(t,np.full(t.size,nu)).total)/1e-26
        out.append(f[1:])
    print(va.__version__, extra, np.array2string(np.array(out),precision=4))
