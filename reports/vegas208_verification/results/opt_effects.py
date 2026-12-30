import sys, numpy as np, VegasAfterglow as va
sys.path.insert(0,'/home/claude/repo/vjf/scripts/vegas208_verification')
import test_upstream_time_grid as T
def flux(z, **kw):
    jet=va.PowerLawJet(theta_c=T.THETA_C,E_iso=T.E_ISO,Gamma0=T.axis_gamma_for_core_average(2.0),k_e=2.0,k_g=2.0)
    m=va.Model(jet,va.Medium(rho=T.saved_density),va.Observer(lumi_dist=1e28,z=z,theta_obs=T.THETA_V),
               va.Radiation(eps_e=T.EPS_E,eps_B=T.EPS_B,p=T.P,**kw),resolutions=(0.15,0.5,15.0))
    t=np.geomspace(60,3e6,25); out=[]
    for nu in (1e10,1e14,5e14,1e16,1e18):
        out.append(np.asarray(m.flux_density(t,np.full(t.size,nu)).total))
    return np.array(out)
for z in (0.544, 4.6, 6.3):
    b=flux(z)
    for opt in ({'smooth_fast_to_slow_transition':True},{'cmb_cooling':True}):
        r=flux(z,**opt)/b-1
        print(f"z={z} {list(opt)[0]:32s} max|dF/F| per nu [1e10,1e14,5e14,1e16,1e18]:", np.round(np.max(np.abs(r),axis=1),4), " at t>1e5 s:", np.round(np.max(np.abs(r[:,-8:]),axis=1),4))
