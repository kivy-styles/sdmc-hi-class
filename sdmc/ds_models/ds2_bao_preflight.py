"""Fixed-background DESI DR2 Gaussian BAO screen. No growth or CMB fit.
Data: CobayaSampler/bao_data/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_{mean,cov}.txt
Profile a single positive inverse drag ruler. D_M=D_C for DS2 as retained.
Original DS-MODEL deliberately not evaluated without its original trajectory.
"""
import json
import numpy as np
from scipy.integrate import quad
from scipy.stats import chi2
from DS_MODEL2 import build,C,KR

z=np.array([.295,.51,.51,.706,.706,.934,.934,1.321,1.321,1.484,1.484,2.33,2.33])
kinds=['DV','DM','DH','DM','DH','DM','DH','DM','DH','DM','DH','DH','DM']
obs=np.array([7.94167639,13.58758434,21.86294686,17.35069094,19.45534918,21.57563956,17.64149464,27.60085612,14.17602155,30.51190063,12.81699964,8.631545674846294,38.988973961958784])
cov=np.diag([5.78998687e-03,2.83473742e-02,1.83928040e-01,3.23752442e-02,1.11469198e-01,2.61732816e-02,4.04183878e-02,1.05336516e-01,5.04233092e-02,5.83020277e-01,2.68336193e-01,1.02136194e-02,2.82685779e-01])
for i,j,v in [(1,2,-3.26062007e-02),(3,4,-2.37445646e-02),(5,6,-1.12938006e-02),(7,8,-2.90308418e-02),(9,10,-1.95215562e-01),(11,12,-2.31395216e-02)]: cov[i,j]=cov[j,i]=v
W=np.linalg.inv(cov)

def profile(H,breaks=()):
    def distances(zz):
        dm=quad(lambda u:C/H(u),0,zz,points=[x for x in breaks if 0<x<zz],epsabs=1e-8)[0]
        dh=C/H(zz)
        return dict(DM=dm,DH=dh,DV=(zz*dm**2*dh)**(1/3))
    p=np.array([distances(zz)[k] for zz,k in zip(z,kinds)])
    invrd=float(p@W@obs/(p@W@p))
    if invrd<=0: raise ValueError("Nonpositive profiled inverse ruler")
    pred=p*invrd
    res=pred-obs
    ch=float(res@W@res)
    return dict(rd_Mpc=1/invrd,rd_sigma_approx_Mpc=float(np.sqrt(1/(p@W@p))/invrd**2),
                chi2=ch,dof_conditional=12,p_conditional=float(chi2.sf(ch,12)),
                observations=[dict(z=float(zz),kind=k,observed=float(o),predicted=float(v),marginal_pull=float((v-o)/s)) for zz,k,o,v,s in zip(z,kinds,obs,pred,np.sqrt(np.diag(cov)))])

if __name__=="__main__":
    bg,H,_=build()
    h0=68.56858744695782
    kb=10000*.022406369378007947
    kg=10000*.11824151052483357
    def lcdm_H(zz):
        return np.sqrt((kb+kg)*(1+zz)**3+KR*(1+zz)**4+h0*h0-kb-kg-KR)
    print(json.dumps(dict(background=bg,DS_MODEL2=profile(H,(bg["z_reversal"],bg["z_handoff"])),
                          local021_flat_background_control=profile(lcdm_H),
                          DS_MODEL="not evaluated: original constitutive closure unrecovered",
                          CMB="not evaluated: native perturbation and visibility solution required"),indent=2))
