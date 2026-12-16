"""DS-MODEL2: retained conserved-density, post-reversal signed-work control.

Separate from original DS-MODEL. Classical early constant activation,
archived sharp handoff before reserve reversal, q=d_exp/2 only afterward.
No fixed final H or R; no gamma scan. D_M=D_C diagnostic.
The native CMB perturbations, recombination/drag history and likelihoods
are not implemented here. z*=1090.2 is a common comparison, not a
predicted visibility peak. No growth evaluation.
"""
import json
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

MODEL = "DS-MODEL2"
STATUS = "background_replay; not full CMB or joint likelihood tested"
C=299792.458
DO=np.sqrt(8*np.pi/3)
KB, KG, KR, KPH=220.100693,1257.114236,.41820524,.24729644587144742
CHI, HREF=.002952,72.954
ZSTAR_COMPARISON=1090.2
AMIN=1e-10
GYR=3.085677581491367e19/(365.25*86400*1e9)

def build():
    u0=DO*C*np.sqrt(.25-CHI)/np.sqrt(KR)
    def early(x,u):
        a=np.exp(x)
        S=(KB+KG)*a+KR+CHI*(DO*C/u)**2
        H=np.sqrt(S)/a**2
        d=DO+2*KG*a/S
        p=C*d/(u*np.sqrt(S))
        h=(-3*(KB+KG)*a-4*KR-2*p*CHI*(DO*C/u)**2)/(2*S)
        return H,d,p,h
    es=solve_ivp(lambda x,y:[C*early(x,y[0])[1]/(early(x,y[0])[0]*np.exp(2*x))-2*y[0]],
                 (np.log(AMIN),0),[u0],rtol=1e-10,atol=1e-10,
                 dense_output=True,max_step=.05)
    if not es.success: raise RuntimeError(es.message)
    def er(a): return float(es.sol(np.log(a))[0])*a*a
    def eh(a): return early(np.log(a),er(a)/a**2)
    aj=brentq(lambda a:eh(a)[0]*a-HREF,.1,.8)
    Rj=er(aj)
    w0=2*KG/HREF**2
    def pre(a):
        H=HREF/a
        R=Rj+C/HREF*(DO*(a-aj)+w0*np.log(a/aj))
        V=(DO*C/R)**2
        X=H**2-(KB+KG)/a**3-KR/a**4
        return H,R,V,X
    ac=brentq(lambda a:pre(a)[3]-pre(a)[2],aj,1)
    Hc,Rc,_,_=pre(ac)
    def late_state(x,y):
        a=np.exp(x); H,R=y[:2]; H2=H**2
        b,r,g=KB/a**3/H2,KR/a**4/H2,KG/a**3/H2
        v=(DO*C/R/H)**2; X=1-b-r-g
        e=v-X; d=DO+2*g
        return b,r,g,v,X,e,d,e/2
    def rhs(x,y):
        H,R=y[:2]
        *_,d,q=late_state(x,y)
        return [-H*(1+q),C*d/H,C*np.exp(-x)/H,1/H]
    ls=solve_ivp(rhs,(np.log(ac),0),[Hc,Rc,0,0],rtol=1e-12,
                 atol=1e-10,max_step=.002,dense_output=True)
    if not ls.success: raise RuntimeError(ls.message)
    def H_of_z(z):
        a=1/(1+z)
        if a<AMIN: raise ValueError("redshift outside integrated classical control")
        if a<aj: return eh(a)[0]
        if a<=ac: return HREF/a
        return float(ls.sol(np.log(a))[0])
    def R_of_z(z):
        a=1/(1+z)
        if a<AMIN: raise ValueError("redshift outside integrated classical control")
        if a<aj: return er(a)
        if a<=ac: return pre(a)[1]
        return float(ls.sol(np.log(a))[1])
    def sound_integrand(a):
        H,d,p,h=eh(a); w=d-DO
        stiffness=H*H*w*w/(4*d)
        Pg=H*H*w*w*(d+2*DO)/(12*d*d)*(3+2*h)
        I=KG/a**3+Pg
        Ie=stiffness*I/(stiffness+I)
        return C/(a*a*H*np.sqrt(3*(1+3*(KB/a**3+Ie)/(4*KPH/a**4))))
    ast=1/(1+ZSTAR_COMPARISON)
    rs=quad(sound_integrand,AMIN,ast,epsabs=1e-8)[0]+C*AMIN/np.sqrt(3*(KR+CHI*(DO*C/u0)**2))
    H,R,dl,tl=ls.y[:,-1]
    b,r,g,v,X,e,d,q=late_state(0,ls.y[:,-1])
    DC=quad(lambda a:C/(a*a*eh(a)[0]),ast,aj)[0]+C/HREF*np.log(ac/aj)+dl
    age=(quad(lambda a:1/(a*eh(a)[0]),AMIN,aj,epsabs=1e-12)[0]+(ac-aj)/HREF+tl)*GYR
    results=dict(model=MODEL,status=STATUS,H0=H,R_s_Mpc=R,d=d,
        Omega_b=b,Omega_r=r,Omega_g=g,Omega_v=v,Omega_X=X,d_exp=e,q=q,
        z_handoff=1/aj-1,z_reversal=1/ac-1,zstar_comparison=ZSTAR_COMPARISON,
        rs_Mpc=rs,DC_Mpc=DC,DM_Mpc=DC,theta100=100*rs/DC,age_Gyr=age)
    return results,H_of_z,R_of_z

if __name__=="__main__":
    result,_,_=build()
    print(json.dumps(result,indent=2))
