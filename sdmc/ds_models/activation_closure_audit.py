"""Constitutive closure audit, NOT a new DS model or likelihood fit.

Extend the retained early constant-activation law as a null control, with
no imposed handoff, coasting, endpoint or post-reversal law. This tests
whether the early law alone generates a transition. It does not.
Then show that the continuity equation is redundant if P_X is inferred
from the same Friedmann acceleration equation and Q_X=-Q_g, with exact
conserved gravitational density. No growth or full CMB evaluated.
"""
import json
import numpy as np
from scipy.integrate import solve_ivp, quad
C=299792.458
DO=np.sqrt(8*np.pi/3)
KB,KG,KR,KPH=220.100693,1257.114236,.41820524,.24729644587144742
CHI,AI=.002952,1e-10
GYR=3.085677581491367e19/(365.25*86400*1e9)
U0=DO*C*np.sqrt(.25-CHI)/np.sqrt(KR)
ZSTAR=1090.2
ZH=2.5897245573
def state(x,u):
    a=np.exp(x); R=u*a*a
    S=(KB+KG)*a+KR+CHI*(DO*C/u)**2
    H=np.sqrt(S)/a**2
    g,b,r,v=KG*a/S,KB*a/S,KR/S,(DO*C/u)**2/S
    X=CHI*v; d=DO+2*g; p=C*d/(u*np.sqrt(S))
    q=-1+1.5*(b+g)+2*r+p*X
    Pg=(d-DO)**2*(d+2*DO)/(12*d*d)*(1-2*q)
    return dict(a=a,R=R,H=H,g=g,b=b,r=r,v=v,X=X,d=d,p=p,q=q,Pg=Pg,d_exp=v-X)
def rhs(x,y):
    s=state(x,y[0]); a=s['a']
    return [C*s['d']/(a*a*s['H'])-2*y[0],C/(a*s['H']),1/s['H']]
def run():
    sol=solve_ivp(rhs,(np.log(AI),0),[U0,0,0],rtol=1e-11,atol=1e-11,max_step=.025,dense_output=True)
    if not sol.success: raise RuntimeError(sol.message)
    def at(z):
        x=-np.log1p(z)
        return state(x,sol.sol(x)[0])
    def sound(x):
        s=state(x,sol.sol(x)[0]); a,H,d=s['a'],s['H'],s['d']
        stiff=H*H*(d-DO)**2/(4*d)
        I=KG/a**3+H*H*s['Pg']
        Ie=stiff*I/(stiff+I)
        return C/(a*H*np.sqrt(3*(1+3*(KB/a**3+Ie)/(4*KPH/a**4))))
    xs=-np.log1p(ZSTAR)
    rs=quad(sound,np.log(AI),xs,epsabs=1e-8)[0]+C*AI/np.sqrt(3*(KR+CHI*(DO*C/U0)**2))
    DC=sol.y[1,-1]-sol.sol(xs)[1]
    result=dict(label='constant early activation null control, not DS-MODEL2',
                present=at(0),age_Gyr=sol.y[2,-1]*GYR,
                rs_Mpc=rs,DC_Mpc=DC,DM_Mpc=DC,theta100=100*rs/DC,
                zstar_comparison=ZSTAR,checkpoints=[],rank_audit=[])
    for z in [1090.2,10,ZH,1,.5,.2373,0]:
        s=at(z); result['checkpoints'].append(dict(z=z,**s,chi_prime_q0=2*s['q']/s['v']))
    s=at(ZH)
    for rate in [0,.5,2*s['q']/s['v'],1.5]:
        q=s['q']-.5*s['v']*rate
        Pg=(s['d']-DO)**2*(s['d']+2*DO)/(12*s['d']**2)*(1-2*q)
        Px=(2*q-1-s['r'])/3-Pg
        recovered=(2*s['p']-3)*CHI-3*(Px+Pg)/s['v']
        result['rank_audit'].append(dict(chi_prime=rate,q=q,Pg_over_pcrit=Pg,PX_over_pcrit=Px,recovered_rate=recovered,residual=recovered-rate))
    assert max(abs(row['residual']) for row in result['rank_audit'])<1e-12
    return result
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
