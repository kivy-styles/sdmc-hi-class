"""DS-MODEL2 forward background interface; no prescribed coasting interval.
The positive-reserve allocation rate must be provided by the physical closure.
A constant activation is used ONLY in the early-law regression test below.
All density variables in H^2 units; H in km/s/Mpc; R in Mpc; x=ln(a_J).
The active-density constraint and DM=DC are retained diagnostic conventions.
"""
import numpy as np
from scipy.integrate import solve_ivp
C=299792.458
DO=np.sqrt(8*np.pi/3)
KB,KG,KR=220.100693,1257.114236,.41820524
CHI_I=.002952
AMIN=1e-10
GYR=3.085677581491367e19/(365.25*86400*1e9)

def state(x,y):
    a=np.exp(x); R=np.exp(y[0]); chi=y[1]
    b,g,r=KB/a**3,KG/a**3,KR/a**4
    v=(DO*C/R)**2; X=chi*v; H2=b+g+r+X
    if H2<=0: raise ValueError('Nonpositive H_J^2')
    H=np.sqrt(H2); d=DO+2*g/H2; p=C*d/(R*H)
    return dict(a=a,R=R,chi=chi,b=b,g=g,r=r,v=v,X=X,H=H,H2=H2,d=d,p=p,d_exp=(v-X)/H2)

def q_from_rate(s,rate):
    return -1+(3*(s['b']+s['g'])+4*s['r']+2*s['p']*s['X']-s['v']*rate)/(2*s['H2'])

def integrate(allocation_rate=None,a_initial=AMIN,a_final=1.):
    if allocation_rate is None:
        raise NotImplementedError('Supply the native pre-reversal activation equation; no coasting fallback.')
    u0=DO*C*np.sqrt(.25-CHI_I)/np.sqrt(KR)
    y0=[np.log(u0*a_initial**2),CHI_I,0.,0.]
    def rhs(x,y,post=False):
        s=state(x,y)
        if post:
            q=s['d_exp']/2
            rate=(3*(s['b']+s['g'])+4*s['r']+2*s['p']*s['X']-2*(1+q)*s['H2'])/s['v']
        else:
            rate=float(allocation_rate(x,s))
        if not np.isfinite(rate): raise ValueError('Nonfinite allocation rate')
        return [s['p'],rate,C/(s['a']*s['H']),1/s['H']]
    def reversal(x,y): return y[1]-1
    reversal.terminal=True; reversal.direction=1
    early=solve_ivp(rhs,(np.log(a_initial),np.log(a_final)),y0,events=reversal,
                    rtol=2e-10,atol=1e-11,max_step=.02,dense_output=True)
    if not early.success: raise RuntimeError(early.message)
    post=None
    if early.t_events[0].size and early.t[-1]<np.log(a_final):
        post=solve_ivp(lambda x,y:rhs(x,y,True),(early.t[-1],np.log(a_final)),early.y[:,-1],
                       rtol=2e-10,atol=1e-11,max_step=.005,dense_output=True)
        if not post.success: raise RuntimeError(post.message)
    return early,post

if __name__=='__main__':
    # Regression only: reproduce the archived early constant-activation state
    # at the old handoff. This does not select or impose a physical handoff.
    a=1/(1+2.5897245573090606)
    early,post=integrate(lambda x,s:0.,a_final=a)
    s=state(early.t[-1],early.y[:,-1])
    assert post is None
    assert abs(s['H']-261.8847653537547)<1e-5
    assert abs(s['R']-3497.285441411575)<1e-3
    print('Early-law regression passed:',s,'q=',q_from_rate(s,0.))
    # Quantify the activation derivative silently required by imposing q=0.
    rate=(3*(s['b']+s['g'])+4*s['r']+2*s['p']*s['X']-2*s['H2'])/s['v']
    print('Imposed coasting activation derivative:',rate)
    try: integrate()
    except NotImplementedError as e: print('Full run blocked:',e)
