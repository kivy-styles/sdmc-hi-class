"""Original DS-MODEL: independent native donor-law interface.

Not DS-MODEL2. No q=d_exp/2 closure, no fixed present H or R, no gamma
scan, and no archived sharp-coasting substitution. Original continuous
late constitutive functions are not recovered in the available source.
This module is intentionally fail-closed until they are recovered.
All density variables are in H^2 units (8*pi*G/3 times mass density);
pressures are mass-equivalent in the same units. x=ln(a_J).
"""
import numpy as np
from scipy.integrate import solve_ivp

MODEL = "DS-MODEL"
STATUS = "constitutive_closure_unrecovered; not likelihood tested"
C = 299792.458
DO = np.sqrt(8*np.pi/3)
KB, KR, KG_EARLY = 220.100693, 0.41820524, 1257.114236
ZSTAR_COMPARISON = 1090.2
GYR = 3.085677581491367e19/(365.25*86400*1e9)

def state(x, y):
    """y=(R_s [Mpc], K_g, E), E=p_X-p_v in common H^2 units."""
    a = np.exp(x)
    R, K, E = y[:3]
    b, r, g = KB/a**3, KR/a**4, K/a**3
    if R <= 0 or K < 0:
        raise ValueError("Nonphysical R_s or gravitational inventory")
    v = (DO*C/R)**2
    X = v+E
    H2 = b+r+g+X
    if H2 <= 0:
        raise ValueError("Nonpositive active H_J^2")
    H = np.sqrt(H2)
    d = DO+2*g/H2
    return dict(a=a,R_s=R,K_g=K,E=E,H=H,d=d,p=C*d/(R*H),
                b=b,r=r,g=g,v=v,X=X,d_exp=-E/H2)

def evolve(x_initial, initial_state, donor_current=None, excess_pressure=None,
           x_final=0.0):
    """Require the original physical late closure and actual matching state.

    donor_current(x,s) returns J_g_to_X/H in H^2 units; positive is
    outgoing from gravity. excess_pressure(x,s) returns P_excess.
    Donor pressure P_g=0; sole reciprocal recipient is the scalar excess.
    These are the retained donor-ledger identities, not a fitted transfer law.
    No default values are supplied for unrecovered constitutive functions.
    """
    if donor_current is None or excess_pressure is None:
        raise NotImplementedError("Recover the original DS-MODEL current and excess pressure before forward integration or likelihood testing")
    def rhs(x,y):
        s=state(x,y)
        j=float(donor_current(x,s))
        P=float(excess_pressure(x,s))
        if not np.isfinite(j) or not np.isfinite(P) or j < 0:
            raise ValueError("Invalid outgoing donor current or pressure")
        return [C*s["d"]/s["H"], -s["a"]**3*j,
                j-3*(s["E"]+P), C/(s["a"]*s["H"]), 1/s["H"]]
    result=solve_ivp(rhs,(x_initial,x_final),[*initial_state,0.,0.],
                     rtol=1e-10,atol=1e-9,max_step=.005,dense_output=True)
    if not result.success:
        raise RuntimeError(result.message)
    return result

if __name__=="__main__":
    print(MODEL, STATUS)
    print("Original current/pressure and continuous matching state required.")
    print("Do not report archived sharp-control observables as original DS-MODEL.")
