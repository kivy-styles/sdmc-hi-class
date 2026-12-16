"""Conditional strain-free, frozen late300 + D-model action test.
Reference coordinate phi=ln(a_ref) mapped to a radius by D clock along late300
reference with its old cold coefficient (mapping only, no CDM in coupled action).
Neither DS-MODEL nor DS-MODEL2: test whether native evolution preserves their
common conserved early work density. H units late300 H0, M*=1.
"""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp, quad
from scipy.special import expit
from scipy.optimize import brentq
import json
H0=69.71482083084993;c=299792.458;do=np.sqrt(8*np.pi/3)
kb=220.100693/H0**2;kg=1257.114236/H0**2;kr=.41820524/H0**2
br=220.83219194622913/H0**2;gr=1229.9536722293603/H0**2;rr=.417998772/H0**2
# exact archived target prescription; reconstruct coefficients once
x=np.linspace(-24,0,24001); z=np.expm1(-x); a=np.exp(x)
mt=(br+gr)/a**3; rad=rr/a**4; non=mt+rad
ox=1-br-gr-rr
f=.5*(1-np.tanh((x+np.log1p(16.19317622240633))/.5))*(3+rad/non)/18.40625**2
Delta=.024822032167576252*z*np.exp(-z/.25)-.01264704344701022*z*z*np.exp(-z/1.5)
H=np.sqrt((non+ox)*(1+Delta)**2/(1-f)); Hs=CubicSpline(x,np.log(H)); h=Hs(x,1)
X=.5*H*H; rho=H**2-non; pre=-rho-(2*H*H*h+3*mt+4*rad)/3
AF=.02048146490100771;width=.33114133956842123;zc=3.927876388467848
S=expit((x+np.log1p(zc))/width); S1=S*(1-S)/width; S2=S1*(1-2*S)/width
F=np.exp(AF*S); F1=AF*S1*F; F2=F*((AF*S1)**2+AF*S2)
g=-F1/H**2; gs=CubicSpline(x,g);g1=gs(x,1)
D=.05181542627513409+.34231919445927034*S;alphaK=D-6*(F1/F)**2
R=3*rho+2*g1*X**2+6*F1*H**2+3*(F-1)*H**2
P=3*pre+2*g1*X**2-2*X*F2-3*(F-1)*H**2-2*(F-1)*H**2*h-2*F1*H**2*(1+h)
CC=(R+P)/(2*X);k2=(F*alphaK-CC+4*g1*X-6*g*H**2)/(4*X);k1=CC-2*k2*X;V=.5*(R-P)-k2*X**2
fns=[CubicSpline(x,v) for v in [k1,k2,V,g,F]]
mapk=CubicSpline(x,(do+2*gr/a**3/H**2)/H)
# Radius map is fixed independently of new evolution, not a present radius condition
mapint=mapk.antiderivative();Rini=mapk(x[0])/2; Rmap=lambda p: (Rini+mapint(p)-mapint(x[0]))*c/H0
res=3*F*H**2-(3*non+.5*k1*H**2+.75*k2*H**4+V-.5*g1*H**4+3*g*H**4-3*F1*H**2)
print('reference_hamiltonian_max_rel',np.max(np.abs(res/(3*H**2))))
def state(n,phi,u):
 if phi<x[0] or phi>1e-7: raise ValueError('frozen coefficient domain exceeded')
 k,kk,v,gg,ff=[fn(phi) for fn in fns]; kp,kkp,vp,gp,fp=[fn(phi,1) for fn in fns]; gpp=fns[3](phi,2); fpp=fns[4](phi,2)
 m=mapk(phi);mp=mapk(phi,1); d=m*u; w=d-do
 b=kb*np.exp(-3*n);r=kr*np.exp(-4*n)
 aH=3*(ff-w/2); bH=3*fp*u-3*gg*u**3; rhs=3*(b+r)+.5*k*u*u+(.75*kk-.5*gp)*u**4+v
 disc=bH*bH+4*aH*rhs
 if aH<=0 or disc<=0 or rhs<=0 or d<=0: raise ValueError(f'no positive regular Hamiltonian root: n={n}, phi={phi}, d={d}, aH={aH}, rhs={rhs}')
 HH=2*rhs/(bH+np.sqrt(disc))
 A=w*w/(12*d);Ad=(1-do**2/d**2)/12;Add=do**2/(6*d**3)
 B=-3*ff+9*A;Bu=9*Ad*m;Buu=9*Add*m*m;Bp=-3*fp+9*Ad*mp*u;Bup=9*(Add*mp*u*m+Ad*mp)
 J=-3*fp*u+gg*u**3;Ju=-3*fp+3*gg*u*u;Juu=6*gg*u;Jp=-3*fpp*u+gp*u**3;Jup=-3*fpp+3*gp*u*u
 T=.25*kk-gp/6;Tp=.25*kkp-gpp/6
 K=.5*k*u*u+T*u**4-v;Ku=k*u+4*T*u**3;Kuu=k+12*T*u*u;Kp=.5*kp*u*u+Tp*u**4-vp;Kup=kp*u+4*Tp*u**3
 l=HH*HH*B+HH*J+K
 lH=2*HH*B+J;lu=HH*HH*Bu+HH*Ju+Ku
 mat=np.array([[2*B,2*HH*Bu+Ju],[2*HH*Bu+Ju,HH*HH*Buu+HH*Juu+Kuu]])
 rhs2=np.array([3*l+3*r-3*HH*lH-u*(2*HH*Bp+Jp),HH*HH*Bp+HH*Jp+Kp-3*HH*lu-u*(HH*HH*Bup+HH*Jup+Kup)])
 Hd,ud=np.linalg.solve(mat,rhs2);dd=mp*u*u+m*ud
 Pg=-(3*HH*HH+2*Hd)*A/(HH*HH)-2*Ad*dd/HH
 Og=w/2; Kg=Og*HH**2*np.exp(3*n)*H0**2
 h=Hd/HH**2;q=-1-h; kgprime=2*h+3+dd/(HH*w) if w else np.nan
 XJ=3*ff*HH**2-3*(b+r)-3*HH**2*Og
 radius=Rmap(phi); Vbare=(do*c/(radius*H0))**2
 return dict(n=n,z=np.expm1(-n),phi=phi,u=u,H=HH*H0,R=radius,d=d,q=q,Kg=Kg,Kg_logprime=kgprime,Omega_g=Og,Pg_over_pcrit=Pg,chi_J=XJ/(3*Vbare),d_exp_geom=(Vbare-(HH**2-b-r-Og*HH**2))/HH**2,det=np.linalg.det(mat),phi_prime=u/HH,logu_prime=ud/(HH*u))
# Start on early retained DS depth law, solve Hamiltonian rather than force H
from DS_MODEL2_continuous import integrate as ds_integrate,state as ds_state
ni=-np.log(1e6);early,_=ds_integrate(lambda n,s:0,a_final=np.exp(ni)); ds=ds_state(ni,early.y[:,-1])
phi=brentq(lambda p:Rmap(p)-ds['R'],x[0],0);u=ds['d']/mapk(phi)
ini=state(ni,phi,u)
print('initial DS', {k:ds[k] for k in ['R','H','d','chi','q' ] if k in ds});print('initial combined',ini)
def fun(n,y):
 s=state(n,y[0],np.exp(y[1]));return [s['phi_prime'],s['logu_prime']]
sol=solve_ivp(fun,(ni,0),[phi,np.log(u)],method='Radau',rtol=2e-8,atol=2e-10,max_step=.02,dense_output=True)
assert sol.success
def at(n):
 y=sol.sol(n);return state(n,y[0],np.exp(y[1]))
xs=-np.log1p(1090.2)
def sound(n):
 s=at(n);H=s['H'];d=s['d'];w=d-do;a=np.exp(n);C=H**2*w*w/(4*d);I=H**2*(s['Omega_g']+s['Pg_over_pcrit']);Ie=C*I/(C+I);return c/(a*H*np.sqrt(3*(1+3*(220.100693/a**3+Ie)/(4*.24729644587144742/a**4))))
# radiation-tail estimate, not primordial integration
radH=ini['H']*np.exp(2*ni);tail=c*np.exp(ni)/(np.sqrt(3)*radH)
rs=quad(sound,ni,xs,epsabs=1e-7)[0]+tail
DC=quad(lambda n:c*np.exp(-n)/at(n)['H'],xs,0,epsabs=1e-6)[0]
age=(quad(lambda n:1/at(n)['H'],ni,0,epsabs=1e-10)[0]+np.exp(2*ni)/(2*radH))*977.7922216807891
qz=1/np.exp(brentq(lambda n:at(n)['q'],-1.1,0))-1
for zz in [1090.2,100,10,2,1,.5,0]:
 print('checkpoint',at(-np.log1p(zz)))
print('distance test',dict(rs=rs,tail=tail,DC=DC,theta100=100*rs/DC,age=age,zacc=qz,unified=at(0)['R']*977.7922216807891/(c*at(0)['d'])))
errs=[]
for n in np.linspace(ni+.01,-.01,100):
 s=at(n);der=(np.log(at(n+1e-5)['H'])-np.log(at(n-1e-5)['H']))/2e-5;errs.append(abs(der+1+s['q']))
print('constraint tangent max abs',max(errs))
