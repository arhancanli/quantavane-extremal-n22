# constants.py: the relative errors in the lower bound for R_2(N) at N=1000, in ball arithmetic. Each is decreasing in w, so they hold for N>=1000.
# usage: python3 -I constants.py
from flint import arb,ctx
ctx.prec=100
pi=arb.pi(); N0=1000
w=pi*(arb(N0)-arb(1)/4).sqrt()/2; s=pi**2/(4*w); K=3
print("w0",w.str(8),"sigma0",s.str(8))
G=(pi/w).sqrt()                                   # main Gaussian
e1=(arb(2)).sqrt()*arb(21)/2/w                    # central loss: sqrt2*(15/2+3)/w
e2=(-w).exp()/w/G                                 # Gaussian tail outside |u|<1
r10=arb(10).sqrt()
e3=2*(K-1)*r10*(-w/2).exp()/G                     # 1<=|u|<=3
# delta: |tanh(z)/z-1|<=|z|^2 *0.34 , z=s/2 -> |s|^2/11 ; |u|<=1 part and rest
e4=(s*s/11)*(arb(2)**(arb(3)/2)*(2*pi/w).sqrt()+2*(K-1)*r10**3*(-w/2).exp())/G
t=(-4*w/(1+K*K)).exp()
P=lambda y:(3*y/((1-y)*(1-y))).exp()              # P(y)=prod(1-y^n)^-3<=exp(3y/(1-y)^2)
S=sum((2+4*pi**2*k*k/s)*t**(k*k) for k in range(1,6))*(1+arb(10)**-20)
eps=P(t*t)*(1+S)-1
e5=2*K*r10*(1+10*s*s/11)*eps/G
# outside: multiply contribution by 16 pi^2/(sigma^2 e^(2w)) and divide by G
e6=arb('1.58')*16*pi**2/s**3*(w/pi).sqrt()*(-w).exp()    # near x=-1: contribution <=1.58 e^w/sigma
SS=3*(1/(2*s)-arb(1)/2)*(1-1/(1+arb('2.98')**2).sqrt())
e7=arb('2.01')/(4*pi*s)*P((-2*pi**2/s).exp())*(-SS).exp()*16*pi**2/(s*s)/G
for n,e in (("central",e1),("tail",e2),("1<|u|<3",e3),("tanh",e4),("modular remainder",e5),("near -1",e6),("rest of circle",e7)): print(n,e.str(6))
tot=e1+e2+e3+e4+e5+e6+e7; print("sin(3s)/sinh(s)",((3*s).sin()/((s.exp()-(-s).exp())/2)).str(8))
print("total relative loss",tot.str(8))
assert tot<arb('0.31')
