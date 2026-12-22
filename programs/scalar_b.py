# scalar_b.py: second program for the scalar conditions, independent of scalar_a.py.
# usage: python3 -I scalar_b.py 1200
# Uses the formulas (5.26), (5.30), (5.44) of arXiv:0805.4216 without simplification.
# V by counting objects (parts 2; 3,5,7.. in two colours, distinct; 4,6,8.. in two colours), thetas from their sums.
import sys
from itertools import accumulate
X=int(sys.argv[1])     # x-degree, x=q^(1/2)
def conv(A,B,n=X):     # truncated product through integer packing
    bits=max(max(map(abs,A)).bit_length()+max(map(abs,B)).bit_length()+n.bit_length()+3,16); w=(bits+7)//8
    def pk(L):
        a=b''.join((c if c>0 else 0).to_bytes(w,'little') for c in L); b=b''.join((-c if c<0 else 0).to_bytes(w,'little') for c in L)
        return int.from_bytes(a,'little')-int.from_bytes(b,'little')
    P=pk(A)*pk(B); s=1 if P>=0 else -1; P=abs(P)
    raw=P.to_bytes((len(A)+len(B)+1)*w,'little'); H=1<<(8*w-1); out=[];cy=0
    for i in range(n+1):
        c=int.from_bytes(raw[i*w:(i+1)*w],'little')+cy; cy=0
        if c>=H: c-=2*H; cy=1
        out.append(s*c)
    return out
V=[1]+[0]*X
def geo(k):
    for n in range(k,X+1): V[n]+=V[n-k]
def one(k):
    for n in range(X,k-1,-1): V[n]+=V[n-k]
geo(2)
for k in range(3,X+1):
    f=one if k%2 else geo
    f(k); f(k)
th2=[0]*(X+1); th3=[0]*(X+1); th4=[0]*(X+1)   # th2 without its factor q^(1/8): 2 sum x^(k(k+1))
k=0
while k*(k+1)<=X: th2[k*(k+1)]+=2; k+=1
for n in range(-X,X+1):
    if n*n<=X: th3[n*n]+=1; th4[n*n]+=(-1)**abs(n)
t22=conv(th2,th2); t42=conv(th4,th4); t24=[0]+conv(t22,t22)[:-1]; t44=conv(t42,t42)   # th2^4 = x * (...)
W=conv(V,[a-b for a,b in zip(t44,t24)])                # even m
Od=conv(V,conv(t22,t42))                               # odd m: th2^2 th4^2 = q^(1/4)*(...)
sig=[0]*(X+1)
for d in range(1,X//2+1):
    for n in range(2*d,X+1,2*d): sig[n]+=d
E2=[1]+[-24*c for c in sig[1:]]
VE=conv(V,E2)
# log-derivative of theta3 without dividing: (E2 - (th4^4-th2^4))/24 , identity (5.24)
D=[(a-b+c)//24 for a,b,c in zip(E2,t44,t24)]
assert all((a-b+c)%24==0 for a,b,c in zip(E2,t44,t24))
R2=conv(V,D)
q1=[0]+[2*(-1)**(j-1)*j for j in range(1,X+1)]          # 2x/(1+x)^2
R1=conv(V,q1)
ok=[]
for N in range(1,X+1):
    m=2*N
    if N%2: 
        if W[N]==-12*m: ok.append(m)
    else:
        d=12*m-W[N]
        # q^0 of D-hat chi_NS at z=0, literal: (y d_y)^2 part - m/6 (E2 V + d)
        lhs6=6*(-R1[N]+2*R2[N])-m*(VE[N]+d)
        if lhs6==0: ok.append(m)
for N in range(0,X+1):
    m=2*N+1
    # [q^0] chi_NS th2^2 th4^2 = (-1)^N (12m-4)/2
    if 2*Od[N]==(-1)**N*(12*m-4): ok.append(m)
print("min over even N>=10 of R2:",min(R2[N] for N in range(10,X+1,2)),"at N=10:",R2[10]," min R1, even N>=12:",min(R1[N] for N in range(12,X+1,2)))
print("min over odd N>=3 of -W-35V:",min(-W[N]-35*V[N] for N in range(3,X+1,2)))
print("V nondecreasing from n=2:",all(V[n]>=V[n-1] for n in range(2,X+1)))
import math
# compare R2 with its leading term sigma^2/(16 pi^2) sqrt(pi/w) e^(2w)
for N in (1000,X):
    if N<=X:
        w=math.pi*math.sqrt(N-0.25)/2; s=math.pi**2/(4*w)
        lead=2*math.log(s)-math.log(16*math.pi**2)+0.5*math.log(math.pi/w)+2*w
        r=R2[N]; b=r.bit_length()-60; lr=math.log(r>>b)+b*math.log(2)
        print("N",N,"R2/leading term",math.exp(lr-lead))
print("R2 at N=2,4,6,8:",[R2[N] for N in (2,4,6,8)])
print("last odd m with S(m)<=(3m-1)/2:",max(2*N+1 for N in range(X+1) if 2*(-1)**N*Od[N]<=12*(2*N+1)-4))
print("scalar test passes for m <=",2*X,":",sorted(ok))
