# scalar_a.py: the three scalar conditions (m odd; m=2 mod 4; m=0 mod 4) in exact integers, reduced formulas, x=q^(1/2).
# usage: python3 -I scalar_a.py 1200     (all m up to twice the argument)
import sys
MX=int(sys.argv[1])          # largest N=m/2 for even m
B=MX//2+2
# P = prod (1-q^n)^-3 by Jacobi's identity
P=[1]+[0]*B
for n in range(1,B+1):
    s=0;k=1
    while k*(k+1)//2<=n:
        s-=(-1)**k*(2*k+1)*P[n-k*(k+1)//2]; k+=1
    P[n]=s
U=P[:]
for n in range(1,B+1): U[n]+=U[n-1]
def mulsparse(M,terms):       # [x^M] (1-x)^2 U(x^2) * sum c x^e
    s=0
    for e,c in terms:
        for d,b in ((0,1),(1,-2),(2,1)):
            r=M-e-d
            if r>=0 and r%2==0: s+=b*c*U[r//2]
    return s
import math
R=math.isqrt(MX)+1
th3=[(0,1)]+[(n*n,2) for n in range(1,R+1)]
T=[(n*n,n*n) for n in range(1,R+1)]
V=[mulsparse(M,th3) for M in range(MX+1)]
so=[0]*(MX+1)
for d in range(1,MX+1,2):
    for n in range(d,MX+1,d): so[n]+=d
g=[1]+[24*(-1)**n*so[n] for n in range(1,MX+1)]
bad2=[];bad0=[];neg2=[];neg0=[];neg1=[]
R1sum=0
for N in range(1,MX+1):
    m=2*N
    if N%2:
        L=sum(V[N-j]*g[j] for j in range(N+1))
        if L==-12*m: bad2.append(m)
        if -L<=12*m: neg2.append(m)
    else:
        R2=mulsparse(N,T)
        R1=2*sum((-1)**(j-1)*j*V[N-j] for j in range(1,N+1))
        E=2*m*m+R1+(4*m-2)*R2
        if E==0: bad0.append(m)
        if R2<=0: neg0.append((m,R2))
        if R1<=0: neg1.append((m,R1))
print("V",V[:16])
print("m=2 mod 4 pass:",bad2," -L<=12m at",neg2)
print("m=0 mod 4 pass:",bad0," R2<=0:",neg0," R1<=0:",neg1)
# odd m: lattice count, a odd, b even, a^2+b^2<=2m-1 with half weight on the circle
MO=2*MX+1
cnt=[0]*(2*MO)
r=math.isqrt(2*MO)
for a in range(1,r+1,2):
    for b in range(0,r+1,2):
        t=a*a+b*b
        if t<=2*MO-1: cnt[t]+=2*(1 if b==0 else 2)
s=0;ok=[];last=None
for m in range(1,MO+1,2):
    # 2*S = 2*sum_{t<2m-1}+cnt[2m-1]
    c=cnt[2*m-1]
    twoS=2*s+c
    if twoS==3*m-1: ok.append(m)
    if twoS<=3*m-1: last=m
    s+=c
print("last odd m with S(m)<=(3m-1)/2:",last)
print("scalar test passes for m <=",2*MX,":",sorted(ok+bad0+bad2))
