# linear_b.py: second program for the linear systems, independent of linear_a.py, and a test of the sum rules.
# The index-1 forms come from two Taylor conditions of Eichler and Zagier (no products, no theta functions):
#   phi_{-2,1}: sum_l c(4n-l^2)=0,        sum_l l^2 c(4n-l^2)=2 if n=0, else 0
#   phi_{0,1} : sum_l c(4n-l^2)=12 if n=0, else 0;  sum_l l^2 c(4n-l^2)=2*[q^n]E_2
# usage: python3 -I linear_b.py exact 1 41     |     python3 -I linear_b.py sumrules
import sys,math
from flint import fmpz_poly,fmpz_mat,nmod_mat,fmpq_mat,fmpq
sg=lambda n,k: sum(d**k for d in range(1,n+1) if n%d==0)
def idx1(Q,kind):
    c={-1:1,0:(-2 if kind==-2 else 10)}
    for n in range(1,Q+1):
        t0=sum(2*c.get(4*n-l*l,0) for l in range(2,2*n+2) if 4*n-l*l>=-1)
        t2=sum(2*l*l*c.get(4*n-l*l,0) for l in range(2,2*n+2) if 4*n-l*l>=-1)
        rhs2=0 if kind==-2 else -48*sg(n,1)
        a=rhs2-t2; assert a%2==0
        c[4*n-1]=a//2; c[4*n]=-t0-a
    return c
def build(m,Q=None):
    Q=m//4 if Q is None else Q
    L=2*math.isqrt(Q+1)+3; sh=max(l for l in range(L) if 4*Q-l*l>=-1)     # |l|<=sh in index one, n<=Q
    W=2*(m*sh)+1; N=(Q+1)*W
    tr=lambda P: P if P.length()<=N else fmpz_poly([P[i] for i in range(N)])
    def kr(c):
        v=[0]*N
        for n in range(Q+1):
            for l in range(-sh,sh+1):
                D=4*n-l*l
                if D>=-1: v[n*W+l+sh]=c[D]
        return fmpz_poly(v)
    A=kr(idx1(Q,-2));B=kr(idx1(Q,0))
    def qs(f):
        v=[0]*N
        for n in range(Q+1): v[n*W]=f(n)
        return fmpz_poly(v)
    E4=qs(lambda n:240*sg(n,3) if n else 1);E6=qs(lambda n:-504*sg(n,5) if n else 1)
    pA=[fmpz_poly([1])];pB=[fmpz_poly([1])]
    for i in range(m): pA.append(tr(pA[-1]*A)); pB.append(tr(pB[-1]*B))
    forms=[]
    e4=[fmpz_poly([1])]
    for i in range(m//2+1): e4.append(tr(e4[-1]*E4))
    e6=[fmpz_poly([1])]
    for i in range(m//3+1): e6.append(tr(e6[-1]*E6))
    for a in range(m+1):
        if a==1: continue
        base=tr(pA[a]*pB[m-a])
        for c in range(a//3+1):
            if (2*a-6*c)%4==0: forms.append(tr(tr(base*e6[c])*e4[(2*a-6*c)//4]))
    get=lambda F,n,l: int(F[n*W+l+m*sh]) if abs(l)<=m*sh and 0<=n<=Q else 0
    return Q,forms,get
def target(m,Q):    # (1-q) y^m prod (1-y q^(n+1))(1-q^n/y)/(1-q^n)^2 : own expansion, dict (n,l)
    X={(0,m):1,(1,m):-1}
    def mu(X,fac):
        R={}
        for (n,l),c in X.items():
            for (a,b),d in fac:
                if n+a<=Q: R[n+a,l+b]=R.get((n+a,l+b),0)+c*d
        return R
    for n in range(1,Q+1):
        X=mu(X,[((0,0),1),((n,-1),-1)]); X=mu(X,[((0,0),1),((n+1,1),-1)])
        g=[((k*n,0),1) for k in range(Q//n+1)]; X=mu(mu(X,g),g)
    return X
def polar(m): return [(n,l) for l in range(1,m+1) for n in range(m) if 4*m*n<l*l]
def light(m,n,l): return n==0 or 4*m*n-l*l<-(m-l)**2 or (4*m*n-l*l==-(m-l)**2 and l!=m)
def dim(m):
    return sum(1 for a in range(m+1) for c in range(a//3+1) if a!=1 and (2*a-6*c)%4==0)
if sys.argv[1]=="exact":
    full=[];lt=[]
    for m in range(int(sys.argv[2]),int(sys.argv[3])+1):
        Q,F,g=build(m); P=polar(m); T=target(m,Q); d=[T.get(x,0) for x in P]
        rows=[[g(f,n,l) for n,l in P] for f in F]; j=len(F); assert j==dim(m)
        Lx=[i for i,(n,l) in enumerate(P) if light(m,n,l)]
        rk=lambda M: fmpz_mat(M).rank()
        r,r1=rk(rows),rk(rows+[d]); q,q1=rk([[R[i] for i in Lx] for R in rows]),rk([[R[i] for i in Lx] for R in rows]+[[d[i] for i in Lx]]); assert r==j
        if r==r1: full.append(m)
        if q==q1: lt.append(m)
        if m in (12,19,31,41): print("m",m,"dimension",j,"| polar pairs",len(P),"ranks",r,r1,"| light pairs",len(Lx),"ranks",q,q1,flush=True)
    print("m from",sys.argv[2],"to",sys.argv[3],": full system solvable for",full,"; light system solvable for",lt)
if sys.argv[1]=="sumrules":
    # sum rule 2a0+b0=0 on every basis form, m=1..12, with x=q^(1/2): no extremality used. Quantities as in Prop. 1.
    tot=fail=0
    for m in range(1,13):
        Q=m//4+m//2+3      # need all (n,l) with r=n+m/4+l/2<=0
        Q,F,g=build(m,Q)
        X=m+4              # x-degree needed after the shift x^(-m/2)
        R=X
        t2=[0]*(X+1);t4=[0]*(X+1);t3=[0]*(X+1)
        k=0
        while k*(k+1)<=X: t2[k*(k+1)]+=2;k+=1
        for n in range(-X,X+1):
            if n*n<=X: t4[n*n]+=(-1)**abs(n); t3[n*n]+=1
        cv=lambda a,b:[sum(a[i]*b[n-i] for i in range(n+1)) for n in range(X+1)]
        t22=cv(t2,t2);t42=cv(t4,t4)
        g2=[u-v for u,v in zip(cv(t42,t42),[0]+cv(t22,t22)[:-1])]       # th4^4-th2^4
        o2=cv(t22,t42)                                                     # th2^2 th4^2 = x^(1/2)*o2
        E2=[1]+[0 if n%2 else -24*sg(n//2,1) for n in range(1,X+1)]
        bad=0
        for f in F:
            ns={}      # exponent 2r (in x) shifted: key=2r+m/2 -> i=2n+l+m  (r=(i-m/2)/2... 2r=2n+m/2+l)
            nd={}
            for n in range(Q+1):
                for l in range(-m-2*Q-2,m+2*Q+3):
                    c=g(f,n,l)
                    if c:
                        i=2*n+l+m        # x-exponent = i - m/2
                        if i<=X: ns[i]=ns.get(i,0)+(-1)**(m+l)*c; nd[i]=nd.get(i,0)+(-1)**(m+l)*c*(m+l)**2
            assert all(i>=0 or v==0 for i,v in ns.items())
            c0=[(l,g(f,0,l)) for l in range(-m,m+1)]
            s0=sum((-1)**l*c for l,c in c0); s2=sum((-1)**l*l*l*c for l,c in c0)
            assert m*sum(c for l,c in c0)==6*sum(l*l*c for l,c in c0)
            if m%2==0:
                N=m//2
                a0=sum(ns.get(i,0)*g2[N-i] for i in range(N+1))
                if a0!=(-1)**(m//2)*s0: bad+=1
                a0=6*nd.get(N,0)-m*sum(ns.get(i,0)*E2[N-i] for i in range(N+1))
                # weight 2 f, value at cusp 1: tau^-2 F(1-1/tau) -> e^{-i pi m/2}(s2-m/6 s0)
                if 2*a0!=-(-1)**(m//2)*(6*s2-m*s0): bad+=1
            else:
                M=(m-1)//2
                a0=sum(ns.get(i,0)*o2[M-i] for i in range(M+1))
                if 2*a0!=(-1)**M*s0: bad+=1
        tot+=len(F); fail+=bad
    print("basis forms tested, m=1..12:",tot,"; failures of the sum rules:",fail)
