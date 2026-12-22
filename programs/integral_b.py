# integral_b.py: second program for integrality. The integral forms come from polynomial relations between phi_{-2,1}, phi_{0,1}, E4, E6
# (not from theta quotients). m=6, where no extremal form exists, is a control.
# usage: python3 -I integral_b.py
from flint import fmpz_mat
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
def run(m):
    Q=m//4
    # dict arithmetic, forms as {(n,l):c}
    def mul(X,Y):
        R={}
        for (a,b),c in X.items():
            for (d,e),f in Y.items():
                if a+d<=Q: R[a+d,b+e]=R.get((a+d,b+e),0)+c*f
        return {k:v for k,v in R.items() if v}
    def lin(*t):
        R={}
        for c,X in t:
            for k,v in X.items(): R[k]=R.get(k,0)+c*v
        return {k:v for k,v in R.items() if v}
    def dv(X,d):
        assert all(v%d==0 for v in X.values()); return {k:v//d for k,v in X.items()}
    ix=lambda kind:{(n,l):c for n in range(Q+1) for l in range(-2*Q-3,2*Q+4) for c in [idx1(Q,kind).get(4*n-l*l,0)] if c}
    A,B=ix(-2),ix(0)
    E4={(n,0):(240*sg(n,3) if n else 1) for n in range(Q+1)};E6={(n,0):(-504*sg(n,5) if n else 1) for n in range(Q+1)}
    DL=dv(lin((1,mul(E4,mul(E4,E4))),(-1,mul(E6,E6))),1728) if Q else {}
    A2=mul(A,A);B2=mul(B,B)
    f2=dv(lin((1,B2),(-1,mul(E4,A2))),24)
    f3=dv(lin((1,mul(B2,B)),(-3,mul(E4,mul(A2,B))),(2,mul(E6,mul(A2,A)))),432)
    f4=dv(lin((1,mul(B,f3)),(-1,mul(f2,f2))),4)
    P=polar(m); T=target(m,Q); d=[T.get(x,0) for x in P]
    vec=lambda F:[F.get(x,0) for x in P]
    H=[];buf=[];cnt=0
    def flush():
        nonlocal H,buf
        M=fmpz_mat(H+buf).hnf(); H=[[int(M[i,j]) for j in range(len(P))] for i in range(M.nrows()) if any(M[i,j]!=0 for j in range(len(P)))]; buf=[]
    pw={}
    one={(0,0):1}
    def p(nm,F,k):
        if k==0: return one
        if (nm,k) not in pw: pw[nm,k]=mul(p(nm,F,k-1),F)
        return pw[nm,k]
    for e in range(m//4+1):
        for dd in range((m-4*e)//3+1):
            for c in range((m-4*e-3*dd)//2+1):
                r=m-4*e-3*dd-2*c
                if c+dd+e>5 and m>8: continue
                M=mul(mul(p('4',f4,e),p('3',f3,dd)),p('2',f2,c))
                for a in range(r+1):
                    if a==1: continue
                    N=mul(mul(M,p('A',A,a)),p('B',B,r-a))
                    for h in range(a//6+1):
                        if h>Q: continue
                        for g in (0,1):
                            t=2*a-12*h-6*g
                            if t<0 or t%4: continue
                            F=mul(mul(N,p('D',DL,h)),mul(p('6',E6,g),p('E',E4,t//4))); buf.append(vec(F)); cnt+=1
                            if len(buf)>=40: flush()
    flush(); H0=[r[:] for r in H]; buf=[d]; flush()
    print("m",m,"products",cnt,"rank",len(H0),"extremal vector in the lattice:",H0==H,flush=True); return H0==H
print("extremal vector in the lattice for m in",[m for m in (1,2,3,4,5,6,7,8,11,13) if run(m)])
