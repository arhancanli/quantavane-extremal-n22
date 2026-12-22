# linear_a.py: the linear systems of the paper over Z (python-flint), exact ranks.
# Basis phi_{-2,1}^a phi_{0,1}^(m-a) E4^b E6^c with 4b+6c=2a; phi_{-2,1} from its product, phi_{0,1}=phi_{-2,1}*(12 wp/(2 pi i)^2).
# Full system: all polar pairs (n,l), 1<=l<=m. Light system: the pairs of Theorem 2.
# usage: python3 -I linear_a.py 1 41
import sys
from flint import fmpz_poly,fmpz_mat
def run(m):
    Q=m//4; W=8*m+16; LEN=(Q+1)*W        # each factor phi carries zeta^1 -> total shift zeta^m ... use shift Sh per factor
    # index-1 forms at q^n have |l|<=sqrt(4n+1); after m factors |l|<=m*sqrt(1+4n/m)<1.5m; put zeta^l at position l+2m
    # use factors as Laurent polynomials: store array [n][l+off] off=Q+2 for single factors, multiply via lists
    # phi_{-2,1}= (z-2+1/z) prod (1-q^n z)^2(1-q^n/z)^2/(1-q^n)^4
    off=2*(Q+2)
    def mul(A,B):
        R=[{} for _ in range(Q+1)]
        for i,a in enumerate(A):
            for j,b in enumerate(B):
                if i+j>Q: break
                r=R[i+j]
                for l,c in a.items():
                    for k,d in b.items(): r[l+k]=r.get(l+k,0)+c*d
        return [{l:c for l,c in r.items() if c} for r in R]
    one=[{0:1}]+[{} for _ in range(Q)]
    A=[{1:1,0:-2,-1:1}]+[{} for _ in range(Q)]
    for n in range(1,Q+1):
        f=[{} for _ in range(Q+1)]; f[0]={0:1}; f[n]={1:-1,-1:-1}
        if 2*n<=Q: f[2*n]={0:1}
        A=mul(mul(A,f),f)
        g=[{} for _ in range(Q+1)]
        for k in range(0,Q//n+1): g[k*n]={0:(k+1)*(k+2)*(k+3)//6}
        A=mul(A,g)
    # A*(12 z/(1-z)^2): A=(z-2+1/z)*A' and z/(1-z)^2=1/(z-2+1/z): recompute A'
    Ap=one
    for n in range(1,Q+1):
        f=[{} for _ in range(Q+1)]; f[0]={0:1}; f[n]={1:-1,-1:-1}
        if 2*n<=Q: f[2*n]={0:1}
        Ap=mul(mul(Ap,f),f)
        g=[{} for _ in range(Q+1)]
        for k in range(0,Q//n+1): g[k*n]={0:(k+1)*(k+2)*(k+3)//6}
        Ap=mul(Ap,g)
    S=[{0:1}]+[{} for _ in range(Q)]
    for n in range(1,Q+1):
        for d in range(1,n+1):
            if n%d==0:
                for l,c in ((d,12*d),(-d,12*d),(0,-24*d)): S[n][l]=S[n].get(l,0)+c
    B=mul(A,S)
    for n in range(Q+1):
        for l,c in Ap[n].items(): B[n][l]=B[n].get(l,0)+12*c
    # Kronecker: position n*W + l, factors shifted by zeta^s with s=?? use total offset 4 per factor (l>=-3 for n<=Q small)
    s=max([-min(d) for d in A+B if d]+[1])
    WW=2*s*m+8
    def kron(F):
        v=[0]*((Q+1)*WW)
        for n in range(Q+1):
            for l,c in F[n].items(): v[n*WW+l+s]=c
        return fmpz_poly(v)
    N1=(Q+1)*WW
    def tr(P): return fmpz_poly([P[i] for i in range(min(N1,P.length()))]) if P.length()>N1 else P
    a1=kron(A);b1=kron(B)
    pa=[fmpz_poly([1])];pb=[fmpz_poly([1])]
    for i in range(m): pa.append(tr(pa[-1]*a1)); pb.append(tr(pb[-1]*b1))
    def sig(n,k): return sum(d**k for d in range(1,n+1) if n%d==0)
    def qser(v): 
        w=[0]*N1
        for n in range(Q+1): w[n*WW]=v[n]
        return fmpz_poly(w)
    E4=qser([1]+[240*sig(n,3) for n in range(1,Q+1)]);E6=qser([1]+[-504*sig(n,5) for n in range(1,Q+1)])
    pol=[(n,l) for l in range(1,m+1) for n in range(Q+1) if 4*m*n<l*l]
    rows=[]
    e4=[fmpz_poly([1])];e6=[fmpz_poly([1])]
    for i in range(m//2+1): e4.append(tr(e4[-1]*E4)); 
    for i in range(m//3+1): e6.append(tr(e6[-1]*E6))
    for a in range(m+1):
        base=None
        for c in range(0,a//3+1):
            r=2*a-6*c
            if r%4: continue
            if base is None: base=tr(pa[a]*pb[m-a])
            F=tr(tr(base*e4[r//4])*e6[c])
            rows.append([int(F[n*WW+l+s*m]) for n,l in pol])
    # target: (1-q) y^m prod (1-y q^(n+1))(1-q^n/y)/(1-q^n)^2
    X=[{m:1}]+[{} for _ in range(Q)]
    if Q>=1: X[1]={m:-1}
    for n in range(1,Q+1):
        f=[{} for _ in range(Q+1)]; f[0]={0:1}; f[n]={-1:-1}
        X=mul(X,f)
        if n+1<=Q:
            f=[{} for _ in range(Q+1)]; f[0]={0:1}; f[n+1]={1:-1}; X=mul(X,f)
        g=[{} for _ in range(Q+1)]
        for k in range(0,Q//n+1): g[k*n]={0:k+1}
        X=mul(X,g)
    d=[X[n].get(l,0) for n,l in pol]
    j=len(rows)
    out=[j,len(pol)]
    # light pairs: n=0, or NS weight below c/24 (D<-(m-l)^2), or equal to it with l!=m
    weak=[k for k,(n,l) in enumerate(pol) if n==0 or 4*m*n-l*l<-(m-l)**2 or (4*m*n-l*l==-(m-l)**2 and l!=m)]
    for cols in (range(len(pol)),weak):
        a=fmpz_mat([[r[k] for k in cols] for r in rows]).rank(); b=fmpz_mat([[r[k] for k in cols] for r in rows]+[[d[k] for k in cols]]).rank()
        out+=[len(cols),a,b]
    return out
full=[];lt=[]
for m in range(int(sys.argv[1]),int(sys.argv[2])+1):
    j,P,c1,a,b,c2,a2,b2=run(m); assert a==j
    if a==b: full.append(m)
    if a2==b2: lt.append(m)
    if m in (12,19,31,41): print("m",m,"dimension",j,"| polar pairs",P,"ranks",a,b,"| light pairs",c2,"ranks",a2,b2,flush=True)
print("m from",sys.argv[1],"to",sys.argv[2],": full system solvable for",full,"; light system solvable for",lt)
