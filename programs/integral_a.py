# integral_a.py: for the nine m, the extremal form is a Z-combination of products of forms with integral Fourier coefficients.
# usage: python3 -I integral_a.py
# generators phi_{-2,1}, phi_{0,1}, phi_{0,2}=(phi01^2-E4 phi21^2)/24, phi_{0,3}=(theta(2z)/theta(z))^2, phi_{0,4}=theta(3z)/theta(z), E4,E6,Delta
import sys
from flint import fmpz_mat,fmpz_poly
good=[]
for m in (1,2,3,4,5,7,8,11,13):
    Q=m//4
    def mul(A,B):
        R=[{} for _ in range(Q+1)]
        for i,a in enumerate(A):
            for j,b in enumerate(B):
                if i+j>Q: break
                r=R[i+j]
                for l,c in a.items():
                    for k,d in b.items():
                        r[l+k]=r.get(l+k,0)+c*d
        return [{l:c for l,c in r.items() if c} for r in R]
    Z=lambda: [{} for _ in range(Q+1)]
    def mono(d0):
        r=Z()
        for (n,l),c in d0.items():
            if n<=Q: r[n][l]=r[n].get(l,0)+c
        return r
    def geom(n,l,k=1):      # (1-q^n z^l)^-1
        r=Z()
        for i in range(Q//n+1): r[i*n][i*l]=1
        return r
    A=mono({(0,1):1,(0,0):-2,(0,-1):1}); Ap=mono({(0,0):1})
    f3=mono({(0,1):1,(0,0):2,(0,-1):1}); f4=mono({(0,1):1,(0,0):1,(0,-1):1})
    for n in range(1,Q+1):
        P=mul(mono({(0,0):1,(n,1):-1}),mono({(0,0):1,(n,-1):-1})); P=mul(P,P)
        g=geom(n,0); g=mul(g,g); g=mul(g,g); A=mul(mul(A,P),g); Ap=mul(mul(Ap,P),g)
        for t in (1,-1):
            u=mul(mono({(0,0):1,(n,t):1}),mono({(0,0):1,(2*n-1,2*t):-1})); f3=mul(f3,mul(u,u))
            f4=mul(f4,mul(mono({(0,0):1,(n,3*t):-1}),geom(n,t)))
    S=mono({(0,0):1})
    for n in range(1,Q+1):
        for d in range(1,n+1):
            if n%d==0:
                for l,c in ((d,12*d),(-d,12*d),(0,-24*d)): S[n][l]=S[n].get(l,0)+c
    B=mul(A,S)
    for n in range(Q+1):
        for l,c in Ap[n].items(): B[n][l]=B[n].get(l,0)+12*c
    sg=lambda n,k: sum(d**k for d in range(1,n+1) if n%d==0)
    E4=mono({(n,0):(240*sg(n,3) if n else 1) for n in range(Q+1)});E6=mono({(n,0):(-504*sg(n,5) if n else 1) for n in range(Q+1)})
    DL=mono({(1,0):1})
    for n in range(1,Q+1):
        for _ in range(24): DL=mul(DL,mono({(0,0):1,(n,0):-1}))
    bb=mul(B,B);aa=mul(mul(A,A),E4)
    f2=Z()
    for n in range(Q+1):
        for l in set(bb[n])|set(aa[n]):
            c=bb[n].get(l,0)-aa[n].get(l,0); assert c%24==0
            if c: f2[n][l]=c//24
    pol=[(n,l) for l in range(1,m+1) for n in range(Q+1) if 4*m*n<l*l]
    def pw(F,k):
        r=mono({(0,0):1})
        for _ in range(k): r=mul(r,F)
        return r
    PA=[pw(A,k) for k in range(m+1)];PB=[pw(B,k) for k in range(m+1)]
    rows=[]
    for e in range(m//4+1):
        for d in range((m-4*e)//3+1):
            M34=mul(pw(f4,e),pw(f3,d))
            for c in range((m-4*e-3*d)//2+1):
                M=mul(M34,pw(f2,c)); r=m-4*e-3*d-2*c
                for a in range(r+1):
                    if a==1: continue
                    if len(rows)>400 and c+d+e>4: continue
                    Mab=mul(mul(M,PA[a]),PB[r-a])
                    for h in range(a//6+1):
                        for g in range((2*a-12*h)//6+1):
                            t=2*a-12*h-6*g
                            if t%4: continue
                            F=mul(mul(Mab,pw(DL,h)),mul(pw(E6,g),pw(E4,t//4)))
                            rows.append([F[n].get(l,0) for n,l in pol])
    X=mono({(0,m):1,(1,m):-1})
    for n in range(1,Q+1):
        X=mul(X,mono({(0,0):1,(n,-1):-1})); X=mul(X,mono({(0,0):1,(n+1,1):-1})); X=mul(X,mul(geom(n,0),geom(n,0)))
    d=[X[n].get(l,0) for n,l in pol]
    # lattice reduction in blocks to keep it small
    P=len(pol); H=[]
    for i in range(0,len(rows),60):
        M=fmpz_mat(H+rows[i:i+60]).hnf(); H=[[int(M[i2,j]) for j in range(P)] for i2 in range(M.nrows()) if any(M[i2,j] for j in range(P))]
    M=fmpz_mat(H+[d]).hnf(); H2=[[int(M[i2,j]) for j in range(P)] for i2 in range(M.nrows()) if any(M[i2,j] for j in range(P))]
    print("m",m,"products",len(rows),"rank",len(H),"extremal vector in the lattice:",H==H2,flush=True); good.append(m) if H==H2 else None
print("extremal form integral for m in",good)
