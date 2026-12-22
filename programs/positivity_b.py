# positivity_b.py: second certificate for the same two statements as positivity_a.py (python-flint).
# usage: python3 -I positivity_b.py
# F=small parts, G=parts>=s in two colours.
# E = F - sum_i 2 h_i x^(i+s)/(1-x) + sum h_i x^i has all coefficients >=0; proved by E*(1-x^L)^d = polynomial Pi, then,
# for every residue t mod L, coefficient of x^(t+L(k0+j)) is a polynomial in j with nonnegative coefficients.
from flint import fmpz_poly,fmpq_poly,fmpq
def one(j,s=1): return fmpz_poly([1]+[0]*(j-1)+[s])
def binom_poly(shift,r):   # C(k+shift+r,r) as polynomial in k
    P=fmpq_poly([1])
    for a in range(1,r+1): P*=fmpq_poly([shift+a,1])/a
    return P
def check(odd,even,sq,L,d,h,s,name):
    num=fmpz_poly([1]); den=one(2,-1)
    for j in odd: num*=one(j)**2
    for j in even: den*=one(j,-1)**2
    num*=one(1,-1)
    if sq: num*=one(1,-1); den*=one(2,-1)            # further factor (1-x)/(1+x)=(1-x)^2/(1-x^2)
    # E = num/den + H - 2 H x^s/(1-x)
    H=fmpz_poly([0]*0+[h.get(i,0) for i in range(max(h)+1)])
    den2=den*one(1,-1); numE=num*one(1,-1)+H*den2-2*H*fmpz_poly([0]*s+[1])*den
    big=one(L,-1)**d; q,r=divmod(big*numE,den2); assert r==0
    Pi=q; D=Pi.degree(); k0=D//L+1
    # finite part by exact expansion
    c=[int(Pi[i]) if i<=D else 0 for i in range(L*(k0+12))]
    for _ in range(d):
        for n in range(L,len(c)): c[n]+=c[n-L]
    fin=min(c)>=0
    for start in range(k0,k0+12):
        good=True
        for t in range(L):
            P=fmpq_poly([0])
            for i in range(0,(D-t)//L+1 if D>=t else 0):
                P+=binom_poly(start-i,d-1)*Pi[t+L*i]
            if any(P[i]<0 for i in range(P.degree()+1)): good=False;break
        if good: break
    print(name,"finite part >=0 up to degree",len(c)-1,":",fin,"; polynomial certificate from degree",L*start if good else None)
    return fin and good
a=check([3,5],[4,6],False,12,6,{1:1},7,"(1-x)V")
b=check([3,5,7,9],[4,6,8],True,24,9,{1:2,3:2,5:2},10,"(1-x)V/(1+x)")
print("both certificates hold:",a and b)
