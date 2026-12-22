# positivity_a.py: V_n>=V_(n-1) for n>=2 and non-negative coefficients of (1-x)V/(1+x) from degree 6.
# F = the factor with the parts < s, G = parts >= s in two colours. Certificate: Newton differences of the quasi-polynomial.
# usage: python3 -I positivity_a.py
from math import comb
def mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,c in enumerate(a):
        if c:
            for j,d in enumerate(b): r[i+j]+=c*d
    return r
def cert(s,extra,name,K=400):
    # F=extra_num/extra_den * 1/(1-x^2) * prod_{3<=j<s odd}(1+x^j)^2 * prod_{4<=j<s even}(1-x^j)^-2
    num=[1];dens=[2]
    for j in range(3,s):
        if j%2:
            t=[1]+[0]*(j-1)+[1]; num=mul(mul(num,t),t)
        else: dens+=[j,j]
    en,ed=extra
    num=mul(num,en); dens+=ed
    c=num[:]+[0]*(K+1-len(num)); c=c[:K+1]
    for d in dens:
        for n in range(d,K+1): c[n]+=c[n-d]
    h={i:-v for i,v in enumerate(c) if v<0 and i<=40}
    need=lambda k: sum(2*v for i,v in h.items() if k>=i+s)
    g=[c[k]-need(k) for k in range(K+1)]
    fin=all(g[k]>=0 for k in range(K+1) if k not in h) 
    # beyond k0=deg num-deg den the coefficients are a quasi-polynomial, period L, degree<len(dens)
    import math
    L=math.lcm(*dens); r=len(dens); k0=max(len(num)-sum(dens),max(h)+s,0)
    good=False
    for st in range(k0,K-L*(r+1)):
        ok=True
        for t in range(L):
            a=[g[st+t+L*i] for i in range(r)]
            dif=[]
            while a: dif.append(a[0]); a=[y-x for x,y in zip(a,a[1:])]
            if min(dif)<0: ok=False;break
        if ok: good=True;break
    print(name,"s",s,"negative part h",h,"finite range ok",fin,"Newton certificate from",st if good else None,"period",L,"poles",r)
    return fin and good
a=cert(7,([1,-1],[]),"(1-x)V",K=1500)
b=cert(10,([1,-2,1],[2]),"(1-x)V/(1+x)",K=6000)
print("both certificates hold:",a and b)
