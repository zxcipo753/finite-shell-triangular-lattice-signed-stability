#!/usr/bin/env python3
"""Local certificate check, Python >=3.8, standard library only."""
from fractions import Fraction as F
from math import isqrt, factorial, comb
from functools import reduce
from operator import mul

def product(xs):
    return reduce(mul, xs, 1)

def atan_inv(d, digits):
    total = F(0)
    for k in range(2*digits):
        term = F((-1)**k, (2*k+1)*d**(2*k+1))
        if abs(term)*10**digits < 1:
            return sorted([total,total+term])
        total += term
    raise ArithmeticError

def z_interval(prec):
    a,b = atan_inv(5,prec//3+22)
    c,d = atan_inv(239,prec//3+22)
    pi0,pi1=16*a-4*d,16*b-4*c
    v=1<<(prec+30)
    root=isqrt(3*v*v)
    return F(root,4*v)/pi1, F(root+1,4*v)/pi0

def shells(n):
    return sorted({i*i+i*j+j*j for i in range(n+1) for j in range(n+1)}-{0})[:n]

def expand(s):
    b=[1]
    for root in s*2:
        b=[root*a-t for a,t in zip(b+[0],[0]+b)]
    return b

def cards(s):
    out=[]
    for a in s:
        roots=[i for i in s if i!=a]
        b=expand(roots)+[0]
        den=product((i-a)**2 for i in roots)
        d=2*sum(F(1,a-i) for i in roots)
        g=[a*x-y for x,y in zip(b,[0]+b)]
        out.append(([d.denominator*x+d.numerator*y for x,y in zip(b,g)],d.denominator*den))
        out.append((g,den))
    return out

def interval_solve(s, prec, parity):
    # All pairs use outward rounding at the common denominator 2^prec.
    n=2*len(s)
    L=s[-1]
    D=1<<prec
    b=expand(s)
    lo,hi=z_interval(prec)
    assert F(1378,10000)<lo<hi<F(1379,10000)
    z0,z1=int(lo*D),int(hi*D)+1
    w=[(D,D)]
    for k in range(1,2*n):
        w.append(((w[-1][0]*k*z0)>>prec, ((w[-1][1]*k*z1)>>prec)+1))
    M=[]
    U=cards(s)
    for j in range(parity,2*n,2):
        c=[(comb(k,j)*a,comb(k,j)*t) for k,(a,t) in enumerate(w)]
        row=[]
        den=b[0]
        for i in range(n):
            l=h=0
            for k,f in enumerate(b):
                x,y=c[k+i]
                if f<0: x,y=y,x
                l+=x*f
                h+=y*f
            row.append((l//den,h//den+1))
            den*=L
        for col,den in U:
            l=h=0
            for k,f in enumerate(col):
                x,y=c[k]
                if f<0: x,y=y,x
                l+=x*f
                h+=y*f
            row.append((l//den,h//den+1))
        M.append(row)
    def quotient(x,y):
        l,h=x
        u,v=y
        if u<0:
            l,h,u,v=-h,-l,-v,-u
        assert 0<u<=v
        return ((l<<prec)//(v if l>=0 else u),(h<<prec)//(u if h>=0 else v)+1)
    def subtract(x,a,y):
        l,h=x
        u,v=a
        c,d=y
        if u>=0:
            mn=(u if c>=0 else v)*c
            mx=(v if d>=0 else u)*d
        elif v<=0:
            mn=(u if d>=0 else v)*d
            mx=(v if c>=0 else u)*c
        else:
            mn=min(u*d,v*c)
            mx=max(u*c,v*d)
        return (l-(mx>>prec)-1,h-(mn>>prec))
    for k in range(n):
        j=max(range(k,n),key=lambda i:abs(sum(M[i][k])))
        M[k],M[j]=M[j],M[k]
        row=M[k]
        for i in range(k+1,n):
            t=M[i]
            a=quotient(t[k],row[k])
            for r in range(k+1,2*n):
                t[r]=subtract(t[r],a,row[r])
    x=[None]*n
    for k in reversed(range(n)):
        row=M[k]
        rhs=row[n:]
        for j in range(k+1,n):
            t=row[j]
            rhs=[subtract(y,t,u) for y,u in zip(rhs,x[j])]
        x[k]=[quotient(y,row[k]) for y in rhs]
    return x

def solve(s,prec):
    x=interval_solve(s,prec,0)
    y=interval_solve(s,prec,1)
    rows=[]
    for i in range(len(x)):
        for sign in (1,-1):
            row=[]
            for (a,b),(c,d) in zip(x[i],y[i]):
                if sign<0: c,d=-d,-c
                row.append((a+c,b+d))
            rows.append(row)
    return rows

def sign_check(rows, s, D):
    # Each interval in rows is divided by D, including the parity half.
    L=s[-1]
    d=L-1
    J=900
    assert sum(max(abs(a),abs(b)) for row in rows for a,b in row) < 10**109*D
    assert all(10*sum(a for a,b in row[::2])>D for row in rows)
    # Multiply the jth derivative by 1/d^(j-1). Retain directed
    # lower bounds after rounding every input to units of 1/H.
    H=10**71
    data=[]
    for row in rows:
        data.append([(a*r//D,b*H//D) for (a,_),(b,_),r in
                     zip(row[::2],row[1::2],[H*(L-i) for i in s])])
    powers=[H]*len(s)
    # Each recursion loses <1 unit. At order j the total loss is <j units.
    for j in range(1,J+1):
        for row in data:
            lower=0
            for (a,b),p in zip(row,powers):
                u=a+j*b
                lower+=u*(p+j*(u<0))
            assert 10*lower > H*H*(d+j), j
            if j==J:
                # Freeze powers only on potentially negative terms i>0.
                a,b=row[0]
                val,slope=(a+j*b)*H,b*H
                for (a,b),p in zip(row[1:],powers[1:]):
                    val+=min(0,a+j*b)*(p+j)
                    slope+=min(0,b)*(p+j)
                assert 10*val>H*H*(d+j) and 10*slope>H*H
        powers=[p*(L-i)//d for p,i in zip(powers,s)]


def direct(rows,s,prec):
    """Check the response on every Hermite cardinal input in a second basis.
    For x=u/L the Fourier image of G*x^k divided by G has coefficient j
    (-1)^j binom(k,j) (k!/j!) (c*L)^(j-k). See "A second check using ordinary powers" in main.tex.
    """
    a=10**300
    h=10**460
    n=2*len(s)
    L=s[-1]
    zlo,zhi=z_interval(1600)
    w=int(2*zlo*h/L)
    assert 2*zhi*h/L < w+2
    assert 2*n*(w+2)*2<h
    B=expand(s)
    den=B[0]
    B=[b*L**i for i,b in enumerate(B)]
    assert max(map(abs,B))<10**78*den
    # Rounded combined response matrix.
    cols=[[((p+q)*a)//(4<<prec) for p,q in col] for col in zip(*rows)]
    assert sum(abs(i) for col in cols for i in col) < 10**109*a
    # B is represented in x, with B[0]=den. U has denominator a**2.
    U=[]
    for j in range(2*n):
        t=h
        Frow=[0]*j
        for k in range(j,2*n):
            if k>j: t=t*k*w//h
            Frow.append((-1)**j*comb(k,j)*t)
        m=[]
        for i in range(n):
            m.append((B[j-i]*a)//den if 0<=j-i<=n else 0)
            v=sum(b*t for b,t in zip(B,Frow[i:]))
            m.append((v*a)//(den*h))
        U.append([sum(t*v for t,v in zip(m,col)) for col in cols])
    v=max(abs(t) for row in U[n:] for t in row)
    assert v*10**185 < a**2
    # Monomial values at r/L and minus their derivatives in u.
    den2=L**(2*n-1)
    mx=0
    mats=list(zip(*U))
    for i,r in enumerate(s):
        vl=[r**j*L**(2*n-1-j) for j in range(2*n)]
        dl=[0]+[-j*r**(j-1)*L**(2*n-1-j) for j in range(1,2*n)]
        for j,col in enumerate(mats):
            y=sum(t*v for t,v in zip(vl,col))
            z=sum(t*v for t,v in zip(dl,col))
            mx=max(mx,abs(y-den2*a*a*(2*i==j)),abs(z-den2*a*a*(2*i+1==j)))
    assert mx*10**185 < den2*a*a
    assert 121*10**78*2**239*1000*a < h
    assert 2**239 < 10**72
    # A second enclosure, using only ordinary monomial Fourier images
    # and the residual proof, independently of the elimination precision.
    margin=a//10**60
    return [[(v-margin,v+margin) for v in col] for col in zip(*cols)]


def analytic_constants(s):
    L=s[-1]
    assert L==181 and len(s)==60
    assert sorted({i*i+i*j+j*j for i in range(-22,23)
                   for j in range(-22,23) if 0<i*i+i*j+j*j<=182})==s
    # Simple rational enclosures for c=pi*2/sqrt(3) and exp.
    z0,z1=z_interval(100)
    c0,c1=1/(2*z1),1/(2*z0)
    assert F(362,100)<c0<c1<F(363,100)
    assert sum(F(362,100)**j/factorial(j) for j in range(16))>37
    assert sum(F(1,factorial(j)) for j in range(10))+F(2,factorial(10))<F(272,100)
    assert F(272,100)**11<10**5 and F(272,100)**3<21
    assert product((1-F(29,10*i))**2 for i in s[1:])>F(1,10**8)
    assert product((1-F(16,25*i))**2 for i in s[1:])>F(8,100)
    assert F(8,100)*F(9,25)**2/(10*21)>F(2,10**5)
    # Z at height zero, and an upper bound at the first shell.
    R=F(2,5)
    a=F(29,10)
    assert c0*a*R*R/5-1/(3*c0)>F(244,1000)
    assert c1*a*R*R/5+1/(3*c0)<1
    assert a*(c1*R*R/3)**2<F(109,1000)
    low,high=F(999,1000),F(1001,1000)
    v0,v1=(c0*R*low)**2,(c1*R*high)**2
    assert v1<3 and 1-F(1,4)*v1>0
    def radial_integral(v,n):
        return sum(2*(-v)**j/(factorial(j)*factorial(j+3)) for j in range(n+1))
    # The full alternating series is decreasing in v by its derivative.
    assert (a-low**2)*(c1*R**2*radial_integral(v0,6))**2<F(24,1000)
    assert 2*high*(F(52,100)-F(52,100)**3/6+F(52,100)**5/120)+2*F(1,1000)<low
    # Hermite and positive-product majorants at the start of the cutoff.
    y=L+8
    B=10**109*F(y,L)**119*product(F(y-i,i)**2 for i in s)
    I=sum((1+(abs(2*sum(F(1,a-i) for i in s if i!=a))+1)*(y-a))
          *product(F(y-i,a-i)**2 for i in s if i!=a) for a in s)
    assert F(119,y)+2*sum(F(1,y-i) for i in s)<3
    assert 2*(1+I+B)*10**150<37**L
    assert 25*comb(24,12)*F(11,10)**25<10**10
    assert 2**12*200*factorial(12)*40**12*12*L**7 < 10**52
    assert 2**12*30*2**14*factorial(12)*10**12 < 7**12 * 9 * 10**20
    assert 2**12*factorial(2)*40**2*L**7 < 10**52
    # Scalar estimates used in the geometry. These are numerical checks
    # only. The walk bijection and packing bounds are proved in the text.
    assert (1+4/low)**2<36 and (1+40/low)**2<2000
    assert 2*high*F(109,200)+(high-low) < F(17,10)
    assert F(17,10)**2<a
    assert 7*F(104,100)>2*F(22,7) and 2*F(22,7)-5*F(104,100)<F(109,100)
    assert 1+2000*(1+10**12)<10**16
    assert 61*8**2+60*8<10**4
    assert 8*(60**2*8**2//2+60*8)+(61*8**2)**2<10**9
    assert 8+8**2<1000
    assert (1+100)*10**20+2*10**11+10**14 < 10**23
    assert 2**12*(1+600+500) < 10**7
    assert 100*10**3+10**4+100 < 10**6
    assert 100*10**9*2000 == 2*10**14
    assert F(4,3)*10**7*(10**6*(10**16+1)+2*10**14)<10**31
    # Angle of a triangle with sides in [low, high]. Enclose cosine
    # and use sin(angle) > 4/5 to differentiate the cosine rule.
    assert 2*low**2-high**2 > 0
    assert (2*high**2-low**2)/(2*low**2) < F(3,5)
    assert (1/low+F(3,5)/low)*F(5,4) < 3
    assert high/low**2*F(5,4) < 3
    assert 3*3 < 10 and 6*10+1 == 61
    assert F(1,3)<(low-F(1,100))**2
    assert F(109,1000)+5*F(24,1000)-F(244,1000)<-F(1,100)
    assert 4/(c0*F(1,10)**2)<200
    assert 200*10**4*10**5 == 2*10**11


def stability_constants():
    """Rational implications of the analytic bounds in Theorems 2 and 3."""
    # For j >= 1, (2j+3)^2 (j+1)^(-11) <= 25 j^(-9).
    pressure=10**3
    assert 25*(1+F(1,8)) < pressure
    local, walk, bump = 10**23, 10**31, 9*10**20
    freq = 10**5
    # Units are N times the short cost for the dilation estimate.
    dilation=3*10**75
    assert 3*(freq+walk*bump*local) < dilation
    comparison=6*10**77
    assert walk*local == 10**54
    assert F(pressure*dilation,6) == 5*10**77
    assert walk*local+F(pressure*dilation,6) < comparison
    tail_loss = comparison*F(2,10**88)
    signed_loss = comparison*F(1,10**80)
    assert tail_loss == F(12,10**11) < F(2,10**5)
    assert signed_loss == F(6,1000)  # 0.006
    assert 1-F(2,10**5)-signed_loss > F(99,100)
    # 1.7 < sqrt(3) < 1.8 bounds the closed neighborhood radius.
    assert 17**2 < 300 < 18**2
    assert F(1001,1000)<F(27,20)<F(28,20) and F(28,20)**2<F(29,10)
    assert (1+4/F(999,1000))**2 < 36
    centers, multiplicity, error = 1+36, 1+6, 1+6*10
    assert (centers+ multiplicity*error**2)*local < 3*10**27


def main():
    if not __debug__:
        raise RuntimeError('Assertions are required. Run python3 verify.py without -O.')
    s=shells(60)
    analytic_constants(s)
    stability_constants()
    print("Signed comparison, perturbation margin and defect constants passed.",flush=True)
    print('Shell list, kernel bounds, cutoff majorants and margins passed.',flush=True)
    prec=1960
    rows=solve(s,prec)
    assert len(rows)==240 and all(len(row)==120 for row in rows)
    assert all(a<=b for row in rows for a,b in row)
    print('Both 120 by 120 interval systems solved with nonzero pivots.',flush=True)
    sign_check(rows,s,2<<prec)
    second=direct(rows,s,prec)
    print('Ordinary-power residual and all 120 value/derivative columns passed.',flush=True)
    sign_check(second,s,10**300)
    print('All 240 coefficient bounds passed through order 900 and the affine tail.')
    print('PASS. The geometric, Poisson and limiting arguments are analytic.')

if __name__=='__main__':
    main()
