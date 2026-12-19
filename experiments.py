#!/usr/bin/env python3
"""How Much Is Adaptive Measurement Order Worth? — Matin Azadmanesh.

Standalone Python 3.9+ replication. Standard library only. No downloads.
    python3 experiments.py check
    python3 experiments.py certify --power 6 --dimension 1000
    python3 experiments.py simulate --trials 10000 --csv results.csv
The certificate verifies the numerical inequalities. Simulation is descriptive.
See README.md for definitions, rounding conventions and limitations.
"""
import argparse
import csv
import math
import random
from pathlib import Path

# Part I. Outward bounds and the finite comparison. Constants are integers.
from math import isqrt
from fractions import Fraction as F

if not __debug__: raise RuntimeError("Run without -O")
# cdf step 1/N, internal scale B, external scale P
N=10000
B=10**60
P=10**18
def ceildiv(a,b):return -(-a//b)
def scaled_exp(x,n=100):
    # positive x, return rational bounds for exp(x)
    term=total=F(1)
    for j in range(1,n+1):
        term=term*x/j
        total+=term
    assert x<n+2
    return total,total+term*x/(n+1)/(1-x/(n+2))
def atan(q):
    t=sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(20))
    return t,t+F(1,41*q**41)
SCALE=10**6
def setup():
    a,b=atan(5);c,d=atan(239)
    assert F(3989422,10**7)**2*2*(16*b-4*c)<1<F(3989423,10**7)**2*2*(16*a-4*d)
    lo,hi=scaled_exp(F(1,2*N*N),10)
    ql,qh=int(B/hi),int(B/lo)+1
    dl,dh=3989422*(B//10**7),3989423*(B//10**7)
    low,high=[dl],[dh]
    rl,rh=ql,qh
    for i in range(1,10*N+1):
        dl=dl*rl//B;dh=ceildiv(dh*rh,B)
        low.append(dl);high.append(dh)
        rl=rl*ql*ql//(B*B);rh=ceildiv(rh*qh*qh,B*B)
    # survival tail at 10 from Mills. Integrate monotone density backwards.
    l=0;h=ceildiv(high[-1]*N,10)
    L=[0]*(10*N+1);H=L.copy()
    for k in range(10*N,-1,-1):
        if k<10*N:
            l+=low[k+1]; h+=high[k]
        L[k]=l*P//(B*N); H[k]=ceildiv(h*P,B*N)
    assert H[-1]<=1
    L[0]=H[0]=P//2
    return L,H,[i*P//B for i in low],[ceildiv(i*P,B) for i in high]
L,H,DLO,DHI=setup()
def cdf_lo(i):
    if i<0:return L[-i] if -i<=10*N else 0
    return P-H[min(i,10*N)]
def cdf_hi(i):return P-cdf_lo(-i)
def sqrt_up(n,d):
    i=isqrt(n//d)
    return i+(i*i*d<n)
# Times and cutoffs in thousandths. The price is in ten-thousandths.
UNIT=1000
# Per row: floor(1e6*b), 1000*q, price, z endpoints, first screen,
# second cutoff, test times, test cutoffs, survey cutoff, survey excess.
configs={
 3:(3716922,418,692,1,5,170,903,1697,
    (322,337,425,440,521,659,841),(3445,5717,5717,3892,3660,3641,3387),4100,500),
 6:(5256521,425,365,3,7,120,1450,2911,
    (337,415,487,571,672,791,940),(5161,5251,5169,5150,5172,5220,4991),5500,10),
 12:(7433844,415,166,6,9,105,2265,4652,
    (408,508,601,705,841,1068,1500),(7339,7290,7270,7288,7335,7373,7288),7600,10)
}

def lower(inv_alpha,bh,q,price,z0,z1):
    den=1000
    step=2000 # integration mesh, independent of the action mesh
    # shifts ceil(N * bh/SCALE * sqrt(t/u))
    shifts=[[sqrt_up((N*bh)**2*i*ud,SCALE*SCALE*step*un) for i in range(1,2*step+1)]
            for un,ud in [(1,2),(25,1)]]
    def bound(z):
        # z lower in each cell; returns scaled lower bound for the two-effect mixture
        acc=0;vmin=10**50
        for i,j in zip(*shifts):
            v=2*q*cdf_lo(z-i)+(den-q)*cdf_lo(z-j)
            vmin=min(vmin,acc+step*v)
            acc+=v
        return min(vmin,acc)
    # All quantities use the same denominator before subtracting the price and sign error.
    minval=10**60
    for z in range(z0*N,z1*N,20):
        pmin=cdf_lo(-z-20)
        v=bound(z)*10000+pmin*inv_alpha*price*den*step
        minval=min(v,minval)
    minval=min(minval,bound(z1*N)*10000,cdf_lo(-z0*N)*inv_alpha*price*den*step)
    lb=F(minval,P*den*step*10000)-F(price,10000)-F(3*(den+q),inv_alpha*den)
    return lb

def root(x):
    return isqrt(x*SCALE*SCALE//UNIT)

def upper(inv_alpha,bl,bh,a,c,C,times,cuts,hS,extra):
    m,T=times[0],times[-1]
    assert 0<a<m<T and len(times)==len(cuts)==7 and 0<C<cuts[0]
    assert all(x<y for x,y in zip(times,times[1:]))
    assert N%UNIT==0
    assert 0<c and all(0<h<11*UNIT for h in cuts)
    hs=F(hS,UNIT)
    phi0=F(3989423,10**7)
    err=sum(F(cdf_hi(-h*N//UNIT),P) for h in cuts)+2*phi0/(hs*scaled_exp(hs*hs/2)[0])
    assert err<F(1,inv_alpha) and hs>=2
    if inv_alpha==10**6:
        assert 8*F(cdf_hi(-518*N//100),P)+2*phi0/(hs*scaled_exp(hs*hs/2)[0])<F(1,inv_alpha)
    gap=2*F(bl,SCALE)-hs
    assert gap>0 and phi0/(gap*(scaled_exp(gap**2/2)[0]-1)) < F(extra,SCALE)
    # Y bins for the second standardized sum. Above 11 we omit negative costs.
    h0=cuts[0]*N//UNIT
    ystep=40
    bins=[]
    for start,end in ((C*N//UNIT,h0),(h0,11*N)):
        for y in range(start,end,ystep):
            Y=min(y+ystep,end)
            # Probability of passing the positive first screen given Y=y.
            # g(y) = Phi((sqrt(a)y-c sqrt(m))/sqrt(m-a)).
            l=root(a)*y-(c*N//UNIT)*(root(m)+1)
            r=(root(a)+1)*Y-(c*N//UNIT)*root(m)
            gmin=cdf_lo(l//(root(m-a)+(l>=0)))
            gmax=cdf_hi(ceildiv(r,root(m-a)+(r<0)))
            bins.append((y,Y,gmin,gmax))
    # In units 1/UNIT the cost difference from taking an immediate survey
    # at m is -UNIT + dt_1 + sum_j w_j * Q_j. At y >= h0 it is just -UNIT.
    coef=[]
    for j in range(1,len(times)):
        t=times[j];w=times[j+1]-t if t<T else UNIT
        coef.append(((cuts[j]*N//UNIT)*(root(t)+1),t-m,root(t-m),w))
    J=500 # drift step 1/J
    rm=root(m)
    top=F(0);arg=None
    first=J*bl//(5*SCALE)
    last=sqrt_up(2*(J*bh)**2,SCALE*SCALE)
    for k in range(first,last):
        # Bound first-screen probability by bounding each tail separately.
        alo=k*N*root(a)//(J*SCALE)
        ahi=ceildiv((k+1)*N*(root(a)+1),J*SCALE)
        p1=cdf_hi(ahi-c*N//UNIT)+cdf_hi(-alo-c*N//UNIT)
        ml=k*N*root(m)//(J*SCALE)
        mh=ceildiv((k+1)*N*(root(m)+1),J*SCALE)
        minus=cdf_hi(-C*N//UNIT-ml)
        base=(UNIT+a)*P+(m-a)*p1+(T-m)*minus
        integral=0
        terms=[(h-k*N*length*SCALE//(J*UNIT),den,w) for h,length,den,w in coef]
        for y,Y,gmin,gmax in bins:
            if y>=h0:
                diff=-UNIT*P
            else:
                diff=(times[1]-m-UNIT)*P
                for v,den,w in terms:
                    # upper CDF at d=k/J, second statistic y/N
                    num=v-y*rm
                    diff+=w*cdf_hi(ceildiv(num,den+(num<0)))
            if diff<0:
                far=max(abs(y-mh),abs(Y-ml))
                density=DLO[far] if far<=10*N else 0
                g=gmin
            else:
                near=max(0,y-mh,ml-Y)
                density=DHI[min(near,10*N)]
                g=gmax
            integral+=(Y-y)*diff*density*g
        v=F(base,UNIT*P)+F(integral,N*UNIT*P**3)+F(extra,SCALE)
        norm=max(F(1),F(((k+1)*SCALE)**2,(J*bl)**2))
        if norm*v>top: top,arg=norm*v,k
    return top,arg,J,err

def single_screen(inv_alpha,bl,bh):
    # Old policy at d=3.1. Time in thousandths. Integrate over pilot noise.
    assert bl>3100000 and bh<5*3100000 and N%10000==0
    shift=31*N*root(200)//(10*SCALE)
    start=244*N//100-ceildiv(31*N*(root(200)+1),10*SCALE)
    assert start>0
    pos=cdf_lo(shift-244*N//100)
    neg=cdf_hi(-shift-244*N//100)
    value=F(6*(P-neg)+4*pos,5*P)-F(17,10*inv_alpha)
    for t in range(300,1001,100):
        total=cdf_hi(-8*N)*N*P
        base=31*N*t*SCALE//(10*UNIT)-(518*N//100)*root(t)
        for x in range(start,8*N,10):
            y=min(x+10,8*N)
            num=base+y*(root(200)+1)
            upper_arg=ceildiv(num,root(t-200)+(num<0))
            total+=(y-x)*DHI[x]*cdf_hi(upper_arg)
        value-=F((2*UNIT-t)*total,UNIT*N*P**2)
    return value

def weight_cap(bl):
    # Arbitrary distributions over effects, any nonnegative price.
    # For 1/2 <= u <= 1 write x = 1/u, x in [1,2].
    prob=F(60385,100000); t=F(64364,100000); z=46506
    assert N==10000 and prob*10**6*cdf_hi(-z)<=P
    # Upper left sums for the primitive of Phi(z/N - b sqrt(v)).
    def up(num,den):
        return cdf_hi(z-isqrt(bl*bl*N*N*num//(SCALE*SCALE*den)))
    sums=[0]
    for i in range(2*N):
        sums.append(sums[-1]+up(i,N))
    top=1+prob*t # u >= 1, use B <= 1+t
    for j in range(N,2*N):
        index=ceildiv(t.numerator*(j+1),t.denominator)
        f=up(t.numerator*j,t.denominator*N)
        val=(1-prob)*F(j+1,N)+prob*F(sums[index]+(j+1)*f,N*P)
        top=max(top,val)
    return top


# Fixed schedule: mixing probability, times, boundaries (all thousandths).
plans = {
    3: (803,(149,198,261,345,454,590),(4725,4280,3946,3724,3609,3132)),
    6: (694,(270,341,412,489,573,667),(5377,5237,5161,5128,5130,4793)),
    12: (647,(347,413,475,537,606,686),(7385,7319,7293,7289,7305,7065))
}

def fixed_upper(power):
    bl,_,_,_,_,_,_,_,_,_,hS,extra=configs[power]
    p,t,h=plans[power]
    hs=F(hS,UNIT)
    assert len(t)==len(h)==6 and all(x<y for x,y in zip(t,t[1:]))
    err=F(2*3989423,10**7)/(hs*scaled_exp(hs**2/2)[0])
    err+=F(p,UNIT)*sum(F(cdf_hi(-x*N//UNIT),P) for x in h)
    assert err*10**power<1
    J=5000
    top=0
    for k in range(J*bl//(5*SCALE),sqrt_up(2*(J*(bl+1))**2,SCALE*SCALE)):
        cost=t[0]*P*(SCALE//UNIT)
        for j in range(6):
            arg=h[j]*N//UNIT-k*N*root(t[j])//(J*SCALE)
            weight=(t[j+1]-t[j])*(SCALE//UNIT) if j<5 else SCALE+extra
            cost+=weight*cdf_hi(arg)
        raw=F((UNIT-p)*(SCALE+extra)*P+p*cost,UNIT*SCALE*P)
        top=max(top,raw*max(1,F(((k+1)*SCALE)**2,(J*bl)**2)))
    return top

# Strong weight /1000, weak drift /1000, report price /10000.
relax={3:(356,1602,513),6:(329,3440,262),12:(311,5682,130)}

def adaptive_floor(power):
    """A one-sided Bellman recursion under the null. See Appendix C."""
    bl=configs[power][0]
    p,v,price=relax[power]
    assert (bl+1)*UNIT<=5*SCALE*v and v*SCALE<bl*UNIT
    R=64; D=400  # time step 1/R, spatial step 1/D
    S=10**36; n=12*D; radius=D
    def ex(x):
        lo,hi=scaled_exp(abs(x),48)
        return int(S*lo) if x>=0 else int(S/hi)
    def component(dl,dh,w):
        # Lower bounds for exp(+/-d x) and exp(-d^2 dt/2).
        u=ex(dl/D); z=ex(-dh/D)
        down=ex(-dh**2/(2*R))
        a=b=S; values=[]
        for j in range(n+1):
            values.append((a+b)*w//(2*UNIT))
            a=a*u//S; b=b*z//S
        factors=[S]
        for j in range(2*R):
            factors.append(factors[-1]*down//S)
        return values,factors
    lo=isqrt(2*bl**2); hi=isqrt(2*(bl+1)**2)+1
    U,fu=component(F(lo,SCALE),F(hi,SCALE),2*p)
    V,fv=component(F(v,UNIT),F(v,UNIT),UNIT-p)
    # Jensen for a triangular density and a spatial interpolation discount.
    assert isqrt(R)**2==R and hi<11*SCALE
    penalty=F(R,12*D**2)+F(121,8*D**2)
    weights=[ex(-F(j*j*R,2*D**2)-penalty)*isqrt(R)*3989422//(D*10**7)
             for j in range(-radius,radius+1)]
    fee=price*(10**power)*S//20000
    # Polynomial multiplication. Bound each coefficient to prevent carries.
    width=((fee*sum(weights)).bit_length()+7)//8
    def pack(arr):
        return int.from_bytes(b"".join(i.to_bytes(width,"little") for i in arr),"little")
    kernel=pack(weights)
    f=[0]*(n+1)
    for i in reversed(range(2*R)):
        padded=f[radius:0:-1]+f
        raw=(pack(padded)*kernel).to_bytes((len(padded)+2*radius)*width,"little")
        for j in range(n+1):
            pos=(2*radius+j)*width
            future=int.from_bytes(raw[pos:pos+width],"little")//S
            g=(fu[i]*U[j]+fv[i]*V[j])//S
            f[j]=min(g,fee,g//R+future)
    return F(f[0],S)-F(price,10000)-F(UNIT+p,UNIT*R)


# Paper entries in millionths, followed by percent limits in basis points.
targets = {
    3:  (1343205,1469920,1158851,1322912,151,2117),
    6:  (1387297,1463997,1146521,1275440,806,2169),
    12: (1397075,1444554,1118182,1232556,1177,2260),
}

def check(power,dimension):
    inv_alpha=10**power
    bl,q,price,z0,z1,a,c,C,times,cuts,hS,extra=configs[power]
    bh=bl+1
    assert scaled_exp(F(bl**2,2*SCALE*SCALE))[1]<inv_alpha<scaled_exp(F(bh**2,2*SCALE*SCALE))[0]
    print(f"alpha=1e-{power}   s={dimension}   checking bounds ...",flush=True)
    lb=lower(inv_alpha,bh,q,price,z0,z1)
    ub,k,J,err=upper(inv_alpha,bl,bh,a,c,C,times,cuts,hS,extra)
    if power==6:
        old=single_screen(inv_alpha,bl,bh)
        cap=weight_cap(bl)
        assert old*SCALE>=1281926 and cap*SCALE<=1388739 and 1-ub/old>F("0.005")
        print("  Earlier rule >= 1.281926     Lemma 8 ceiling <= 1.388739")
    top=fixed_upper(power)
    bottom=adaptive_floor(power)
    lf,uf,la,ua,lo,hi=targets[power]
    assert lb*SCALE>=lf and ub*SCALE<=ua and top*SCALE<=uf and bottom*SCALE>=la
    assert 10000*(lf-ua)>lo*lf and 10000*(uf-la)<hi*uf
    assert inv_alpha*err*SCALE<={3:994178,6:991389,12:981654}[power]
    add=0 if dimension%UNIT==0 else F(2,dimension)
    def down(v): return (v*SCALE)//1
    def up(v): return -down(-v)
    print("  Certified cost intervals in millionths")
    print("  fixed    ",lf,up(F(uf,SCALE)+add))
    print("  adaptive ",la,up(F(ua,SCALE)+add))
    # Zero is always a lower bound because the adaptive class contains the fixed class.
    gain_lo=max(0,down(1-(ua+SCALE*add)/F(lf)))
    gain_hi=up(1-F(la)/(uf+SCALE*add))
    print(f"  Saving in percent [{gain_lo/10000:.4f}, {gain_hi/10000:.4f}]")
    print(f"  Largest enclosure on drift cell [{k}/{J}, {k+1}/{J}]")
    print("  PASS",flush=True)


def check_deadlines():
    """Check all numerical inequalities for the finite separation with rational arithmetic.
    Python >=3.9. No external packages. This is not a verifier of the analytic proofs.
    """
    from fractions import Fraction as Q
    from math import isqrt
    if not __debug__: raise RuntimeError("Do not disable assertions.")
    def atan(q):
        # Alternating expansion of atan(1/q).
        t = sum(Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(30))
        return t,t+Q(1,61*q**61)
    a,b = atan(5)
    c,d = atan(239)
    pi_low,pi_high = 16*a-4*d,16*b-4*c
    M=10**30
    def sqrt_down(x):
        return Q(isqrt((x.numerator*M*M)//x.denominator),M)
    low=sqrt_down(1/(2*pi_high))
    high=sqrt_down(1/(2*pi_low))+Q(1,M)
    def Phi(x):
        # Integrate exp(-u^2/2) by its Taylor expansion with signed remainder.
        if x<0:
            l,h=Phi(-x)
            return 1-h,1-l
        assert x<=4
        v=Q(0);t=x
        for j in range(70):
            v+=t/(2*j+1)
            t*=-x*x/(2*(j+1))
        assert t>=0 and v>=0
        return Q(1,2)+low*v,Q(1,2)+high*(v+t/141)
    def F(x):return Phi(Q(x))[0]
    def G(x):return Phi(Q(x))[1]
    def report(k,l,h):
        print(k,'outward bounds in units of 1e-9',l*10**9//1,-((-h*10**9)//1))
    for x in ['-4','-3.7','1.1','1.6','-1.44','-1.7','-1.6','0.01','-3','0.15','-2.85']:
        report('Phi('+x+')',*Phi(Q(x)))
    alpha=Q(1,10000)
    assert 2*G('-4')<alpha<F('-3.7')
    assert Q('5.6')**2/500 < Q('.26')**2
    early=F('1.1')+F('1.6')-1
    late=1-G('-1.44')-G('-1.7')-G('-1.6')
    assert early>Q('.809') and late>Q('.825')
    for z,h,r1,r2,u1,u2,bound in [
        ('5.6','.15','3.71','.70','.01','-3','1.506'),
        ('7.7','0','3.85','.85','.15','-2.85','1.563')]:
        z,h,r1,r2,u1,u2,bound=map(Q,(z,h,r1,r2,u1,u2,bound))
        assert Q('.8')+h < 1
        assert z*z*(Q('.2')+h)/Q('.8') <= r1*r1
        assert z*z*(Q('1.2')+h)/100 <= r2*r2
        assert r1-Q('3.7')==u1 and r2-Q('3.7')==u2
        assert 1+G(u1)+G(u2)<bound<Q('1.6')
        print('Verified fixed-schedule power sum below',bound)
    assert Q('7.7')/Q('5.6')==Q(11,8)
    print('PASS')


# Part II. Reference policies and experiments. All observations here use floats.
def decide(coarse, survey, power=6, dimension=1000, fixed=False, rng=None):
    """Return (sign, reading count, survey count).

    coarse(n) supplies a sum of n new N(theta/10,1) readings. survey() supplies
    a sum of one new reading per component. The independent RNG supplies the
    initial allocation coin and the Gaussian bridge used for fractional times.
    """
    s=dimension
    if not isinstance(s,int) or s<3:
        raise ValueError("dimension must be an integer >= 3")
    if rng is None:
        rng=random
    _,_,_,_,_,a,c,C,times,cuts,hs,_=configs[power]
    n=last=0
    right=left=0.0

    def read(t):
        # x and last are measured in thousandths of a physical observation.
        nonlocal n,right,left,last
        x=t*s
        whole,rem=divmod(x,1000)
        if not rem:
            if whole>n:
                right+=coarse(whole-n)
            n=whole
            left=right
        else:
            if whole>=n:
                if whole>n:
                    right+=coarse(whole-n)
                left=right
                last=whole*1000
                right+=coarse(1)
                n=whole+1
            # Several queries can share one physical increment.
            assert last<x<1000*n
            ratio=(x-last)/(1000*n-last)
            sd=math.sqrt((x-last)*(1-ratio)/1000)
            left+=ratio*(right-left)+rng.gauss(0,sd)
        last=x
        return left/math.sqrt(x/1000)

    if fixed:
        pf,times,cuts=plans[power]
        if rng.random()<pf/1000:
            for t,h in zip(times,cuts):
                y=read(t)
                if abs(y)>=h/1000:
                    return (1 if y>0 else -1),n,0
    else:
        y=read(a)
        if abs(y)>=c/1000:
            direction=1 if y>0 else -1
            for j,(t,h) in enumerate(zip(times,cuts)):
                y=read(t)
                if j==0 and direction*y<C/1000:
                    break
                if abs(y)>=h/1000:
                    return (1 if y>0 else -1),n,0

    total=0.0
    ell=0
    while True:
        ell+=1
        total+=survey()
        z=total/math.sqrt(ell*s)
        if abs(z)>=math.sqrt((hs/1000)**2+4*math.log(ell)):
            return (1 if z>0 else -1),n+ell*s,ell


def smoke():
    """Deterministic route checks, including sign reversal and shared increments."""
    count=0
    for power in configs:
        _,_,_,_,_,a,c,C,times,cuts,hs,_=configs[power]
        def trace(zs,surveys,expected):
            nonlocal count
            ends=iter([a]+list(times))
            vals=list(zs)
            survey_vals=list(surveys)
            prev=0
            current=0.
            def coarse(n):
                nonlocal prev,current
                end=next(ends)
                assert n==end-prev
                prev=end
                old,current=current,vals.pop(0)*math.sqrt(end)
                return current-old
            def full():
                return survey_vals.pop(0)*math.sqrt(1000)
            assert decide(coarse,full,power)==expected
            assert not vals and not survey_vals
            count+=1
        mid=(C+cuts[0])/2000
        trace([0],[0,13],(1,a+2000,2))
        trace([8,0],[-9],(-1,times[0]+1000,1))
        trace([8,-9],[9],(1,times[0]+1000,1))
        trace([-8,9],[-9],(-1,times[0]+1000,1))
        trace([8,mid]+[0]*6,[-9],(-1,times[-1]+1000,1))
        trace([8,mid,-9],[],(-1,times[1],0))
        for sign in (-1,1):
            for j,end in enumerate(times):
                zs=[sign*8]+([sign*mid]+[0]*(j-1) if j else [])+[sign*9]
                trace(zs,[],(sign,end,0))
        for size in (3,99,1000,2500,10**6):
            for fixed in (True,False):
                for sign in (-1,1):
                    used=[0]
                    def strong(n):
                        assert n>0
                        used[0]+=n
                        return sign*100*n
                    out=decide(strong,lambda:0,power,size,fixed,random.Random(1))
                    t=plans[power][1][0] if fixed else times[0]
                    assert out==(sign,used[0],0) and used[0]==(t*size+999)//1000
                    count+=1
        assert decide(lambda n:0,lambda:10000,power,1000,True,random.Random(2))==(1,1000,1)
        count+=1
    print("PASS.",count,"policy traces")


def simulate(args):
    """Independent streams per row. Resume only complete rows matching the run key."""
    fields=['power','dimension','policy','u','trials','seed','mean_normalized',
            'standard_error','survey_fraction','mean_surveys','wrong_signs']
    path=args.csv
    done=set()
    if path.exists() and path.stat().st_size:
        with path.open(newline='',encoding='utf-8') as f:
            rows=csv.DictReader(f)
            if rows.fieldnames!=fields:
                raise ValueError("Existing CSV schema differs. Use a fresh output path.")
            for row in rows:
                if None in row or any(row[k] in (None,'') for k in fields):
                    raise ValueError("Incomplete CSV row. Inspect the last record before resuming.")
                done.add(tuple(row[k] for k in fields[:6]))
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('a',newline='',encoding='utf-8') as f:
        writer=csv.writer(f)
        if not f.tell():
            writer.writerow(fields)
        for k in ([args.power] if args.power else configs):
            s=args.dimension
            b=math.sqrt(2*k*math.log(10))
            for u in args.u:
                drift=b/math.sqrt(u)
                for mode in ('fixed','adaptive'):
                    key=tuple(map(str,(k,s,mode,u,args.trials,args.seed)))
                    if key in done:
                        print('Resume: skipping',*key)
                        continue
                    rng=random.Random('|'.join(key))
                    coin=random.Random('choice|'+'|'.join(key))
                    def coarse(n):
                        return rng.gauss(n*drift/math.sqrt(s),math.sqrt(n))
                    def full():
                        return rng.gauss(10*drift*math.sqrt(s),math.sqrt(s))
                    mean=m2=0.0
                    switched=surveys=wrong=0
                    for j in range(1,args.trials+1):
                        sign,cost,ell=decide(coarse,full,k,s,mode=='fixed',coin)
                        x=cost/(s*min(1,u))
                        delta=x-mean
                        mean+=delta/j
                        m2+=delta*(x-mean)
                        switched+=ell>0
                        surveys+=ell
                        wrong+=sign<0
                    se=math.sqrt(m2/((j-1)*j))
                    writer.writerow([*key,mean,se,switched/j,surveys/j,wrong])
                    f.flush()
                    done.add(key)
                    print(f"1e-{k}  u={u:g}  {mode:8}  mean={mean:.6f}  SE={se:.6f}",flush=True)
    print("Saved",path)


def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command",choices=("check","certify","simulate"),nargs="?",default="check")
    parser.add_argument("--power",type=int,choices=(3,6,12),help="alpha=10^(-power), default all three")
    parser.add_argument("--dimension",type=int,default=1000)
    parser.add_argument("--seed",type=int,default=20261219)
    parser.add_argument("--trials",type=int,default=10000)
    parser.add_argument("--u",type=float,nargs="+",default=[.5,.6,.75,1.,1.5,2.,3.,5.,10.,25.])
    parser.add_argument("--csv",type=Path,default=Path("results.csv"))
    args=parser.parse_args()
    if args.dimension<3 or args.trials<2 or not all(.5<=u<=25 for u in args.u):
        parser.error("Require dimension >= 3, trials >= 2, and u in [0.5,25].")
    if args.command=="simulate":
        simulate(args)
        return
    smoke()
    check_deadlines()
    if args.command=="certify":
        for k in ([args.power] if args.power else configs):
            check(k,args.dimension)


if __name__=="__main__":
    main()
