"""Smaller conditional coefficients from interval bounds on field derivatives."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projection import *
L1,L2=F(88500),F(569)


@lru_cache(None)
def h_min(rg,q):
    lo,hi=rg
    # Integral of ((1-u)n+u t)^2, minimized over n, with t=q fixed.
    n=max(lo,min(-q/2,hi))
    # Replacing t=q by t in [q-T,q+T] costs at most 2T by Lipschitz.
    return max(F(1),1/(1-(q*q+n*q+n*n)/3+2*T))


@lru_cache(None)
def groups():
    v1={(l,y):inc(bounds([v(l,y,z,Q[l,j]) for j,z in PAIRS])) for l,y in PAIRS}
    v2={y:bounds([s for l in range(2) for s in v1[l,y]]) for y in range(2)}
    v3=bounds([s for l in range(2) for s in v2[l]])
    return v1,v2,v3


@lru_cache(None)
def middle(y):
    v1,v2,v3=groups()
    k3=rough(bounds_h(v3,R)/(4*GAMMA))
    d2=(U[1,y]-U[0,y])/(Q[0,y]-Q[1,y])
    a2=ALPHA*(1-y)
    u2=GAMMA*(R-a2)
    g2=d2-abs(u2)*(abs(a2)+T+1)/(1-(abs(a2)+T)**2)
    c2=d2+T-GAMMA
    vals=[]
    for h in [h_min(v2[y],a2),bounds_h(v2[y],a2)]:
        w=L2*h
        den=4*(w*g2-k3*c2*c2)
        assert den>0
        vals.append(k3+extreme([w-2*k3*(c2-s) for s in (0,3*T)])**2/den)
    return max(vals),d2


def inputs(l,y,z,j,num):
    v1,v2,v3=groups()
    k2,d2=middle(y)
    d1,d10=physical_coefficients(l,y,12*num,12*j,12*(j+1),(z,))
    c21=extreme(difference(inc((d2,d2)),d1))
    rg=v1[l,y]
    q=Q[l,y];u=U[l,y]
    xrg=difference(rg,inc((q,q)))
    cu=u/(3*(1-(abs(q)+T)**2)*(1-extreme(rg)**2))
    corr=max(F(0),cu*xrg[0],cu*xrg[1])
    return k2,d1,d10,c21,rg,q,u,corr


def block(l,y,z,j,num):
    k2,d1,d10,c21,rg,q,u,corr=inputs(l,y,z,j,num)
    c0=extreme(d10)
    best=0
    for plus in (True,False):
        subrg=(rg[0],q+T) if (u>0)!=plus else (q-T,rg[1])
        g1=F('.00594')
        c10=c0
        if plus:
            c10=extreme([k+z0 for k,z0 in product(d10,[F(0),corr])])
        else:
            g1=max(g1,d1[0]-u*q/(1-q*q)-100*T)
        for h in (h_min(subrg,q),bounds_h(subrg,q)):
            w=L1*h
            den=4*(w*g1-k2*c21*c21)
            assert den>0
            best=max(best,k2*c0*c0+(w*c10+2*k2*c0*c21)**2/den)
    return rounded(best)


@lru_cache(None)
def KTABLE2(l,num=8):
    low,high=Q[l,1],Q[l,0]
    def grid(j):return low+F(j,num)*(high-low)
    return tuple((grid(j),grid(j+1),
                  *(block(l,y,z,j,num) for y,z in PAIRS)) for j in range(num))


@lru_cache(None)
def velocity_costs(l,y,z,j,num,subdiv=8):
    k2,d1,d10,c21,rg,q,u,corr=inputs(l,y,z,j,num)
    c0=extreme(d10)
    groups=[]
    for plus in (True,False):
        sign=(1 if (u>0)==plus else -1)
        cap=(rg[1]-q+T) if sign>0 else (q-rg[0]+T)
        for idx in range(subdiv):
            a,b=F(idx,subdiv)*cap,F(idx+1,subdiv)*cap
            lo,hi=bounds((q+sign*a,q+sign*b))
            subrg=(lo-T,hi+T)
            c10=c0
            hi1=bounds_h(subrg,q)
            lower=d1[0]-u*q/(1-q*q)-100*T
            if plus:
                lower-=abs(u)*hi1*b/(3*(1-(abs(q)+T)**2))
                c10=extreme([k+z0 for k,z0 in product(d10,[F(0),corr])])
            else:
                # L'(x) >= .1 for all arguments on this interval.
                lower+=abs(u)*a/10
            g1=max(F('.00594'),lower)
            for h in (h_min(subrg,q),hi1):
                w=L1*h
                L=w*c10+2*k2*c0*c21
                G=w*g1-k2*c21*c21
                assert G>0
                groups.append((a,b,L,G,L/(2*G)))
    return k2*c0*c0,groups


def capped(l,y,z,j,num,sm,sb):
    # The extrema of v(b)-v(m) for m in sm and b in sb occur at corners.
    vm=[v(l,y,z,t) for t in sm]
    vb=[v(l,y,z,t) for t in sb]
    lo,hi=difference(bounds(vb),bounds(vm))
    smin=max(F(0),lo,-hi)
    smax=max(hi,-lo)
    assert smax>0
    fixed,groups=velocity_costs(l,y,z,j,num)
    best=0
    for a,b,L,G,optimal in groups:
        t=max(a/smax,optimal)
        if smin>0:t=min(b/smin,t)
        best=max(best,(L-G*t)*t)
    return rounded(fixed+best)


@lru_cache(None)
def KTABLE3(l,num=16):
    lo,hi=Q[l,1],Q[l,0]
    grid=[lo+F(j,num)*(hi-lo) for j in range(num+1)]
    seq=list(zip(grid,grid[1:]))
    return tuple((*m,*b,*(capped(l,y,z,j,num,m,b) for y,z in PAIRS))
                 for j,m in enumerate(seq) for b in seq)


if __name__=='__main__':
    for l in (0,1):
        print('Class',l)
        for *_,km,kp,kq,kr in KTABLE2(l):
            print(km,kp,kq,kr)
        records=KTABLE3(l,16)
        assert all(x>0 for row in records for x in row[-4:])
        print('16 x 16 cell maxima',*(max(row[i] for row in records) for i in range(4,8)))
    print('PASS')
