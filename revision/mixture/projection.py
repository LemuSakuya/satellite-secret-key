"""Exact scalar bounds for the three projected divergences."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'root'))
from sharp import Q,R,ALPHA,GAMMA,U,values,ah,v,D_RAW,UNIT,S

if not __debug__: raise SystemExit("Enable assertions")
T=F(1,10**10)
PAIRS=tuple(product((0,1),repeat=2))


def extreme(d):return max(abs(x) for x in d)
def difference(x,y):return x[0]-y[1],x[1]-y[0]
def bounds(d):return min(d),max(d)
def rough(x,den=100000):return -((-x*den)//1)/F(den)
def inc(d):return d[0]-T,d[1]+T


@lru_cache(None)
def bounds_h(rg,q):
    # H' is convex, so maxima of its line average are at endpoints.
    qrg=inc((q,q))
    L = []
    for x,y in product(rg,qrg):
        L.append((ah(x)-ah(y))/(x-y)+F(1,10**24) if abs(x-y)>F(1,10**4)
                 else 1/(1-max(x*x,y*y)))
    out=rough(max(L))
    assert out >=1 and extreme(rg)<F('.92')
    return out

def physical_coefficients(l,y,N=40,start=0,end=None,states=(0,1)):
    a,b=D_RAW[l,y]
    t=Q[l,y]
    u=U[l,y]
    values=[]
    if end is None:end=N
    dclass=inc(bounds([(a+(b-a)*F(k,N))/UNIT for k in (start,end)]))
    assert extreme(dclass)<F('.21')
    for j,z in product(range(start,end),states):
        rr=[F(i,N) for i in (j,j+1)]
        mrg=[Q[l,1]+s*(Q[l,0]-Q[l,1]) for s in rr]
        drg=[(a+(b-a)*s)/UNIT for s in rr]
        vrg=[v(l,y,z,m) for m in mrg]
        erg=bounds([u-d*(v0-t) for d,v0 in product(drg,vrg)])
        assert extreme(erg) < F('.34') and erg[0]*erg[1]>0
        sign=1 if erg[0]>0 else -1
        rgr=bounds([abs(e)/(1-sign*v0) for v0,e in product(vrg,erg)])
        assert 0<rgr[0]<=rgr[1]<F('.72')
        assert sign == 2*l-1
        old = [v(l,y,z,Q[l,h]) for h in (0,1)]
        assert rgr[1]*max(abs(sign-r) for r in old)<1
        values.extend(difference(inc(bounds(drg)),inc(rgr)))
    return dclass, (min(values),max(values))


def constants(split=False,block=0,num=8,states=(0,1)):
    v1={(l,y):inc(bounds([v(l,y,z,Q[l,j]) for j,z in PAIRS])) for l,y in PAIRS}
    v2={y:bounds([s for l in range(2) for s in v1[l,y]]) for y in range(2)}
    v3=bounds([s for l in range(2) for s in v2[l]])
    h3=bounds_h(v3,R)
    g3=GAMMA
    k3=rough(h3/(4*g3))
    assert k3<600
    out=[]
    for l,y in PAIRS:
        if split:
            d1,d10=physical_coefficients(l,y,12*num,12*block,12*(block+1),states)
        else:
            d1,d10=physical_coefficients(l,y)
        d2=(U[1,y]-U[0,y])/(Q[0,y]-Q[1,y])
        assert 0<d2<1
        a2=ALPHA*(1-y)
        u2=GAMMA*(R-a2)
        g2=d2-abs(u2)*(abs(a2)+T+1)/(1-(abs(a2)+T)**2)
        assert g2>F('.58')
        c2=d2+T-g3
        c21=extreme(difference(inc((d2,d2)),d1))
        rg=v1[l,y]
        q=Q[l,y]
        xrg=difference(rg,inc((q,q)))
        # Bound the extra term u C'(xi) (n_1-q_1), retaining its sign.
        cu=U[l,y]/(3*(1-(abs(q)+T)**2)*(1-extreme(rg)**2))
        addons=[F(0),cu*xrg[0],cu*xrg[1]]
        if split:addons=[x for x in addons if x>=0]
        c10=extreme([k+z for k,z in product(d10,addons)])
        # At time zero the row margin exceeds .00595 (sharp.py).
        g1=F('.00594')
        h1=bounds_h(rg,q)
        h2=bounds_h(v2[y],a2)
        out.append((k3,g2,c2,h2,g1,c10,extreme(d10),c21,h1))
    return out


def evaluate(record,l1,l2):
    k3,g2,c2,h2,g1,c10,c0,c1,h1=record
    # exact use of the signed cancellation on adjoining levels
    def stage_two(w):
        den=4*(w*g2-k3*c2*c2)
        if den<=0:return None
        # max over d_2−d_3 in [c2−3T,c2]
        return k3+extreme([w-2*k3*(c2-h) for h in (0,3*T)])**2/den
    k2=[stage_two(l2*h) for h in (1,h2)]
    if None in k2:return None
    k2=max(k2)
    def stage_one(w):
        den=4*(w*g1-k2*c1*c1)
        if den<=0:return None
        return k2*c0*c0+(w*c10+2*k2*c0*c1)**2/den
    ans=[stage_one(l1*h) for h in (1,h1)]
    if None in ans:return None
    return max(ans)

def field_range(coeff,a,b,rho,levels=4):
    # Bound 2 rho H - J on a full Bernstein interval.
    if levels==0:
        return 2*rho*(ah(a)-F(1,10**26))-max(coeff),2*rho*(ah(b)+F(1,10**26))-min(coeff)
    m=(a+b)/2
    left,right=[coeff[0]],[coeff[-1]]
    while len(coeff)>1:
        coeff=[(x+y)/2 for x,y in zip(coeff,coeff[1:])]
        left.append(coeff[0])
        right.append(coeff[-1])
    u=field_range(left,a,m,rho,levels-1)
    v0=field_range(right[::-1],m,b,rho,levels-1)
    return min(u[0],v0[0]),max(u[1],v0[1])


WEIGHTS=(F(132000),F(612))
SECTIONS=8
def rounded(x):
    assert x is not None and x>0
    return 1000*(1+x//1000)
@lru_cache(None)
def calculate(num=SECTIONS,states=(0,1)):
    return tuple(tuple(rounded(evaluate(rec,*WEIGHTS)) for rec in constants(True,b,num,states)) for b in range(num))
def KTABLE_by_y(l,num=SECTIONS,states=(0,1)):
    data=calculate(num,states)
    low,high=Q[l,1],Q[l,0]
    def grid(j):return low+F(j,num)*(high-low)
    return tuple((grid(j),grid(j+1),row[2*l],row[2*l+1]) for j,row in enumerate(data))

def KTABLE(l,num=SECTIONS):
    cols=[KTABLE_by_y(l,num,(z,)) for z in (0,1)]
    return tuple((cols[0][j][0],cols[0][j][1],
                  *(cols[z][j][2+y] for y,z in PAIRS)) for j in range(num))

def verify():
    from sharp import J_RAW, E, BOUNDS, A, B
    items=constants()
    l1,l2=F(144000),F(612)
    assert T==F(1,10**10) and GAMMA==F('.001')
    assert all(abs(u)<F('.30') for u in U.values())
    assert all(abs(q)<F('.76') for q in Q.values())
    assert max(extreme(B),extreme(A))<1
    assert extreme(values[41:])<1
    assert sum(S)==1 and min(S)>=0
    step=F('.92')
    assert ah(step)+F(1,10**26)<F('1.6')
    assert ah(R)+F(1,10**26)<F('.45')
    assert 2*ah(ALPHA)+F(1,10**26)<F('1.45')
    for pair,rec in zip(PAIRS,items):
        x=evaluate(rec,l1,l2)
        assert x is not None and 0<x<5400000
        print('Projection at',pair,'upper coefficient',round(float(x),2))
    for y,z in PAIRS:
        w,tau=(S[0]+S[1],(S[0]-S[1])*E[y]) if y==z else (S[2],F(0))
        assert w<F('.57') and abs(tau)<F('.15')
        assert w*step+abs(tau)<F('.56')
        assert w*F('1.6')+F('.56')/(1-step**2)<5
        job=[F(i,UNIT) for i in J_RAW[y,z]]
        assert extreme(job)<4 and max(job)-min(job)<F('3.6')
        lo,hi=BOUNDS[y,z]
        for rho in [F(0),F('.72')]:
            x0,x1=field_range(job,lo,hi,rho)
            print('Centered radius',y,z,float(rho),float((x1-x0)/2))
            assert x1-x0<F('3.6')
        if (y,z)==(0,0): hi=step
        assert 2*F('.72')*(ah(hi)-ah(lo)+F(1,10**25))<F('3.6')
        assert 2*F('.72')*F('1.6')+4<F('6.4')
    assert all(abs(v(l,y,z,Q[l,h]))+T<step for l,y in PAIRS for z,h in PAIRS)
    S0=F('.56')
    assert 4*S0*S0/(1-step**2)**2+2*S0*S0/(1-step**2)<60
    assert (F('.72')*(1+step))**2/(2*(1-step**2))<7
    assert 2*5+2*F('1.45')*F('.72')+2*F('.45')*F('.72')<13
    assert 13*132+F('6.4')*132+F('.34')*66+66<3000
    for l in range(2):
        print('Row bounds by increasing frozen cell, class',l)
        for left,right,*row in KTABLE(l):
            assert Q[l,1]<=left<right<=Q[l,0] and max(row)<6000000
            print(*row)
    print('Physical velocities, mixed terms and Taylor constants verified')
    print('PASS')


def sample_budget():
    theta=F(1,2**60)
    d=F(1,10**100)
    Delta=F(7,10**13)
    h0=(d+theta*F('.7'))/(1-theta)
    small=F(181,10**8)
    assert small**2>=F('4.68')*Delta
    total=(((3*h0+(4+2*612)*d/(1-theta))/T)
          +(2*5400000*F('4.68')+3000)*Delta
          +F('1.8')*small+100*T+F(1,10**35))
    assert total<F('.000039')
    print('Example four-word charge below',float(total))
    print('No three-word or rate error included in this diagnostic.')


if __name__=='__main__':
    verify()
    sample_budget()
