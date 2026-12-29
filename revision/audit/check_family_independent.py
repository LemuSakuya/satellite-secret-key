"""Independent scalar proof for the quadratic family witness.

Run python3 -B check_family_independent.py <path-to-witness.dat>.
No code or stored prices from the reference checker are imported.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial
from functools import lru_cache
from pathlib import Path
import sys
sys.dont_write_bytecode=True
from family_arithmetic import D,Model,Curve,positive_rows,positive_sum

if not __debug__:
    raise RuntimeError("Enable assertions")
SIGNS=(1,-1)
PAIR=tuple(product(SIGNS,repeat=2))
TRIPLE=tuple(product(SIGNS,repeat=3))
DELTA=F(1,10**9)
WINDOW={(1,1):(".24",".94"),(1,-1):("-.30",".80"),(-1,1):("-.30",".80"),(-1,-1):("-.715",".455")}
QSTAR=F(".66936")
UNIT=Curve([1])


def inside(x,lo,hi):
    assert x.lower()>F(lo) and x.upper()<F(hi),(x.lower(),x.upper(),lo,hi)


def cover(weak,observer_min,observer_max,symmetric,chart,bottom="-.0027"):
    # The symbol weak here is the minimum reliability of a legitimate terminal.
    weak,dlo,dhi=map(F,(weak,observer_min,observer_max))
    high=F(".603")
    v=F() if symmetric else (high-weak)/2
    p0,p1=(1+weak**2)/2,(1+high**2)/2
    pmin,allowance,amin=map(F,chart)
    assert pmin<=p0<p1<=F(".681815")
    assert dhi*v/(1-p1)<=amin
    # A concave lower bound for the tilted mean attains its minimum at an end.
    for p in (p0,p1):
        target=F(21,34)+F(".81")*(p-F(".68"))+F(bottom)
        assert target>0 and dlo**2*(2*p-1)>p*p*target**2
    # Tangent inequality for sqrt at .36. Multiply by p and bound the
    # resulting concave quadratic by its maximum on the physical interval.
    slope=F(".81")
    beta=dhi/F(".6")-F(21,34)+slope*F(".68")-allowance
    gamma=dhi*(F(".6")-F(".68")/F(".6")+v*v/F("1.2"))
    vertex=max(p0,min(p1,beta/(2*slope)))
    assert gamma+beta*vertex-slope*vertex*vertex<0
    print("Physical inclusion",str((1-high)/2),str((1-weak)/2),
          "equal" if symmetric else "independent",str((1-dhi)/2),str((1-dlo)/2),flush=True)


def coverage(mode):
    if mode=="main":
        cover(".597",".697",".703",False,(".678185",".0027",".00675"))
    if mode=="symmetric":
        cover(".58",".6975",".71",True,(".668",".009","0"))
    if mode=="high":
        cover(".58",".71",".73",True,(".668",".02655","0"),".008")
        assert F("7.7")<8 and F(".30")/(1-F(".40")**2)>F(".32")
    if mode=="highband":
        cover(".59",".71",".73",False,(".674",".0266",".015"),".008")
        assert F(3,2)*(F("8.2")/F(".90"))**2<128
        assert 6*(F(".05")/F(".90"))**2<F(".04")
        assert F(".30")/(1-F(".40")**2)>F(".32")
    if mode=="band":
        cover(".59",".6971",".71",False,(".674",".009",".0146"))
        cover(".5922",".697",".71",False,(".674",".009",".0146"))
    for k,lam in ((".30",26),(".297",27)):
        assert 2/(F(k)**2*(1-F(".37")**2))<lam
        assert 4**2*8*lam*301/F(".32")**2<10**12
    for gain,resid in (("6.4",".03"),("7.2",".02")):
        z=F(resid)/F(".40")
        assert F(gain)/(1-2*z)<=8 and z/(1-2*z)<=F(".1")
    assert (256+F(".08"))/(1-F(".08"))<279
    assert F(10**5,10**17)<DELTA
    for a,b in ((200,2),(800,7)):
        err=F(a,10**17)+(F(b,1<<2046)+F(200,1<<127))*10**17+F(10**4,1<<2046)
        assert err<F(1,10**12)
    print("Source inclusion and finite-modulus loss estimates pass.",flush=True)


def source(path):
    lines=[s.split() for s in path.read_text().splitlines() if s.strip()]
    scale=int(lines[0][0])
    assert len(lines)==90 and scale>0
    mode={(F(3,2),10):"main",(F(1),10):"band",(F(1),9):"symmetric"}[F(lines[0][1]),len(lines[1])]
    if path.stem in ("high","highvar"):
        assert mode=="symmetric"
        mode="high"
    if path.stem in ("highband","highband2"):
        assert mode=="band"
        mode="highband"
    print("Witness",mode,"source degree",D,flush=True)
    coverage(mode)
    x,y,z=(Model.variable(i) for i in range(3))
    if mode=="main":
        basis=(Model.scalar(1),x,y,z,x*x,y*y,z*z,x*y,x*z,y*z)
        p=F(".68")+F(".001815")*x
        a={1:F(21,34)+F(".81")*(p-F(".68"))+F(".0027")*y,-1:F(".003375")*(z+1)}
    elif mode in ("band","highband"):
        basis=(Model.scalar(1),x,y,z,x*x,x*y,x*z,y*y,y*z,z*z)
        p=F(".6779075")+F(".0039075")*x
        axis,rad,dif=(".0173",".0093",".0075") if mode=="highband" else (".00315",".00585",".0073")
        a={1:F(21,34)+F(".81")*(p-F(".68"))+F(axis)+F(rad)*y,
           -1:F(dif)*(z+1)}
    else:
        basis=tuple(x**i*y**j for i,j in product(range(3),repeat=2))
        p=F(".6749075")+F(".0069075")*x
        axis,rad=(".017275",".009275") if mode=="high" else (".00315",".00585")
        a={1:F(21,34)+F(".81")*(p-F(".68"))+F(axis)+F(rad)*y,
           -1:Model.scalar(0)}
    coeff=[]
    for line in lines[1:]:
        assert len(line)==len(basis)
        value=sum(int(t)*v for t,v in zip(line,basis,strict=True))/scale
        assert value.size()<10
        coeff.append(value)
    mass={1:p,-1:1-p}
    c=2*p-1
    r=p*a[1]+(1-p)*a[-1]
    s=p*a[1]-(1-p)*a[-1]
    k,h=(a[1]+a[-1])/2,(a[1]-a[-1])/2
    high=mode in ("high","highband")
    inside(c,".33",".37")
    inside(a[1],".60",".65" if high else ".63")
    inside(a[-1],"-.01",".016")
    inside(c-r*s,".15" if high else ".16",".21")
    tangent=Model.scalar(QSTAR)
    if high:
        tangent+=F(".0681")*(p-F(".68"))+F(".99")*(a[1]-F(21,34))
        assert (a[-1]/(1-r*s)).size()<F(".02")
    inside(tangent,".60",".75")
    for slope,t,u in ((k,r,s),(h,s,r)):
        inside(t,".40",".45" if high else ".44")
        if high:
            inside(slope,".297",".335")
            inside((1+r*s)/(c-r*s),"5","7.7")
        elif mode=="band":
            inside(slope,".297",".33")
            inside((1+r*s)/(c-r*s),"5","7.2")
            assert (a[-1]/(1-r*s)).size()<F(".02")
        else:
            inside(slope,".30",".32")
            old=t*(1-u*u)/(1-t*t*u*u)
            assert (slope-F("6.4")*(old-slope)).size()<F(".03")
    # Directly condition on the oriented physical sign (+ or -) at the two
    # leaves and the center, before using any formula for their overlap.
    star={}
    q={}
    for ell,center in PAIR:
        first=a[center]
        second=ell*a[ell*center]
        den=1+first*second-s*center*(first+second)
        num=first+second-s*center*(1+first*second)
        assert den.lower()>0
        q[ell,center]=num/den
        star[ell,center]=mass[center]*mass[ell*center]*den/(1-s*s)
        inside(star[ell,center],".10",".55")
        assert q[ell,center].size()<F(".8")
        inside(ell*(q[ell,center]-first),".10",".60")
    prob={ell:star[ell,1]+star[ell,-1] for ell in SIGNS}
    mu={1:r/prob[1],-1:Model.scalar(0)}
    for ell in SIGNS:
        inside(prob[ell],".38",".62")
        inside(q[ell,1]-q[ell,-1],".30",".60")
        inside(q[1,ell]-q[-1,ell],".30",".8")
        inside(mu[ell]-q[ell,-1],".04",".5")
        inside(q[ell,1]-mu[ell],".04",".5")
    S=coeff[:3]
    for v in S:
        inside(v,".05",".75")
    inside(S[0]+S[1],".2",".8")
    gamma=coeff[5]
    assert (gamma-DELTA).positive()
    W=dict(zip(SIGNS,coeff[6:8]))
    R={1:coeff[8],-1:(r*W[1]-prob[1]*coeff[8])/prob[-1]}
    A=dict(zip(SIGNS,coeff[9:11]))
    B=dict(zip(SIGNS,coeff[11:13]))
    assert (sum(prob[ell]*A[ell] for ell in SIGNS)-DELTA).positive()
    U={}
    for ell in SIGNS:
        inside(W[ell],".8","1.9")
        assert (R[ell]/W[ell]).size()<F(".85")
    for y,i in zip(SIGNS,(3,4)):
        U[1,y]=coeff[i]
        U[-1,y]=(-mass[y]*gamma*(a[y]-r)-star[1,y]*U[1,y])/star[-1,y]
        for ell in SIGNS:
            inside(ell*U[ell,y],"-1","-.05")
    d={label:coeff[13+2*i:15+2*i] for i,label in enumerate(PAIR)}
    for limits in d.values():
        assert all(t.size()<1 for t in limits)
    j={label:Curve(coeff[21+5*i:26+5*i]) for i,label in enumerate(PAIR)}
    K={label:Curve(coeff[41+6*i:47+6*i]) for i,label in enumerate(TRIPLE)}
    for vel in (U,{(ell,y):R[ell]-W[ell]*q[ell,y] for ell,y in PAIR}):
        for y in SIGNS:
            pooled=sum(star[ell,y]*vel[ell,y] for ell in SIGNS)/mass[y]
            assert (-y*pooled-DELTA).positive()
            for ell in SIGNS:
                vel0=vel[ell,y]
                assert vel0.size()<4
                gain=vel0*(q[ell,y].h()-a[y].h())-(q[ell,y]-a[y])*pooled/(1-a[y]**2)
                assert (-gain-DELTA).positive()
    print("Direct star probabilities, pooled drifts, intercept and (7) pass.",flush=True)
    return q,U,d,W,R,S,r,mu,A,B,j,K,a,tangent,mode


def hyperbolic_series(t):
    # Directly enclose sinh(t)/t and its derivative. No Langevin division.
    z=F(".70")
    assert t.size()<z
    t2=t*t
    u=Model.scalar(1)
    v=Model.scalar(0)
    power=t
    for i in range(1,10):
        val=power/factorial(2*i+1)
        u+=val*t
        v+=2*i*val
        power=power*t2
    return u.inflate(2*z**20/factorial(21)),v.inflate(40*z**19/factorial(21))


def row_test(row,u,d,target,slack=DELTA):
    z=1 if u.lower()>0 else -1
    assert z==1 or u.upper()<0
    width=(row[1]-row[-1]).size()
    m=max(t.size() for t in row.values())
    curv=2*u.size()*(1+m)*width**2/((1-target.size()**2)*(1-m*m)**2)
    @lru_cache(None)
    def endpoint(x):
        s,ds=hyperbolic_series(row[z].h()-((1-x)*row[-1]+x*row[1]).h())
        den=(1-target**2)*s
        assert den.lower()>0
        value=((1-x)*d[0]+x*d[1]-slack)*den-u*(target*s+ds)
        return value,den
    def prove(lo,hi,depth=0):
        assert depth<24
        err=curv*(hi-lo)**2/8
        if all((val-err*den).positive() for val,den in (endpoint(lo),endpoint(hi))):
            return 1
        mid=(lo+hi)/2
        return prove(lo,mid,depth+1)+prove(mid,hi,depth+1)
    return prove(F(0),F(1))


def domains(lo,hi):
    def visit(x,y):
        a=(1-x)*lo+x*hi
        b=(1-y)*lo+y*hi
        if (b-a).size()<F(".50")*(1-((a+b)/2).size()):
            yield x,y,Curve([a,b])
        else:
            yield from visit(x,(x+y)/2)
            yield from visit((x+y)/2,y)
    yield from visit(F(0),F(1))


def run(path):
    q,U,d,W,R,S,r,mu,A,B,j,K,a,tangent,mode=source(path)
    windows=WINDOW.copy()
    if mode=="highband":
        windows[-1,-1]=("-.715",".475")
    for ell,y in PAIR:
        leaves=row_test({z:q[ell,z] for z in SIGNS},U[ell,y],d[ell,y],q[ell,y])
        print("(8) row",ell,y,"subintervals",leaves,flush=True)
    shapes={}
    for y,z in PAIR:
        lo,hi=map(F,windows[y,z])
        shapes[y,z]=[]
        w,t=(S[0]+S[1],(S[0]-S[1])*y) if y==z else (S[2],Model.scalar(0))
        for x0,x1,b in domains(Model.scalar(lo),Model.scalar(hi)):
            hb=b.h()
            jb=j[y,z].restrict(x0,x1)
            shapes[y,z].append((jb*b-2*(w*b+t)*hb,hb,jb))
    all_boxes=0
    deep=0
    for ell in SIGNS:
        row={z:q[ell,z] for z in SIGNS}
        center=mu[ell]
        for x0,x1,m in domains(row[-1],row[1]):
            x=Curve([x0,x1])
            pi={1:x,-1:1-x}
            hm=m.h()
            penalty=(W[ell]*m-R[ell])*hm
            penalty-=(m-center)*(W[ell]*center.h()+(W[ell]*center-R[ell])/(1-center**2))
            penalty+=(R[ell]-W[ell]*center)*r.h()*(1+ell)
            agg=(1-m*m)*(penalty-A[ell]-B[ell]*(m-center)-DELTA)
            for y,z in PAIR:
                qy,qz=row[y],row[z]
                num=qy+qz-m*(1+qy*qz)
                den=1+qy*qz-m*(qy+qz)
                lo,hi=windows[y,z]
                for num0,den0 in zip(num.c,den.c,strict=True):
                    assert den0.lower()>0
                    inside(num0/den0,lo,hi)
                    assert (num0/den0).size()<F(".93")
                curveK=K[ell,y,z].restrict(x0,x1)
                agg+=pi[y]*pi[z]*den*curveK
                ve=U[ell,y]*den-Curve(d[ell,y]).restrict(x0,x1)*(num-qy*den)
                w,t=(S[0]+S[1],(S[0]-S[1])*y) if y==z else (S[2],Model.scalar(0))
                Q=tangent*y if y==z else Model.scalar(0)
                slope=w*Q.h()+(w*Q+t)/(1-Q*Q)
                core=(w*num+t*den)*(qy.h()+qz.h()-hm)
                core+=(w*Q+t)*Q.h()*den+(num-Q*den)*slope
                core+=2*ve*(a[y].h()+a[z].h())-(curveK+DELTA)*den
                for test,hb,jb in shapes[y,z]:
                    leaves,depth=positive_sum(((core,UNIT),(den,test),(-2*ve,hb),(-num,jb)))
                    all_boxes+=leaves
                    deep=max(deep,depth)
            leaves,depth=positive_rows((agg.c,))
            print("(9) and (10) pass for",ell,"on",x0,x1,"aggregate leaves",leaves,flush=True)
    print("Pointwise Bernstein cells",all_boxes,"maximum bisection depth",deep)
    print("PASS. All source, row, pointwise and aggregate inequalities hold at slack 1/10^9.")


if __name__=="__main__":
    default=Path(__file__).resolve().parent.parent/"variational/witness.dat"
    run(Path(sys.argv[1]) if len(sys.argv)>1 else default)
