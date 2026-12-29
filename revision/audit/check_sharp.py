"""Independent continuum audit for the central-source table in sharp.dat.

Run python3 -B check_sharp.py <path-to-sharp.dat>.
Only the integer table is read. The posted sharp.py checker is not imported.
"""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.dont_write_bytecode=True
from family_arithmetic import Model, Curve
from check_family_independent import SIGNS,PAIR,TRIPLE,WINDOW,UNIT,domains,row_test

if not __debug__:
    raise RuntimeError("Enable assertions")
SLACK=F(1,10**7)
R=F(21,50)
P={1:F(17,25),-1:F(8,25)}
ALPHA={1:F(21,34),-1:F(0)}


def controls(row):
    assert all(not any(item.a[1:]) for item in row)
    return tuple(item.a[0]-item.r for item in row)


def halve(row):
    n=len(row)-1
    left=[]
    right=[]
    for i in range(n+1):
        left.append(row[0]<<(n-i))
        right.append(row[-1]<<(n-i))
        row=tuple(a+b for a,b in zip(row,row[1:]))
    return tuple(left),tuple(right[::-1])


def positive(mat,depth=0):
    if min(map(min,mat))>0:
        return 1,depth
    assert depth<32
    assert all(mat[i][j]>0 for i in (0,-1) for j in (0,-1)),(depth,len(mat),len(mat[0]))
    transpose=len(mat)>1 and (len(mat[0])==1 or depth%2==1)
    if transpose:
        mat=tuple(zip(*mat))
    a,b=zip(*(halve(row) for row in mat))
    if transpose:
        a,b=tuple(zip(*a)),tuple(zip(*b))
    n,m=positive(a,depth+1)
    u,v=positive(b,depth+1)
    return n+u,max(m,v)


def product_sum(terms):
    x=max(a.n for a,b in terms)
    y=max(b.n for a,b in terms)
    polys=[(a.elevate(x),b.elevate(y)) for a,b in terms]
    mat=tuple(controls(tuple(sum(a[i]*b[j] for a,b in polys) for j in range(y+1)))
              for i in range(x+1))
    return positive(mat)


def physical():
    # Enumerate the original scalar joint law and draw a fresh leaf conditional on Y,Z.
    joint={(x,y,z):(1+F(9,25)*x*y+R*x*z+R*y*z)/8 for x,y,z in TRIPLE}
    assert sum(joint.values())==1
    raw={t:F() for t in TRIPLE}
    for x,y,z in TRIPLE:
        den=sum(joint[u,y,z] for u in SIGNS)
        for other in SIGNS:
            raw[x*other,x*y,x*z]+=joint[x,y,z]*joint[other,y,z]/den
    mass={}
    q={}
    for ell,y in PAIR:
        u,v=(raw[ell,y,z] for z in SIGNS)
        mass[ell,y]=u+v
        q[ell,y]=(u-v)/(u+v)
    prob={l:sum(mass[l,y] for y in SIGNS) for l in SIGNS}
    mu={l:sum(mass[l,y]*q[l,y] for y in SIGNS)/prob[l] for l in SIGNS}
    assert mu=={1:R/prob[1],-1:F(0)}
    for l in SIGNS:
        assert q[l,-1]<mu[l]<q[l,1]
    for y in SIGNS:
        assert sum(mass[l,y] for l in SIGNS)==P[y]
        assert sum(mass[l,y]*q[l,y] for l in SIGNS)==P[y]*ALPHA[y]
    highest=F()
    for ell,y,z in TRIPLE:
        a,b=q[ell,y],q[ell,z]
        vals=[]
        for m in (q[ell,-1],q[ell,1]):
            numerator=a+b-m*(1+a*b)
            denominator=1+a*b-m*(a+b)
            assert denominator>0
            vals.append(numerator/denominator)
        lo,hi=map(F,WINDOW[y,z])
        if y==z==1:
            hi=F(".92")
        assert lo<=vals[1]<=vals[0]<=hi
        highest=max(highest,*map(abs,vals))
    assert highest==F(106476148527,116698444598)<F(".92")
    print("Exact physical star rows",q)
    print("Maximum absolute v",highest,flush=True)
    return q,mass,prob,mu


def evaluate(path):
    unit,*raw=map(int,path.read_text().split())
    assert unit>0 and len(raw)==89
    coeff=[F(t,unit) for t in raw]
    q,mass,prob,mu=physical()
    s=coeff[:3]
    assert sum(s)==1 and min(s)>=0
    gamma=coeff[5]
    assert gamma==F(".001")
    w=dict(zip(SIGNS,coeff[6:8]))
    rho={1:coeff[8]/w[1],-1:(R*w[1]-prob[1]*coeff[8])/(prob[-1]*w[-1])}
    A=dict(zip(SIGNS,coeff[9:11]))
    B=dict(zip(SIGNS,coeff[11:13]))
    d={k:coeff[13+2*j:15+2*j] for j,k in enumerate(PAIR)}
    J={k:Curve(coeff[21+5*j:26+5*j]) for j,k in enumerate(PAIR)}
    K={k:Curve(coeff[41+6*j:47+6*j]) for j,k in enumerate(TRIPLE)}
    assert max(map(abs,coeff[9:13]))<1
    assert max(map(abs,coeff[13:21]))<F(".21")
    assert max(map(abs,coeff[21:41]))<4
    assert max(map(abs,coeff[41:]))<1
    assert max(map(abs,q.values()))<F(".76")
    U={}
    for y,j in zip(SIGNS,(3,4)):
        U[1,y]=coeff[j]
        U[-1,y]=(P[y]*gamma*(R-ALPHA[y])-U[1,y]*mass[1,y])/mass[-1,y]
    assert max(map(abs,U.values()))<F(".30")
    for l in SIGNS:
        assert 0<rho[l]<1 and 1<w[l]<F(3,2)
        assert (F(9,4)-w[l])**2<w[l]**2*(1-rho[l]**2)
    bridge={(l,y):w[l]*(rho[l]-q[l,y]) for l,y in PAIR}
    H=lambda x:Model.scalar(x).h()
    for name,vel,margin in (("upper",U,F(".03")),("bridge",bridge,F(".00000095"))):
        assert sum(mass[k]*vel[k] for k in PAIR)==0
        assert max(map(abs,vel.values()))<1
        worst=F()
        gains=[]
        for y in SIGNS:
            drift=sum(mass[l,y]*vel[l,y] for l in SIGNS)/P[y]
            assert y*drift< -F(1,10**7)
            if name=="upper":
                assert drift==gamma*(R-ALPHA[y])
            for l in SIGNS:
                gain=vel[l,y]*(H(q[l,y])-H(ALPHA[y]))-drift*(q[l,y]-ALPHA[y])/(1-ALPHA[y]**2)
                gains.append(gain.upper())
        worst=max(gains)
        assert worst< -margin
        print(name,"zero drift, endpoint gain less than",-((-worst.numerator*10**12)//worst.denominator), "times 10^-12")
    intercept=sum(prob[l]*A[l] for l in SIGNS)
    assert intercept==F(259031892391,5147500000000000)>F(1,20000)
    print("Bridge curvature exceeds 9/4. Exact weighted intercept",intercept,flush=True)
    qs={k:Model.scalar(x) for k,x in q.items()}
    for ell,y in PAIR:
        leaves=row_test({z:qs[ell,z] for z in SIGNS},Model.scalar(U[ell,y]),
                        tuple(map(Model.scalar,d[ell,y])),qs[ell,y],slack=F(".00595"))
        print("Row contraction",ell,y,"subintervals",leaves,flush=True)
    b_data={}
    for y,z in PAIR:
        lo,original_hi=map(F,WINDOW[y,z])
        hi=F(".92") if y==z==1 else original_hi
        fraction=(hi-lo)/(original_hi-lo)
        if y==z==1:
            assert fraction==F(34,35)
        b_data[y,z]=[]
        weight,tau=(s[0]+s[1],(s[0]-s[1])*y) if y==z else (s[2],F())
        for a0,a1,b in domains(Model.scalar(lo),Model.scalar(hi)):
            # Restrict the tested b range, retaining the original Bernstein normalization.
            j=J[y,z].restrict(a0*fraction,a1*fraction)
            hb=b.h()
            b_data[y,z].append((j*b-2*(b*weight+tau)*hb,hb,j))
    count=aggregate=deep=0
    for ell in SIGNS:
        ref=mu[ell]
        for x0,x1,m in domains(qs[ell,-1],qs[ell,1]):
            x=Curve((x0,x1))
            pi={1:x,-1:1-x}
            hm=m.h()
            penalty=w[ell]*((m-rho[ell])*hm-(m-ref)*(H(ref)+(ref-rho[ell])/(1-ref**2))
                            +(rho[ell]-ref)*(1+ell)*H(R))
            agg=(1-m*m)*(penalty-A[ell]-B[ell]*(m-ref))-SLACK
            for y,z in PAIR:
                a,b=q[ell,y],q[ell,z]
                num=(a+b)/(1+a*b)-m
                den=1-m*((a+b)/(1+a*b))
                K0=K[ell,y,z].restrict(x0,x1)
                agg+=pi[y]*pi[z]*(1+a*b)*den*K0
                de=U[ell,y]*den-Curve(d[ell,y]).restrict(x0,x1)*(num-a*den)
                wt,tau=(s[0]+s[1],(s[0]-s[1])*y) if y==z else (s[2],F())
                anchor=F(".66936")*y if y==z else F()
                slope=wt*H(anchor)+(wt*anchor+tau)/(1-anchor**2)
                core=(wt*num+tau*den)*(H(a)+H(b)-hm)
                core+=(wt*anchor+tau)*H(anchor)*den+(num-anchor*den)*slope
                core+=2*de*(H(ALPHA[y])+H(ALPHA[z]))-K0*den-SLACK
                for t,hb,j in b_data[y,z]:
                    leaves,depth=product_sum(((core,UNIT),(den,t),(-2*de,hb),(-num,j)))
                    count+=leaves
                    deep=max(deep,depth)
            leaves,depth=positive((controls(agg.c),))
            aggregate+=leaves
            print("Continuous scalar tests pass",ell,x0,x1,flush=True)
    print("Pointwise leaves",count,"maximum depth",deep,"aggregate leaves",aggregate)
    print("PASS. Both positive-scaled inequalities retain a margin of 10^-7 before logarithm rounding.")


if __name__=="__main__":
    default=Path(__file__).resolve().parent.parent/"root/sharp.dat"
    evaluate(Path(sys.argv[1]) if len(sys.argv)>1 else default)
