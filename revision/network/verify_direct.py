"""Rational finite-step bounds for the two-channel entropy argument.

The only external input is the table from the original four-vertex
certificate.  This checks the new error bounds and the validity range
of the two contraction steps, independently of the original verifier.
"""
from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

SOURCE = Path(__file__).resolve().parents[2] / 'proof/field_square.dat'
raw = SOURCE.read_text().splitlines()
N = int(raw[0])
assert N == 140 and len(raw) == 2+2*(N+1)
parameters = [R(int(v),10**9) for v in raw[1].split()]
U = [parameters[:2],parameters[2:4]]
s0,s1,s2 = parameters[4:7]
d = [[[R(int(v),10**9) for v in raw[2+l*(N+1)+i].split()[:2]]
      for i in range(N+1)] for l in range(2)]
I=(0,1)
S=(1,-1)
r,c=R(21,50),R(9,25)
alpha=2*r/(1+c)
p=(1+c)/2
P=(1+r*r+(c-r*r)**2/(1-r*r))/2
mu=(r/P,R(0))
tau=R(1,25000)  # 4e-5
z0=R(0)
one=R(1)
tol=R(1,10**27)


def add(a,b):
    return (a+b)/(1+a*b)


q=[[add(alpha*(1-l),S[y]*add(alpha,-r)) for y in I] for l in I]


def star(l,m,y,z):
    return add(add(q[l][y],q[l][z]),-m)


def pi(l,m):
    a=(m-q[l][1])/(q[l][0]-q[l][1])
    return (a,1-a)


def mass(l,m,y,z):
    a=pi(l,m)
    return a[y]*a[z]*(1+(q[l][y]-m)*(q[l][z]-m)/(1-m*m))


def q_ref(y,z):
    a=b=R(0)
    for l,j in product(I,repeat=2):
        u,v=y^j,z^j
        w=(P,1-P)[l]*mass(l,mu[l],u,v)
        a+=w*S[j]*star(l,mu[l],u,v)
        b+=w
    return a/b


Q=[[q_ref(y,z) for z in I] for y in I]
assert Q[0][0]==-Q[1][1] and Q[0][1]==Q[1][0]==0


@lru_cache(None)
def H(x):
    """atanh with absolute error < 1e-32 via range reduction."""
    if x<0:
        return -H(-x)
    ratio=(1+x)/(1-x)
    k=0
    while ratio>2:
        ratio/=2
        k+=1
    assert k<=7
    def half(y):
        t=(y-1)/(y+1)
        assert 0<=t<=R(1,3)
        val=sum(t**j/j for j in range(1,75,2))
        assert R(1,3)**75*R(9,8)/75<R(1,10**36)
        return R((val*10**35)//1,10**35)
    return k*half(R(2))+half(ratio)


def absmax(x,y):
    return max(abs(x),abs(y))


def row_margin(l,y,z,m,dd):
    a=q[l][y];u=U[l][y]
    t=q[l][z]
    if m==t:
        L=R(0)
    else:
        diff=H(t)-H(m)
        assert abs(diff)>R(1,1000)
        L=(1-m*t)/(t-m)-1/diff
    # The inverse of a quantity of magnitude >= .001 has error
    # < 3e-26 given absolute error < 2e-32.
    return dd-u*(a+L)/(1-a*a)-R(1,10**24)


def check_velocity(l,y,z,m0,m1,d0,d1):
    a=q[l][y];u=U[l][y];uu=abs(u)
    v0,v1=[star(l,m,y,z) for m in (m0,m1)]
    assert v0>=v1
    D=absmax(d0,d1)
    em=max(abs(u-dd*(v-a)) for dd,v in product((d0,d1),(v0,v1)))
    V=absmax(v0,v1)+tau*em
    A=abs(a)+tau*uu
    assert V<R('.92') and A<R('.77') and tau*D<1
    M=absmax(m0,m1)
    err=uu*(1+M)*(m1-m0)**2/(12*(1-a*a)*(1-M*M)**2)
    margin=min(row_margin(l,y,z,m0,d0),row_margin(l,y,z,m1,d1))-err
    Hrate=em/(1-V*V)+uu/(1-A*A)
    assert absmax(H(q[l][z])-H(m0),H(q[l][z])-H(m1))+tau*Hrate+tol<R('.6')
    deriv=uu*((uu+Hrate/3)/(1-A*A)+2*A*uu*(A+R('.2'))/(1-A*A)**2)
    assert margin>tau*deriv, (l,y,z,float(m0),float(margin),float(deriv))
    return margin-tau*deriv


def row_check(u,step):
    """KL derivative test for transfer from triple to edge."""
    overall=R(0)
    margins=[]
    for y in I:
        target=alpha*(1-y)
        a=(target-q[1][y])/(q[0][y]-q[1][y])
        center=u[0][y]*a+u[1][y]*(1-a)
        assert S[y]*center<0
        assert q[0][y]+step*u[0][y]>q[1][y]+step*u[1][y]
        overall+=(p,1-p)[y]*center
        for l in I:
            v=q[l][y];e=u[l][y]
            val=e*(H(v)-H(target))-(v-target)*center/(1-target*target)
            V=abs(v)+step*abs(e)
            A=abs(target)+step*abs(center)
            # Bound the second derivative using the binary KL Hessian.
            second=e*e/(1-V*V)+max(-2*e*center,-2*e*center/(1-A*A))+center*center*(1+A*A+2*A*V)/(1-A*A)**2
            assert val+tol+step*second<0,(y,l,float(val),float(step*second))
            margins.append(-val-tol-step*second)
    return overall,min(margins)


def remainder(l,y,z,m0,m1,d0,d1):
    a=q[l][y];u=U[l][y]
    v0,v1=[star(l,m,y,z) for m in (m0,m1)]
    qr=Q[y][z]
    if y==z:
        w,t=s0+s1,(s0-s1)*S[y]
    else:
        w,t=s2,R(0)
    assert abs(t)<=w and tau*w<=1
    em=max(abs(u-dd*(v-a)) for dd,v in product((d0,d1),(v0,v1)))
    vm=absmax(v0,v1)+tau*em
    assert vm<1
    out=em*em/(1-vm*vm)
    for s in S:
        rv=min(1+s*(v-tm*(w*v+t)) for v,tm in product((v0,v1),(0,tau)))
        rq=min(1+s*(qr-tm*(w*qr+t)) for tm in (0,tau))
        assert min(rv,rq)>0
        out+=absmax(v0-qr,v1-qr)**2*(w-s*t)**2/(4*rv*rq*rq)
    return out


def prob_upper(l,m0,m1,y,z):
    py=max(pi(l,m0)[y],pi(l,m1)[y])
    pz=max(pi(l,m0)[z],pi(l,m1)[z])
    a,b=q[l][y],q[l][z]
    top=max(1+a*b-m*(a+b) for m in (m0,m1))
    return py*pz*top/(1-absmax(m0,m1)**2)


def main():
    margins=[];maxima=[];weights=[]
    for l in I:
        rows=[]
        for i in range(N):
            m0,m1=[q[l][1]+(q[l][0]-q[l][1])*R(j,N) for j in (i,i+1)]
            cost=R(0)
            for y,z in product(I,repeat=2):
                dd=(d[l][i][y],d[l][i+1][y])
                margins.append(check_velocity(l,y,z,m0,m1,*dd))
                rem=remainder(l,y,z,m0,m1,*dd)
                maxima.append(rem)
                cost+=prob_upper(l,m0,m1,y,z)*rem
            slope=(R('-.9'),R('.119'))[l]
            rows.append(cost-min(slope*(m0-mu[l]),slope*(m1-mu[l])))
        weights.append(max(rows))
    assert min(margins)>R('4.4e-7')
    assert all(abs(U[l][y])<R('.3') for l,y in product(I,repeat=2))
    assert all(abs(d[l][i][y])<R('.3') for l,y,i in product(I,I,range(N+1)))
    print('Grid cells checked:',len(margins))
    print('Time horizon:',float(tau))
    print('First contraction margin throughout horizon >',float(min(margins)))
    drift,mar=row_check(U,tau)
    assert -R(11,10**8)<drift<0
    print('Second contraction margin >',float(mar))
    print('Pooled drift:',float(drift))
    print('Pointwise remainder coefficient <=',float(max(maxima)))
    print('Affine intercepts <=',list(map(float,weights)))
    print('Moment-weighted coefficient <=',float(P*weights[0]+(1-P)*weights[1]))
    assert max(maxima)<R('.497')
    assert weights[0]<R('.111') and weights[1]<R('.119')
    assert P*R('.111')+(1-P)*R('.119')<R('.115')
    rho0=R('.65443');w=R('.76566')
    rho1=P*(mu[0]-rho0)/((1-P)*w)
    bridge=[[(1,w)[l]*((rho0,rho1)[l]-q[l][y]) for y in I] for l in I]
    drift,mar=row_check(bridge,tau)
    assert drift==0
    print('Bridge contraction margin throughout horizon >',float(mar))
    # Joint convexity of the binary KL gives the endpoint upper bound.
    bridge_error=max(bridge[l][y]**2/(2*(1-absmax(q[l][y],q[l][y]+tau*bridge[l][y])**2))
                     for l,y in product(I,repeat=2))
    assert bridge_error<R('.04')
    print('Bridge remainder coefficient <=',float(bridge_error))
    print('PASS')


if __name__=='__main__':
    main()
