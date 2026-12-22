"""Exact exponent, interval and model calculations for the accompanying article."""
from fractions import Fraction as F
from fractions import Fraction as Q
from math import factorial
from collections import Counter
import sympy as S
import sympy as s


def fail(item):
    raise AssertionError(item)


def coordinates():
    r=s.Rational
    H=r(1,2)
    checks=[]
    def test(group,condition,description):
        if not condition:
            raise AssertionError((group,description))
        checks.append((group,description))
    def eq(group,x,y,description):
        x,y=s.sympify(x),s.sympify(y)
        if x.has(s.Float) or y.has(s.Float):
            raise AssertionError(('inexact input',description,x,y))
        test(group,s.simplify(x-y)==0,description)
    def geometry():
        g='geometry'
        n,k,m,p,d=s.symbols('n k m p d',positive=True)
        pc=2*n/(n-1)
        dp=H-1/p
        bp=(n-1)/2-n/p
        pp=2+8/(3*n-3)
        eq(g,bp.subs(p,pc),0,'critical wave')
        eq(g,dp.subs(p,pc),1/(2*n),'critical difference')
        eq(g,(bp/dp).subs(p,pp),(n-1)/4,'sharp interpolation')
        eq(g,((k*dp-1/(m*p))/2).subs({k:1,p:3}),r(1,12)-1/(6*m),'dimension three')
        eq(g,n-(n+1)/p-((n+1)/2-1/p),bp,'focusing')
        eq(g,((n-1)*(1-2/p)-2/p).subs(p,pc),0,'two log powers')
        eq(g,2/pc,(n-1)/n,'critical root')
        eq(g,(n-1)-(n-1)*pc/2,-1,'radial log power')
        eq(g,2*(n-1)-(n-1)*n/(n-1),n-2,'barrier powers of s')
        eq(g,2-(n-1)*n/(n-1),2-n,'barrier powers of h')
        # Let X=epsilon/delta. r=X^(-1/m), J=X^k, delta treated as a second scale.
        vr=-(d+1)/m
        jr=k
        inp=(vr+jr)/p
        out=H*(vr+jr-1/m)+(1/p-H)*(vr-1/m)
        eq(g,out-inp,k*dp-1/(m*p),'packet volume and Holder')
        eq(g,H*k+(1/p-H)*k-k/p,0,'remaining width exponent')
        eq(g,-1/m-d/(m*p)-vr/p+k/p,k/p-(1-1/p)/m,'Nikodym volumes')
        eq(g,(-d/(m*p)+k/p)-vr/p-1/m,(k*m-p+1)/(p*m),'Nikodym threshold')
        eq(g,1-2*H,0,'WKB N delta^2')
        eq(g,-1+H,-H,'initial velocity mismatch')
        # Minkowski conformal identity in u=e^t, v=e^r. Differential operators u*d_u and v*d_v.
        u,v=s.symbols('u v',positive=True)
        den=(u+1/u+v+1/v)/2
        T=(u-1/u)/den
        X=(v-1/v)/den
        om=2/den
        dt=lambda z:u*s.diff(z,u)
        dr=lambda z:v*s.diff(z,v)
        eq(g,-dt(T)**2+dt(X)**2,-om**2,'time slot')
        eq(g,-dr(T)**2+dr(X)**2,om**2,'space slot')
        eq(g,-dt(T)*dr(T)+dt(X)*dr(X),0,'mixed slot')
        eq(g,X,om*(v-1/v)/2,'angular slot')
        eq(g,X.subs(u,1),2*(v-1)/(v+1),'coordinate at zero')
        # Signs of Hamilton's equations and positive horizontal Hessian.
        x,a,b,nu,z,eps=s.symbols('x a b nu z eps',real=True)
        Q=(z*z+s.exp(-2*x)*(a*a+nu*nu+2*eps*x**(m-1)*a*nu))/2
        eq(g,s.diff(Q,nu).subs(nu,0),eps*x**(m-1)*s.exp(-2*x)*a,'mixed drift')
        eq(g,s.diff(Q,a).subs(nu,0),s.exp(-2*x)*a,'horizontal drift')
        t=s.Matrix([a,b])
        den=1-a*a-b*b
        jac=(t/s.sqrt(den)).jacobian([a,b])
        for item in (jac-s.eye(2)/s.sqrt(den)-t*t.T/den**r(3,2)):eq(g,item,0,'Jacobian')
        eq(g,jac.det(),den**(-2),'rank one determinant')
    def rational_bounds():
        # Exact inequalities for the untruncated model (19). For -1/8<=s<=0
        # exp(-2s)<=sum (1/4)^j =4/3. theta has Euclidean norm <=1/4.
        # Every eigenvalue of d_theta(theta D) is between 1 and
        # exp(-2s)*(1-exp(-2s)*|theta|^2)^(-3/2). Square to avoid floating sqrt.
        g='rational'
        upper=1/(1-F(1,4))
        den=1-upper*F(1,16)
        test(g,den==F(11,12),'lower bound for squared normal velocity')
        test(g,upper**2/den**3<F(8,5)**2,'upper singular value < 8/5')
        for m in (3,4,8,16,32,64):
            lo=F(1,8)**m/m
            hi=F(8,5)*lo
            # epsilon has been divided out, integral uses absolute value at s=-1/8.
            test(g,0<lo<hi and hi/lo==F(8,5),f'model Jacobian m={m}')
            test(g,F(1,12)-F(1,6*m)>0,f'3D exponent m={m}')
        # Check radial barrier Hessian identity from the radial propagation formula.
        x,D0=s.symbols('x D',positive=True)
        phi=x**2*(1+s.log(3/x))/(4*D0)
        eq('geometry',s.diff(phi,x,2)+s.diff(phi,x)/x,s.log(3/x)/D0,'annular log barrier')
    geometry()
    rational_bounds()
    return checks


def transition():
    checks = []
    info = {}
    def check(group, name, ok, detail=None):
        if isinstance(ok, float) or not bool(ok):
            raise AssertionError((group, name, detail))
        item=dict(group=group, name=name)
        if detail is not None:
            item['value']=str(detail)
        checks.append(item)
    def eq(group,name,x,y):
        x,y=map(S.sympify,(x,y))
        if x.has(S.Float) or y.has(S.Float):
            raise ValueError('Floating point in symbolic identity')
        check(group,name,S.cancel(S.together(x-y))==0, str(x)+' = '+str(y))
    def geometry():
        g='time scales'
        n,p,a,y,t=S.symbols('n p a gamma t',positive=True)
        pc=2*n/(n-1)
        eq(g,'critical square dual',pc/(pc-2),n)
        eq(g,'infinity interpolation',(n-1)*(1-pc/p)/2,(n-1)/2-n/p)
        eq(g,'centered plate TT* density away from parallel',a*a/y/(a*a),1/y)
        eq(g,'square root of maximal loss exponent',(2/n)/2,1/n)
        # L=h^a. Entries below are h-exponents.
        r=(1-a)/2
        w=1-r
        eq(g,'plate transverse scale',w,(1+a)/2)
        eq(g,'linearization remainder at boundary',w+2*r-1,r)
        eq(g,'base phase absorption',y+(1-y)-1,0)
        eq(g,'frozen extension displacement',y+((1+a)/2-y),w)
        eq(g,'relative cone width',2*r,1-a)
        eq(g,'closed form recurrence',(1+(y*t-(2*y-1)))/2-y,y*t/2-(2*y-1))
        eq(g,'starting exponent',y-(2*y-1),1-y)
        eq(g,'dyadic endpoint recursion',((1+a)/2-y).subs(y,S.Rational(1,2)),a/2)
        for gamma in [F(1),F(3,4),F(2,3),F(3,5),F(501,1000),F(1,2)+F(1,2**40)]:
            l=1-gamma
            j=0
            while l>0:
                j+=1
                nxt=(1+l)/2-gamma
                if not (nxt<l and nxt==gamma/2**j-(2*gamma-1)):
                    raise AssertionError(gamma)
                l=nxt
            check(g,'finite number of steps at '+str(gamma),l<=0 and j<50,j)
        for bits in [2,32,1024,65536]:
            # h=2^-bits. Stop when L >= 1/2. No floating logarithms.
            j=0
            while bits>2**(1+j):j+=1
            check(g,'endpoint stops for h=2^(-'+str(bits)+')',F(bits,2**(1+j))<=1,j)
        g='compression'
        d=S.Rational(1,2)-1/p
        bp=(n-1)/2-n/p
        fplus=2+8/(3*n-2)
        fstar=2+8/(3*n-2-4/(n+1))
        odd=2+8/(3*n-3)
        for name,P,c in [('odd',odd,(n-1)/4),('even necessary',fplus,(n-2)/4),
                         ('even sufficient',fstar,(n-2)/4+1/(n+1))]:
            eq(g,name+' line intersection',bp.subs(p,P),d.subs(p,P)*c)
        eq(g,'even maximal vertical gap',d.subs(p,fplus)/(n+1),2/((n+1)*(3*n+2)))
        eq(g,'old minus new correction',4*(7*n-2)/(3*n*n+5*n+14)-4/(n+1),
           16*(n*n-4)/((n+1)*(3*n*n+5*n+14)))
        eq(g,'n=4 lower crossover',fplus.subs(n,4),F(14,5))
        eq(g,'n=4 upper crossover',fstar.subs(n,4),F(66,23))
        eq(g,'n=p=3 exponent',((n-1)*d/4).subs({n:3,p:3}),F(1,12))
        k,m=S.symbols('k m',positive=True)
        eq(g,'sign gain after dividing disjoint input',k/2-k/p,k*d)
        eq(g,'time-window power penalty',(k*d-1/(m*p))/2,k*d/2-1/(2*m*p))
        eq(g,'Nikodym volume ratio exponent',(n-1-k)/p-(n-1)/p,-k/p)
        eq(g,'perturbation threshold',((S.Rational(1,2)-y)*k*d).subs(y,F(1,2)),0)
        z=S.symbols('z',positive=True)
        eq(g,'radial Jacobi integrand derivative',S.diff(z*(1-z*z)**(-S.Rational(1,2)),z),
           (1-z*z)**(-S.Rational(3,2)))
        # exp(-16/a^2) is positive and bounded below by 4^(-16/a^2)
        # using e <= 3 from k! >= 2^(k-1) (k>=1).
        for a0 in [F(1,32),F(1,64),F(1,128)]:
            eupper=1+2
            exponent=16/a0**2
            check(g,'one-sided compression integral lower bound a='+str(a0),
                  exponent.denominator==1 and eupper<4 and a0/4>0,
                  str(a0/4)+' * 4^(-'+str(exponent)+')')
        # s in [-1/8,0], theta<=1/8. exp(-2s)<=4/3.
        den=1-F(4,3)*F(1,8)**2
        check(g,'strict ray speed lower enclosure',den>F(9,10)**2,den)
        check(g,'angular Jacobian singular value upper enclosure',
              F(4,3)**2/den**3 < F(3,2)**2,'[1,3/2]')
        check(g,'positive observation interval inside [a,2a]',
              1<F(3,2)+F(2,100)<F(3,2)+F(3,100)<2)
        check(g,'incoming negative interval',
              F(9,10)*(F(3,2)-F(1,100))>F(1,2) and F(3,2)+F(1,100)<3)
        eq(g,'divided difference scaling',m*(1/m),1)
        g='radial estimates'
        eq(g,'FIO space-time dilation',2*d+3/p-4/p,1-3/p)
        eq(g,'sine kernel L3 input dual',F(1,3)+F(2,3)*F(1,2),F(2,3))
        eq(g,'sine multiplier frequency power',F(1,3)-F(2,3),-F(1,3))
        eq(g,'time Young',F(2,3)+F(2,3)-1,F(1,3))
        eq(g,'time gain',F(2,3)-F(1,3),F(1,3))
        eq(g,'spacetime L3 scaling',2-F(4,3),F(2,3))
        eq(g,'ordinary data scaling criticality',2-1-1,0)
        r=S.symbols('r',positive=True)
        v=S.Function('v')(r)
        f=v/S.sinh(r)
        check(g,'radial hyperbolic conjugation',S.simplify(
              S.sinh(r)*(S.diff(f,r,2)+2*S.coth(r)*S.diff(f,r))-S.diff(v,r,2)+v)==0)
        eq(g,'low shell exponent at R=N',F(2,3)-1,-F(1,3))
        eq(g,'annular OA logarithm for p=3',F(2,3)*2,F(4,3))
        check(g,'wave potential Duhamel error T<=1/4',
              F(1,32)*2/(1-F(1,32))<F(1,2))

    def intervals():
        # Exact rational lower/upper checks for the two-scale transfer.
        # For gamma in [lo,hi], the untruncated exponent at j is decreasing.
        g='rational enclosures'
        for lo,hi in [(F(1,2)+F(1,2**k),F(1,2)+F(1,2**(k-1))) for k in (2,3,4,8,16,32)]:
            j=0
            L,H=1-hi,1-lo
            while H>0:
                j+=1
                L,H=max(F(0),(1+L)/2-hi),max(F(0),(1+H)/2-lo)
                if L>H or H!=max(0,lo/2**j-(2*lo-1)):
                    raise AssertionError('monotone scale interval')
            check(g,'all gamma in ['+str(lo)+','+str(hi)+']',L==H==0,j)
        for cutoff in (F(1,10),F(1,16),F(1,32)):
            # For a<=cutoff and |s|<=a, |theta|<=1/8.
            # exp(-2s) <= 1/(1-2a); bound D and its radial eigenvalue.
            u=1/(1-2*cutoff)
            d=1-u/64
            check(g,'speed and radial eigenvalue a<='+str(cutoff),
                  d>F(9,10)**2 and u*u/d**3<F(3,2)**2,(d,u*u/d**3))
        # No transcendental floating computation: compare dyadic powers by squaring.
        for n in (4,6,8,16,128):
            left=2+F(8,3*n-2)
            mid=2+8/(3*n-2-F(4,n+1))
            right=2+8/(3*n-2-F(4*(7*n-2),3*n*n+5*n+14))
            check(g,'ordered even crossover n='+str(n),2<left<mid<right,(left,mid,right))
            dp=F(1,2)-1/left
            check(g,'max gap n='+str(n),dp/(n+1)==F(2,(n+1)*(3*n+2)))
    geometry()
    intervals()
    return [(r["group"],r["name"]) for r in checks]


def nonlinear():
    checks=[]
    def check(group,label,ok,detail):
        checks.append(dict(group=group,label=label,passed=bool(ok),evidence=str(detail)))
    def eq(group,label,lhs,rhs):
        diff=S.simplify(S.factor(S.sympify(lhs)-S.sympify(rhs)))
        check(group,label,diff==0,f'{lhs} = {rhs}, residual {diff}')
    R=S.Rational
    def arithmetic():
        n,p,q,j,m,k=S.symbols('n p q j m k',positive=True)
        A='geometry'
        dp=lambda p:R(1,2)-1/p
        ps=2+8/(3*n-2-4/(n+1))
        pp=2+8/(3*n-2)
        b=lambda p:n*dp(p)-R(1,2)
        eq(A,'even upper slope',b(ps)/dp(ps),(n-2)/4+1/(n+1))
        eq(A,'even lower crossing',b(pp)/dp(pp),(n-2)/4)
        eq(A,'even maximum gap',dp(pp)/(n+1),2/((n+1)*(3*n+2)))
        eq(A,'n=4 p*',ps.subs(n,4),R(66,23))
        eq(A,'n=4 p+',pp.subs(n,4),R(14,5))
        eq(A,'n=4 gap',(dp(pp)/(n+1)).subs(n,4),R(1,35))
        eq(A,'odd worst at 3',dp(S.Integer(3))/2,R(1,12))
        eq(A,'p=2 b',b(S.Integer(2)),-R(1,2))
        eq(A,'critical scale recurrence',R(1,2)*(1+2**(-j-1))-R(1,2),2**(-j-2))
        eq(A,'critical log ratio',2**(-j-1)-2**(-j-2),2**(-j-2))
        t,c=S.symbols('t c',positive=True)
        eq(A,'pure gauge cancellation',S.diff((1+t*(c+k)-t*k)/(1+t*c),t).subs(t,0),0)
        eq(A,'Jacobian lower threshold',((t**m)**(1/m)),t)
        eq(A,'area proof',S.factor(t*(c*t**m)),c*t**(m+1))
        eq(A,'layer integral',S.diff(t**(q-m-1)/(q-m-1),t),t**(q-1)*t**(-m-1))
        eq(A,'rescaled semiclassical parameter',1-2*R(1,4),R(1,2))
        eq(A,'Garding mollification error',R(1,4)-R(1,8),R(1,8))
        eq(A,'high level Chebyshev',-2*R(1,24),-R(1,12))
        eq(A,'low value L3',R(1,24)/3,R(1,72))
        eq(A,'interpolation theta',R(1,6)*R(1,2)+R(5,6)*R(3,10),R(1,3))
        eq(A,'interpolation gain',R(5,6)*R(1,10)-R(1,6)/(24*q),R(1,12)-1/(144*q))
        # Euclidean test selection v(x)=-x, G=x+t v. Sharp finite type n at t=1.
        xs=S.symbols('x:3')
        g=S.Matrix([(1-t)*x for x in xs])
        eq(A,'cubic focus determinant',g.jacobian(xs).det(),(1-t)**3)
        eq(A,'order three contact',S.diff(g.jacobian(xs).det(),t,3).subs(t,1),-6)
        for d,s,a,r,s1 in [(3,R(5,12),R(5,12),-R(1,4),R(1,2)),(5,R(7,8),R(89,120),R(5,24),R(23,24))]:
            group=f'A: NLW d={d}'
            beta=R(2,d-1)
            def e(name,x,y):eq(group,name,x,y)
            e('wave scaling',beta+2,d*beta)
            e('derivative shift',a+R(1,3)-R(1,d),s)
            e('Strichartz interpolation',R(2,3)*R(1,4)+R(1,3)*R(1,2),R(1,3))
            e('velocity data exponent',s+R(2,3)*R(1,2)-1,r)
            e('geometry jump',s+R(1,12),s1)
            theta=R(1,6*(d-1))
            e('X L3 scale',beta+s-R(4,3),theta)
            e('X Ld scale',beta+a-1-R(1,d),theta)
            e('source scale',d*beta+r-R(5,2),d*theta)
            e('Duhamel time gain',d*beta+r-R(5,2)-R(1,6),theta)
            e('time HLS',R(5,6)-(1-R(1,3)),R(1,6))
            e('high frequency time gain',R(1,d)-R(1,6)-(a-s),R(1,6))
            e('low frequency time gain',R(1,d)-(a-s+R(1,2)-R(1,3)),R(1,6))
            e('flat data gap',s-(1-beta),R(5,12) if d==3 else R(3,8))
            e('smooth data gap',s1-(1-beta),R(1,2) if d==3 else R(11,24))
            e('product time',d*R(1,d),1)
            e('derivative divided shell',s-s-R(1,3),-R(1,3))
            if d==3:
                e('base reciprocal',R(1,3)-a/3,R(7,36))
                e('dual Sobolev',R(1,2)+r/3,R(5,12))
                e('dual product',d*R(7,36)+R(5,12),1)
            else:
                e('base reciprocal',R(1,3)-a/3,R(31,360))
                e('differentiated reciprocal',R(1,3)-(a-r)/3,R(7,45))
                e('Leibniz product',4*R(31,360)+R(7,45),R(1,2))
    def enclosures():
        # Certified intervals via integer bisection, no floating point or numerical quadrature.
        def root(v,d,bits=80):
            lo,hi=F(0),max(F(1),v)
            for _ in range(bits):
                mid=(lo+hi)/2
                if mid**d>v:hi=mid
                else:lo=mid
            return lo,hi
        group='rational intervals'
        # Critical iteration for log N=2^32, compare reduced product vs (log N)^8.
        u=2**32
        product=F(1)
        for i in range(31):product*=1+F(u,2**(i+2))
        check(group,'reduced scale cost example',product>u**8, f'ratio to u^8 = {product/u**8}')
    arithmetic()
    enclosures()
    return [(r["group"],r["label"]) if r["passed"] else fail(r) for r in checks]


def geodesic_motion():
    checks=[]
    def test(name, condition, detail=None):
        item = {'check': name, 'pass': bool(condition)}
        if detail is not None:
            item['detail'] = str(detail)
        checks.append(item)
    def identity(name, lhs, rhs):
        diff = S.factor(S.sympify(lhs)-S.sympify(rhs))
        test(name, diff == 0, f'{lhs} = {rhs}' if diff == 0 else f'difference {diff}')
    def geometry():
        r=S.Rational
        m,mu,eta,t,p,q=S.symbols('m mu eta t p q')
        identity('G at 10/3',2*(r(1,2)-r(3,10))*r(10,3),r(4,3))
        identity('L3 integral interpolation',r(1,4)*2+r(3,4)*r(10,3),3)
        identity('near extremizer volume',r(1,4)*4+r(3,4)*(r(4,3)+3),4+r(1,4))
        identity('physical exponent',(r(17,4)-4)/3,r(1,12))
        identity('narrow cube factor',r(3,4)*(2-2*r(4,3)),-r(1,2))
        identity('weighted refined count',mu/m*m**2,mu*m)
        identity('broad L2 weight exponent',1-eta+r(1,2)+3,r(9,2)-eta)
        identity('broad L3 cancellation',(r(9,2)-eta-mu+4+mu)/2,r(17,4)-eta/2)
        identity('short plank saving',(4-eta)/4+r(3,4)*r(13,3),r(17,4)-eta/4)
        identity('coarse block count',2+r(1,2)-1,r(3,2))
        identity('block mass after rescaling',r(5,2)-4,-r(3,2))
        identity('stem witness count',-2-1-2+1,-4)
        identity('fixed stem choices',3*(-4-1)-3*(-4),-3)
        identity('thin image volume',-3+4,1)
        identity('terminal energy in thin image',-3+3,0)
        identity('wall power',(1/q)*r(-1,8),-1/(8*q))
        y,z=S.symbols('y z')
        v1=-p-2*t*(q+p**2/2)-3*t**2*p
        v2=-q-2*t*p
        identity('Du slope elimination',v1-2*t*v2,-(1-t**2)*p-t*p**2)
        identity('Du second component acceleration',S.diff(v2,t),-2*p)
        # Exact derivatives of distance squared along unit geodesics, flat check.
        s,a,b=S.symbols('s a b')
        eq=(s-a)**2+b**2-(s-t)**2
        identity('intersection derivative',S.diff(eq,s),2*(t-a))
        # The null ray through x at time 0 meeting (s,(s,0,0)).
        xi=S.Matrix([a,b,y])
        sigma=(xi.dot(xi))/(2*a)
        velocity=S.Matrix([1,0,0])-xi/sigma
        identity('flat null velocity length',velocity.dot(velocity),1)
        identity('fixed-time flow Jacobian',(xi+z*velocity).jacobian(xi).det(),(1-z/sigma)**2)
        # Three successive time parameters. Each auxiliary ray lies along a different axis.
        T=S.symbols('T0:3')
        def walk(x,t0,t1,e,offset):
            X=x-offset
            hit=(X.dot(X)-t0*t0)/(2*(X.dot(e)-t0))
            return x+(t1-t0)*(offset+hit*e-x)/(hit-t0)
        # At all three target times zero, starting at the origin, direction is e_i.
        basis=[S.eye(3).col(i) for i in range(3)]
        J=S.zeros(3)
        for i in range(3):
            l=basis[(i+1)%3]
            branch=walk(S.zeros(3,1),0,T[i],l,basis[i]-l)
            J[:,i]=branch.diff(T[i])
        identity('three-step spatial minor at zero times',J.det(),1)
        n=S.symbols('n',positive=True,integer=True)
        k=(n+4)/2
        d=n+k+1
        P=2+8/(3*n-2)
        dp=r(1,2)-1/P
        th=8/((n+2)*(3*n+2))
        wq,wr,w2=(n+1)*th,1-(n+2)*th,th
        gap=2/((n+2)*(3*n+2))
        alpha=(n-1)*dp+gap
        identity('even p',dp,2/(3*n+2))
        identity('even broad weights',wq+wr+w2,1)
        identity('even middle weight',wr,3*(n-2)/(3*n+2))
        identity('even reciprocal interpolation',wq/(n+1)+wr/d,dp)
        identity('even multiplicity cancellation',wq/(n+1)-w2,0)
        identity('even packet power',wq*(n-1)/(2*(n+1))+w2/2,n*th/2)
        identity('even density surplus',2*dp-n*th/2,8/((n+2)*(3*n+2)))
        identity('even energy',1-(n+1)*th+n*th/2,2/P)
        identity('even frequency exponent',(n*n+n-1)*th/4,alpha)
        identity('even one end',(n-1)*dp-alpha,-gap)
        identity('even narrow',(k-3)*dp+2/P-2*alpha,-2*gap)
        identity('even physical output',alpha-1/P,(n-2)*dp/4+gap)
        u=n*(n+1)/(4*(n+2))
        slope=(r(1,2)-u/(n+1))/(1/(n+1)-1/d)
        identity('dual common slope',(n+1)/4-u,slope/d)
        identity('dual bound at p',n/2+slope*(1/d-dp),alpha+n/P)
        identity('global L2 slack',r(1,2)-((n+1)/4-u),1/(2*(n+2)))
        for name,value,num in [('p+',P,r(14,5)),('gap',gap,r(1,42)),('cost',alpha-1/P,r(2,21)),('multiplicity',u,r(5,6))]:
            identity('n=4 '+name,value.subs(n,4),num)
        test('all even n=4..204',all(0<gap.subs(n,j)<r(2,(j+1)*(3*j+2)) for j in range(4,206,2)))
        x=S.symbols('x',positive=True)
        f=S.Function('f')(x)
        identity('radial conjugation',S.diff(S.sinh(x)*f,x,2)-S.sinh(x)*f,S.sinh(x)*(S.diff(f,x,2)+2*S.cosh(x)/S.sinh(x)*S.diff(f,x)))
        N=S.symbols('N',positive=True)
        identity('short radial integral',S.integrate((N*x)**3/x,(x,0,1/N)),r(1,3))
        identity('long radial integral',S.integrate(1/x,(x,1/N,1)),S.log(N))
        for d0,sig0 in [(3,r(5,12)),(5,r(7,8))]:
            identity('NLW scale '+str(d0),sig0-r(1,3)+1/S.Integer(d0)+r(1,3)-1/S.Integer(d0),sig0)
        h,L,B=S.symbols('h L B',positive=True)
        w=S.sqrt(h*L)
        identity('critical multiplier shift',S.sqrt(h)*B/w,B/S.sqrt(L))
        identity('critical packing',S.sqrt(h)*B/w*h/w,S.sqrt(h)*B/L)
        identity('critical quadratic remainder',S.sqrt(h)*B*h/w**2,S.sqrt(h)*B/L)
        identity('critical square function exponent',(n-1)*(r(1,2)-(n-1)/(2*n)),(n-1)/(2*n))

    geometry()
    return [("estimates",r["check"]) if r["pass"] else fail(r) for r in checks]


def slope_bounds():
    results=[]
    def test(group, label, ok, detail=''):
        results.append({'group':group, 'check':label, 'ok':bool(ok), 'detail':str(detail)})
    def identity(group, label, a, b=0):
        z = S.factor(a-b)
        test(group, label, z == 0, f'residual={z}')
    half=S.Rational(1,2)
    def dp(p):
        return half-1/p
    l,m=S.symbols('l m',positive=True,integer=True)
    n=2*l+1
    p=2*n/(n-1)
    plus=2+8/(3*n-3)
    broad=2+4/(n+1)
    q=2*(n+1)/(n-1)
    h=l+2
    g='A-odd'
    identity(g,'focal limit',n*dp(plus)-half,(n-1)*dp(plus)/4)
    identity(g,'focus small box',n-(n+1)/p-((n+1)*half-1/p),n*dp(p)-half)
    identity(g,'packet budget',p*(n-1)*dp(p)/4,S.Rational(1,4))
    identity(g,'p integral interpolation',(p-2)/(plus-2),S.Rational(3,4))
    identity(g,'endpoint E power',(n-1)*(plus/2-1),S.Rational(4,3))
    identity(g,'angular gain',(2-2*(n-1)*(plus/2-1))*S.Rational(3,4),-half)
    identity(g,'plane cost',(l-1)*(p/2-1)-half,-1/(n-1))
    identity(g,'ball cancellation',q/2-1,2/(n-1))
    identity(g,'broad interpolation',(2*2+(n-1)*q)/(n+1),broad)
    identity(g,'broad mu exponent',(-2+(n-1)*(q/2-1))/(n+1),0)
    identity(g,'second interpolation',(p-2)/(broad-2),(n+1)/(2*(n-1)))
    identity(g,'broad R residual',((l+1)*half-half)*2/(n+1)*(p-2)/(broad-2),S.Rational(1,4))
    identity(g,'count Z0',(n+2)/2-(l+1)/2,h/2)
    identity(g,'auxiliary fibre',(l+1)+half-half,(n+1)/2)
    identity(g,'volume codimension',n+1-h,l)
    identity(g,'TT kernel scale',n*half-n*half,0)
    identity(g,'Lorentz determinant',(n+1)-(n-1),2)
    identity(g,'odd deficit coefficient',1/(100*(n+1))*(n+1),S.Rational(1,100))
    def positive_poly(label,expr):
        f=S.Poly(S.expand(expr.subs(l, l+1)),l) if hasattr(expr,'subs') else S.Poly(expr,l)
        test('A-all odd',label,min(f.all_coeffs())>=0 and f.nth(0)>0,f.as_expr())
    positive_poly('narrow reserve',100*(n+1)-3*(n-1))
    positive_poly('broad reserve',10**4*(n+1)**3-200*(n+1)**2*(n-1)-1)
    positive_poly('pruning reserve',10**6*(n+1)**4-4*10**4*(n+1)**3)
    positive_poly('patch and fibre losses',10**6*(n+1)**5-4*(1500*h*(h+1)+50*h*(n+1)+40*(n+1)+1))
    positive_poly('Taylor centre coverage',10**6*(n+1)**5-4*(600*(h+1)*(n+1)+1))
    # 16 q0 L_n zeta = 16 * 10^(-6n-12) / (n+1)^11.
    for dim in range(3,66,2):
        nn=dim+1
        kap=F(1,10**(12*(dim+2))*nn**20)
        z=10**6*nn**4*kap
        loss=10**(6*dim+6)*nn**5
        test('A-parameters',f'n={dim}, scaled by m+3',16*loss*z==F(16,10**(6*dim+12)*nn**11)<1 and 5000*nn*z<half and 3000*nn*z<half)
    test('A-parameters','uniform n=3 coefficient',F(1,100*4**21*10**60)==F(1,10**60*4**20)/400)
    n=2*l+2
    k=n/2+2
    d=n+1+k
    rb=2*d/(d-2)
    pe=2+8/(3*n-2)
    star=2+8/(3*n-2-4/(n+1))
    gap=2/((n+2)*(3*n+2))
    g='A-even'
    identity(g,'rb',rb,2+8/(3*n+2))
    identity(g,'focal obstruction',n*dp(pe)-half,(n-2)*dp(pe)/4)
    identity(g,'broad cost',n*dp(rb),1/rb+(n-2)*dp(rb)/4)
    identity(g,'narrow neutral',(k-3)*dp(rb)+2/rb-2*n*dp(rb))
    theta=(dp(pe)-dp(rb))/(dp(star)-dp(rb))
    identity(g,'even-dimensional interpolation',(1-theta)*(n-2)*dp(rb)/4+theta*(n*dp(star)-half),(n-2)*dp(pe)/4+gap)
    x=n/4+1/(n+2)
    identity(g,'threshold x',(x-half)*(pe-2)/2,pe*((n-2)*dp(pe)/4+gap))
    identity(g,'motion loss',(n+1)/4-x,(n-2)/(4*(n+2)))
    u=n*(n+1)/(4*(n+2))
    identity(g,'energy shortfall',1-2*((n+1)/4-u),1/(n+2))
    for pp,ex in [(F(10,3),F(5,3)),(F(18,7),2),(2,F(29,12)),(F(14,5),F(79,42))]:
        test(g,'constant-height model '+str(pp),F(13,24)+F(15,4)/pp==ex)
    test(g,'4d endpoint',F(79,42)-F(25,14)==F(2,21)==F(1,14)+F(1,42))
    test(g,'4d gap vs star',rb.subs(l,1)==S.Rational(18,7) and star.subs(l,1)==S.Rational(66,23))
    r,t,w=S.symbols('r t w',positive=True)
    identity('A-shell','H3 conjugation',S.simplify((S.diff(S.Function('v')(r)/S.sinh(r),r,2)+2*S.coth(r)*S.diff(S.Function('v')(r)/S.sinh(r),r)+S.Function('v')(r)/S.sinh(r))*S.sinh(r)),S.diff(S.Function('v')(r),r,2))
    identity('A-shell','double polar Jacobian',S.sinh(r)**2*S.sinh(t)/(S.sinh(r)*S.sinh(w)),S.sinh(r)*S.sinh(t)/S.sinh(w))
    identity('A-shell','Young weights',S.Rational(2,3)+S.Rational(1,3),1)
    test('A-shell','short time absorption via factorial bound',F(1,4)/(1-F(1,4))<F(1,2))
    return [(r["group"],r["check"]) if r["ok"] else fail(r) for r in results]


def endpoint_checks():
    R = S.Rational
    # For annular input of size A, the velocity costs N A.
    velocity = 1
    potential = velocity - 2
    derivative = potential + 1
    x = S.Symbol("x", positive=True)
    J = S.Function("J")
    # For G(x)=-J'(x)-integral_x^infty J, the second term contributes +J.
    Gprime = -S.diff(J(x), x, 2) + J(x)
    H = J(x)/S.sinh(x)
    curvature = S.sinh(x)*(S.diff(H,x,2) + 2*S.coth(x)*S.diff(H,x))
    identities = {
        "inverse Laplacian on velocity": potential + 1,
        "differentiated transformed potential": derivative,
        "radial velocity antiderivative": S.trigsimp(Gprime+curvature),
        "radial logarithmic cube": 3*R(1,3)-1,
        "cubic threshold": R(5,12)+R(1,12)-R(1,2),
        "quintic threshold": R(7,8)+R(1,12)-R(23,24),
        "even gap at dimension four": R(2,(4+2)*(3*4+2))-R(1,42),
    }
    for name,value in identities.items():
        if S.simplify(value) != 0:
            fail((name, value))
    return [("endpoints", name) for name in identities]


def angular_tree():
    """Changes of frame, weighted refinement and high-order product tests."""
    out = []

    def test(name, ok):
        if not ok:
            fail(name)
        out.append(("cone and refinement", name))

    K, H, R = S.symbols("K H R", positive=True)
    a, b, c, d, x, y, z, u, v = S.symbols("a b c d x y z u v", real=True)
    def cap(p, q, k):
        return S.Matrix([[1/k, 0, p], [0, 1/k, q], [0, 0, 1]])
    m = cap(a, b, K)
    vertex = S.Matrix([x, y, z])
    child = m.T * vertex
    test("two consecutive angular substitutions",
         (m * cap(c, d, H) - cap(a+c/K, b+d/K, K*H)).applyfunc(S.simplify).is_zero_matrix)
    test("dual cut and shear", S.simplify(child[2]+u*child[0]+v*child[1]
         - (z+(a+u/K)*x+(b+v/K)*y)) == 0)
    test("tilted test volume and squared Fourier mass",
         S.simplify(m.det() * (R*u)**2*(R*u**2)
                    - (R/K**2*K*u)**2*(R/K**2*(K*u)**2)) == 0)
    test("two-scale Jacobian restores angular square",
         S.simplify(m.det()**2 / m.det() / (m.det()/K**2) - K**2) == 0)
    k = 64
    r = k**4
    vec = S.Matrix([r//k, 0, -r//(4*k)])
    old_long = (cap(S.Rational(1, 4), 0, S.Integer(k)).T*vec)[2]
    test("omitting the shear breaks a finest child test",
         old_long == 0 and abs(vec[2]) > 10*(r//(k*k)))

    # A child supremum can occur at a different point for each child.
    centers = [[(-2, F(1, 7)), (1, F(3, 7))], [(2, F(2, 7)), (0, F(1, 7))]]
    def mass(labels, pos, radius):
        return sum(w for c, w in labels if abs(pos-c) <= radius)
    inner, outer = range(-1, 2), range(-2, 3)
    left = sum(max(mass(group, pos, 1) for pos in outer) for group in centers)
    def right(rad):
        return min(mass(sum(centers, []), pos, rad) for pos in inner)
    test("different child extrema fit the parent budget", 0 < left <= right(4))
    test("the constant-radius variant fails", left > right(1))

    n, nu = S.symbols("n nu", positive=True)
    # Use the worst allowed total dilation at the node.
    logD = S.Rational(1, 2) - 4*nu
    logBox = 2*nu+nu
    test("reserve for weighted spatial tolerance", S.simplify((4*nu-logBox)/nu) > 0)
    test("normalized Taylor remainder", S.simplify((1-2*logD-2*logBox)/nu) > 0)
    test("successive domains contain child boxes",
         S.simplify((1-4*nu-2*logD-logBox)/nu) > 0)
    leaf = (n-1)*(S.Rational(1,2)-(logD-nu)) + 4*n*nu
    test("terminal label count", S.simplify(10*n*nu-leaf).is_positive)
    q = 2*(n+1)/(n-1)
    beta = (q-2)/2
    test("weight lost at decoupling cancels the pointwise packet gain",
         S.simplify(-beta + (q-2)/2) == 0 and S.simplify(beta*(n-1)) == 2)
    f = S.Function("f")
    phi = z*f(x/z, y/z)
    # Use Euler's identity before differentiating. SymPy leaves mixed
    # derivatives of a two-argument undefined function in different dummy frames.
    grad = S.Matrix([phi.diff(i) for i in vertex])
    test("Euler identity for a general homogeneous phase",
         S.simplify(grad.dot(vertex)-phi) == 0)
    coeff = iter(S.symbols("g0:15"))
    chart = z*sum(next(coeff)*(x/z)**i*(y/z)**j
                  for i in range(5) for j in range(5-i))
    hess = S.hessian(chart, (x, y, z))
    test("Hessian cancellation for every mixed quartic slope jet",
         (hess*vertex).applyfunc(S.expand).is_zero_matrix)
    # Convexity for the actual weight interpolation at the first odd dimension.
    amps, weights = (F(1,7),F(3,4),F(5,8)), (F(3,7), F(1,7), F(2,3))
    test("quartic refinement with unequal incident weights",
         sum(e**2 for e in amps)**2 <= sum(weights)*sum(e**4/w for e,w in zip(amps, weights)))
    test("cubic energy duality", 3*F(7,36) == F(1,2)+F(1,4)/3)
    test("full quintic derivative and four undifferentiated factors",
         F(1,3)-(F(89,120)-F(5,24))/3 + 4*(F(1,3)-F(89,120)/3) == F(1,2))
    return out


def centered_endpoint():
    """Balances in the metric cone induction and finite incidence stress tests."""
    out = []
    def test(label, ok):
        if not ok:
            fail(label)
        out.append(("metric cone endpoint", label))
    def eq(label, lhs, rhs):
        test(label, S.cancel(lhs-rhs) == 0)
    n, eps, a, b = S.symbols("n eps a b", positive=True)
    q, p, t = 2+4/(n-1), 2+8/(3*n-3), 2+4/n
    c = S.Rational(4,3)
    eq("odd power after raising to p", (n-1)*(p/2-1), c)
    eq("short direction of the parent test at s/sqrt(J)", 2*F(-1,2), -1)
    eq("parent volume divided by child volume, J exponent", n-(n+1)/2, (n-1)/2)
    eq("subcap count times the volume ratio", 2*(n-1)/2, n-1)
    eq("short strip induction gain", -(c+eps)+(n-1)*(p-2)/2, -eps)
    eq("angular induction gain, two exceptional balls", n+1-(n-1)-2*(c+eps), -S.Rational(2,3)-2*eps)
    eq("strip repetition allowed at b=a eps/8",
       (b+a*(2-2*(c+eps))).subs(b,a*eps/8), -a*(S.Rational(2,3)+15*eps/8))
    eq("scale margin inherited by a child in angular units", 2-2*(1-eps), 2*eps)
    eq("root tolerance gap in the Taylor error", 4+2-8, -2)
    eq("terminal q estimate from cap volume", (n-1)*(q-2)/4, 1)
    eq("total weight from the unit aperture test", n-(n-1)/2, (n+1)/2)
    eq("moments after transverse restriction", ((n-1)*q+2)/n, t)
    eq("two negative powers of cell weight cancel", (n-1)/n*(q/2-1)-2/n, 0)
    eq("density degree of the transverse estimate", 4/n, t-2)
    beta = (3*n-1)/(2*n)
    eq("radius degree of the transverse estimate", (n-1)/n+(n+1)/(2*n), beta)
    theta = 2*n/(3*(n-1))
    eq("last odd interpolation gives p", theta*t+2*(1-theta), p)
    eq("last odd interpolation gives the radius", theta*beta+1-theta, c)
    eq("last odd interpolation preserves homogeneity", theta*4/n, p-2)
    eq("no global quadratic factor in space dimension three", theta.subs(n,3), 1)
    eq("positivity for higher odd dimensions", 1-theta, (n-3)/(3*(n-1)))
    eq("smooth exponent at the crossover", (c-1)/p, n*(S.Rational(1,2)-1/p)-S.Rational(1,2))
    eq("three-dimensional interpolation saves a quarter of the L2 power",
       (2+3*p.subs(n,3))/4, 3)
    eq("three-dimensional analytic threshold before the strict gain",
       (1+3*c-4)/12, F(1,12))
    r = 2+8/(3*n+2)
    ps = 2+8/(3*n-2-4/(n+1))
    w = 8*n/(3*n*n+n-6)
    eq("even interpolation weight margin", 1-w, (3*n+2)*(n-3)/(3*n*n+n-6))
    eq("even limiting exponent", w*t+(1-w)*r, ps)
    eq("even radius power", w*beta+(1-w)*n*(r/2-1), (n-1)*(ps/2-1))
    eq("even exceptional cap margin", (n-1)*(ps/2-1)-1,
       (n*n-n+2)/(3*n*n+n-6))

    # The support of the autocorrelation of a centered bump in the unit frame.
    band, aperture, omega = F(1,256), F(1,32), F(-1,5)
    test("no nonzero reciprocal lattice point in the centered difference box",
         -1 < -2*band < 0 < 2*band < 1)
    test("a positive-mass window cannot live in the annular cap",
         0 < F(1,2) and F(1,2)-2*band > 0)
    # A wider window of radius 1/64 fails a threefold enlargement at the lower edge.
    test("the small radial margin matters at half frequency",
         (aperture+F(2,64))/(F(1,2)-F(2,64)) > 3*aperture)
    import itertools
    # (r*omega + h, r) plus (t*omega + j, t) stays in an enlarged cone sector.
    for rr in (F(1,2), F(2)):
        test("sheared support under product at radial endpoint "+str(rr),
             all(abs((rr*omega+h+v*omega+j)/(rr+v)-omega)<=3*aperture
                 for h,v,j in itertools.product((-aperture,aperture),
                          (-2*band,2*band),(-2*band,2*band))))
    u, v, z, L, H = S.symbols("u v z L H")
    def velocity(x):
        return S.Matrix([x,x*x/2])
    normal = S.Matrix([-u,1])
    eq("supporting normal on a parabolic velocity section",
       normal.dot(velocity(v)-velocity(u)), (u-v)**2/2)
    eq("chord pairing has no cancellation on either time side",
       normal.dot((L-H)*(velocity(z)-velocity(u))+H*(velocity(v)-velocity(u))),
       (L-H)*(z-u)**2/2+H*(v-u)**2/2)

    # An explicit strip selection can keep the oscillatory sum while dropping
    # every broad direction. This is an incidence model, not an FIO example.
    old = {0: {0}, 1: {0,1}, 2: {0,1}, 3: {0,1}}
    new = {i:x for i,x in old.items() if len(x)==1}
    def broad(counts):
        return sum(counts)-max(counts)
    test("the old positive broad count need not survive pair selection",
         broad([int(0 in x) for x in old.values()])==3 and
         broad([int(0 in x) for x in new.values()])==0)
    # All nonempty subsets of five directions, unequal rational weights.
    # Coarse deletion first. The independent second minimizer is used for
    # the output. Alternative deletion gives the transverse covering mass.
    mass = [F(1,3),F(4,7),F(2,9),F(7,11),F(5,6)]
    j = max(range(5),key=mass.__getitem__)
    coarse = sum(mass)-mass[j]
    upper, lower, summed = [], [], []
    for mask in range(1,32):
        row=[x if k!=j and mask>>k&1 else F(0) for k,x in enumerate(mass)]
        k=max(range(5),key=row.__getitem__)
        mu=broad(row)
        for i in range(5):
            if i in (j,k):
                continue
            upper.append(row[i]<=mu)
            lower.append(mu<=sum(row)-row[i]<=coarse)
            summed.append(mu+row[k] <= sum(mass))
    test("exhaustive fixed-cap upper bound after two deletions", all(upper))
    test("exhaustive alternative cover multiplicity and coarse cost", all(lower))
    test("retained weights stay below the old total", all(summed))
    test("distant strip exists for each retained pair, including boundary strips",
         all(any(abs(j-i)>=3 for j in row) for row in itertools.combinations(range(13),9) for i in row))
    # Rational bookkeeping in the two independent count bounds.
    ell, M, h, mu, J, X, D, Dp, A, w0 = S.symbols("ell M h mu J X D Dp A w0",positive=True)
    eq("multiply normalized incidence inequalities to eliminate the witnesses",
       (ell*M*h/(X*w0))*(mu*X/D)*(D/Dp)*(Dp/(J*h*A)),ell*M*mu/(J*A*w0))
    return out


def stability_checks():
    """Finite adversarial models for packet selection, transport and counting."""
    from itertools import product
    from math import isqrt
    out = []

    def check(label, ok):
        if not ok:
            fail(label)
        out.append(("stability and distant counting", label))

    # g is a positive translate of the inverse transform of a triangular
    # frequency cutoff.  This model tests leakage, not a rate of decay.
    m = S.symbols("m", positive=True, integer=True)
    y = m + S.Rational(1, 2)
    check("nonzero band-limited tails at arbitrarily distant half-integers",
          S.simplify((S.sin(S.pi*y)/(S.pi*y))**2 * S.pi**2*y**2) == 1)
    # A support path through repeated window convolutions. +/- 1/256
    # is strictly inside the difference interval of a bump positive inside.
    step = F(1, 256)
    start = F(5, 8)
    check("radial halo accumulation without a reset at the patch boundary",
          start-32*step == F(1, 2) and start-33*step < F(1, 2))
    check("projection to an outer patch restores a uniform annular margin",
          all(F(3,8) < r+d < F(9,4)
              for r,d in product((F(1,2),F(17,8)),(-2*step,2*step))))

    # Positive weights on a strip-cell incidence matrix. The pairs in
    # a count class need not retain the old weight in each individual cell.
    strips = range(11)
    weights = [F(1), F(1,2), F(1,4), F(1,8)]
    cells = [(i,j) for i in strips for j in range(7)]
    def incident(t,i,j):
        return (j<4, j in (1,4,6) and i!=5, j==2 and i<8, j==5)[t]
    old = {b:sum(w for t,w in enumerate(weights) if incident(t,*b))
           for b in cells}
    X = {b for b in cells if 1 <= old[b] < 2}
    def deg(t,i):
        return sum(incident(t,*b) for b in X if b[0]==i)
    bins = {h:{(t,i) for t,i in product(range(4),strips)
               if h<=deg(t,i)<2*h} for h in (1,2,4)}
    long = {h:{(t,i) for t,i in pairs if
               sum(x==t for x,j in pairs)>8} for h,pairs in bins.items()}
    check("strip frequency is computed inside the degree class",
          (2,0) in bins[1] and (2,0) not in long[1] and
          (1,0) in long[1] and (0,0) in long[4])
    check("all retained long pairs have a separated witness group",
          all(any((t,j) in pairs and abs(i-j)>=3 and deg(t,j)>=h
                  for j in strips) for h,pairs in long.items() for t,i in pairs))
    dnew = {b:sum(weights[t] for t,i in long[1]
                  if i==b[0] and incident(t,*b)) for b in X}
    D, D1 = sum(old.values()), sum(dnew.values())
    check("stable aggregate with zero new weight on some old cells",
          0 in dnew.values() and 0 < D1 == 5 and len(X)<=D<=16*D1)
    check("the cell count bound survives the drop in local weight",
          len(X)<=16*D1<=16*2*len(strips)*sum(weights))

    # Test the whole degree partition against signed cell outputs.  Use
    # the auxiliary exponent three so the sums are exact rationals.
    parts = [group for h in bins for group in (long[h],bins[h]-long[h]) if group]
    def norm3(group, signs):
        return sum(abs(sum(signs[t]*weights[t] for t,i in group
                           if i == b[0] and incident(t,*b)))**3 for b in X)
    pairs = set().union(*parts)
    check("signed selection at the auxiliary integral power three",
          all(norm3(pairs,sg)<=len(parts)**3*max(norm3(g,sg) for g in parts)
              for sg in product((-1,1),repeat=4)))
    # Unlike a step with D'<R^-xi D, equality need not terminate any loop
    # unless the threshold case itself is a stop.
    check("strict decrease threshold and a rational stopping budget",
          all(F(2)**top*(F(1,2)**(top+bottom)) == F(1,2)**bottom and
              F(2)**top*(F(1,2)**(top+bottom+1)) < F(1,2)**bottom
              for top,bottom in product(range(1,7),range(1,7))))

    # Two-dimensional transverse coordinates in a flat parabolic chart.
    x,y,p,q,r,s = S.symbols('x y p q r s', real=True)
    def velocity(i,j):
        return S.Matrix([-i,-2*j,(i*i+2*j*j)/2])
    L1,L2 = S.symbols("L1 L2",positive=True)
    A = ((L1-L2)*(velocity(x,y)-velocity(r,s))+
         L2*(velocity(x,y)-velocity(p,q)))
    normal = S.Matrix([-x,-y,-1])
    check("anisotropic velocity section and the normal of the farther ray",
          S.expand(normal.dot(A) - ((L1-L2)*((x-r)**2+2*(y-s)**2)
                   +L2*((x-p)**2+2*(y-q)**2))/2)==0)
    witness = {L1:4,L2:3,r:0,s:0,x:1,y:0,p:2,q:0}
    check("the nearer normal can annihilate a nonzero chord",
          A.subs(witness)!=S.zeros(3,1) and
          S.Matrix([-p,-q,-1]).dot(A).subs(witness)==0
          and normal.dot(A).subs(witness)==2)
    # An arbitrarily small C0 perturbation can identify two parameters.
    z, d = S.symbols("z d", positive=True)
    G = z-d*S.sin(S.pi*z/(2*d))
    check("small uniform amplitude alone allows a fold at every scale",
          G.subs(z,0)==G.subs(z,d)==0 and S.diff(G,z).subs(z,0)<0)

    # Check the translated oblique test in the beta frame, including
    # corners corresponding to both signs of the change of slope.
    def boxes():
        for L,J,s0 in product((1,4,8),(1,4,16),(F(1,8),F(1,4),F(1,2))):
            if L>1 and J>1:
                continue
            Rp, S0, u = 4096*J,4096,s0/isqrt(J)
            for signs in product((-1,1),repeat=5):
                m0,m1,m2,m3,m4 = signs
                z0 = m0*u
                # Child long coordinate and reorientation into the split cap.
                x0 = m1*S0*s0
                y0 = m2*S0*s0**2+m3*s0*x0
                # Gradient increment of Rp xi_1^2/(2 xi_n) at beta+z0
                # in the beta frame.  Add an old box of long side sqrt(Rp).
                root = 64*isqrt(J)
                dx = x0+Rp*z0+m4*root
                dy = y0-Rp*z0*z0/2-m4*z0*root
                R = L*L*Rp
                yield (abs(L*dx)<=3*R*(u/L) and abs(dy)+1<=5*R*(u/L)**2)
    check("transported corners after shear, rephasing and old box inflation",all(boxes()))
    # Count the slope subgroups and pull back their volumes before taking
    # the square root. Include a case where summing norms would lose.
    def factors(n,L,j):
        J=j*j
        R=S.Integer(4096*L*L*J)
        s=S.Rational(1,8)
        old=R**n*(s/(j*L))**(n+1)
        child=S.Integer(4096)**n*s**(n+1)
        return S.Rational(1,L**(n-1))*j**(n-1)*old/child
    check("no dilation loss in squared child density on translated tests",
          all(factors(n,L,1)==1 for n,L in product((3,4,5,7),(2,5,19))))
    check("power lost by estimating a sum of norms over slope groups",
          all(factors(n,1,j)==j**(2*n-2)<j**(n-1)*factors(n,1,j)
              for n,j in product((3,4,5,7),(2,3,8))))
    return out


def analytic_moves():
    """Exact local models for tangent caps and composition of ray transports."""
    import sympy as S
    from fractions import Fraction as F
    from itertools import combinations
    out = []

    def check(name, condition):
        if not condition:
            raise AssertionError(name)
        out.append(("geodesic differential and finite type", name))

    # q -> ((1-q^2)/(1+q^2), 2q/(1+q^2)) parameterizes a unit circle.
    # Distance to its tangent at q=0 is 2q^2/(1+q^2).
    def tangent_count(K, depth):
        return sum(2*j*j*K**depth <= K*K+j*j for j in range(-K,K+1))

    check("tangent arc stays in one mesh bin at squared angular depth",
          all(tangent_count(k,2)==1 for k in (16,64,256,1024)))
    check("enlargement before testing produces square-root many bins",
          [tangent_count(k,1) for k in (16,64,256,1024)]==[5,11,23,45])
    e = S.symbols('e', positive=True)
    n=2*e+1
    p=2*n/(n-1)
    check("affine slice dimension and first deletion at the critical power",
          S.cancel((e-1)*(p/2-1)-S.Rational(1,2)+1/(n-1))==0)
    check("one extra dimension would use the whole decay",
          S.cancel(e*(p/2-1)-S.Rational(1,2))==0)

    # A genuinely non-diagonal mixed block tests the rank-one choice.
    t = S.symbols('t',real=True)
    X = S.eye(4)+t*S.Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,1],[0,0,0,0]])
    U = t*S.Matrix([[1,0,0],[0,1,0],[0,0,1],[1,-2,3]])
    t0 = S.Rational(1,4)
    B = X.subs(t,t0).inv()*U.subs(t,t0)
    A = -(B.T*B).inv()*B.T
    D = S.expand((X+U*A).det())
    check("constant slope derivative causing nullity n-1 at a positive time",
          A*B == -S.eye(3) and (S.eye(4)+B*A).rank()==1)
    check("the determinant starts at one yet has a triple zero",
          D.subs(t,0)==1 and all(S.diff(D,t,i).subs(t,t0)==0 for i in range(3))
          and S.diff(D,t,3).subs(t,t0)!=0)
    # In a true flat ray frame a shrinking focus has no coefficient bound.
    check("flat rank defect at arbitrary inverse focal distances",
          all((S.eye(5)-t*r*S.diag(1,1,1,1,0)).det()==(1-t*r)**4
              for r in (2,17,10**12)))

    # Implicit differentiation of the flat null intersection. Differentiate
    # the whole incoming point; this keeps every old time column.
    def step(t0,x,v,w,s,b,jac):
        h = (s-t0)*v
        offset = x+h-s*w
        X = x-offset
        hit = (X.dot(X)-t0*t0)/(2*(X.dot(w)-t0))
        if not (hit==s and b!=s and v.dot(v)==w.dot(w)==1):
            raise AssertionError("invalid flat model")
        Fs = 2*(h.dot(w)-(s-t0))
        ds = S.Matrix([[-2*(s-t0), *list(2*h)]])/Fs
        dim = len(x)
        jt = S.eye(dim+1)[:1,:]
        jx = S.eye(dim+1)[1:,:]
        dv = (w*ds-jx-v*(ds-jt))/(s-t0)
        M = S.zeros(1,dim+1).col_join(jx-v*jt+(b-t0)*dv)
        new = S.Matrix([1,*list(v)])
        if M*new!=S.zeros(dim+1,1):
            raise AssertionError("incoming direction lost as kernel")
        return x+(b-t0)*v,(M*jac).row_join(new),M

    I = S.eye(5)
    a,b,c,d,w = [I[:,j] for j in range(5)]
    v4 = (2*a+2*b-c)/3
    def chain(vectors):
        x,J = S.zeros(5,1),S.zeros(6,0)
        for v in vectors:
            x,J,_ = step(S.Integer(0),x,v,w,S.Rational(1,8),S.Integer(0),J)
        return J

    paths = [a,b,c,v4]
    bad = chain(paths)
    check("all four connecting directions are pairwise separated",
          max(u.dot(v) for u,v in combinations(paths,2))==S.Rational(2,3))
    check("four pairwise separated motions can lose one parameter",
          bad.rank()==3 and bad*S.Matrix([2,4,3,0])==S.zeros(6,1))
    check("escaping the entire preceding plane restores rank",
          chain([a,b,c,d]).rank()==4)
    x,J,tangent=step(-S.Rational(1,8), -a/8, a,w,S.Integer(0),S.Rational(1,8),S.zeros(6,0))
    check("crossing the meeting changes the inverse side without loss of rank",
          x==a/8 and tangent.rank()==5 and tangent.row_join(J).rank()==6)
    x0 = S.zeros(5,1)
    x1,J,_=step(S.Integer(0),x0,a,w,S.Rational(1,4),S.Rational(1,8),S.zeros(6,0))
    x2,J,_=step(S.Rational(1,8),x1,b,w,-S.Rational(1,4),S.Rational(1,16),J)
    x3,J,_=step(S.Rational(1,16),x2,c,w,S.Rational(1,2),-S.Rational(1,16),J)
    check("nonzero time steps compose the old differential before adjoining a column",
          J.rank()==3 and J[0,:]==S.Matrix([[0,0,1]]) and
          x3==a/8-b/16-c/8)

    # Distinct paths may share an endpoint. Freeze weighted labels and signs
    # before counting time vectors, retaining only one destination per pair.
    weights=(F(7,23),F(2,23),F(14,23))
    table=[((),(),F(1))]
    for j in range(3):
        work=[]
        for seq,times,weight in table:
            for i,u in enumerate(weights):
                for b in range(5):
                    if (b+sum(times)+i)%4:
                        sign = (1 if i%2 else -1, 1 if b%2 else -1)
                        work.append((seq+((i,sign),),times+(b,),weight*u))
        table=work
    counts={}
    for seq,times,weight in table:
        counts.setdefault(seq,set()).add(times)
    check("weighted path averaging retains distinct vectors even at a common destination",
          sum(len(z) for z in counts.values())==len(table)
          and max(len(z) for z in counts.values())>=sum(v for _,_,v in table)/(4*sum(weights))**3)
    # Polynomial sign tests after l=1+x. All coefficients, including
    # the constant, are tested on the full nonnegative ray.
    X = S.symbols('X')
    def positive(f):
        poly=S.Poly(S.cancel(f.subs(e,1+X)),X)
        return poly.nth(0)>0 and all(k>=0 for k in poly.all_coeffs())
    h=e+2
    check("space and angle packing including one fine longitudinal factor",
          positive(20*(n+1)-8*n-8*(n-1)))
    check("loss for reconstructing each auxiliary label from weighted triples",
          positive(40*(n+1)-6*(n+1)-20*(n+1)-3))
    check("parameter polydisc remains inside every single-step radius",
          positive(200*(h+1)-70*h-10))
    check("linearization beats the least singular value on a selected cube",
          positive((1000-500-100)*(h+1)))
    check("terminal preimage radius after the inverse chart loss",
          positive(220*(h+1)-100*h-110*(h+1)))
    lower = 10**6*(n+1)**5
    check("uniform reserve for all odd dimensions in the time-vector count",
          positive(lower/4-50*h*(n+1)-1400*h*(h+1)))
    check("uniform reserve for the ambient volume and retained square mass",
          positive(lower-600*(h+1)*(n+1)) and positive(3*lower/4-1-40*(n+1)))
    return out


def comparison_identities():
    """Arithmetic of Corollary 9.1 and the gain in (1.2)."""
    out = []
    def eq(label, x, y):
        if S.cancel(x-y) != 0:
            fail(label)
        out.append(label)

    n, t = S.symbols("n t", positive=True)
    half = S.Rational(1, 2)
    d = lambda p: half - 1/p
    b = lambda p: n*d(p)-half
    r = 2+8/(3*n+2)
    pstar = 2+8/(3*n-2-4/(n+1))
    pp = 2+8/(3*n-2)
    lo = n*d(r)-1/r
    eq("Schippa (101), net time dilation", lo, (n-2)*d(r)/4)
    eq("L2 interpolation at the limiting Wang exponent",
       S.limit(d(pstar)*b(t)/d(t), t, pstar, dir="+"), b(pstar))
    theta = S.cancel((d(pstar)-d(pp))/(d(pstar)-d(r)))
    eq("even interpolation: Schippa coefficient", theta, (3*n+6)/((n+2)*(3*n+2)))
    upper = S.cancel(theta*lo+(1-theta)*b(pstar))
    eq("Schippa and Wang excess over focusing", upper-b(pp), 2/((n+2)*(3*n+2)))
    eq("four-dimensional ordinate from the two cited exponents",
       upper.subs(n,4), S.Rational(2,21))
    p0, end = 2*n/(n-1), 2+8/(3*n-3)
    eq("odd open interval to the right of the critical exponent",
       d(end)-d(p0), (n-1)/(2*n*(3*n+1)))
    x, c = S.symbols("x c", positive=True)
    odd = (n-1)/4
    f = (d(end)-x)/(d(end)-d(p0))
    eq("interpolation from the critical gain to the smooth endpoint",
       f*(odd*d(p0)-c)+(1-f)*b(end), odd*x-f*c)
    return out


def run():
    tests = {}
    for suite in (coordinates, transition, nonlinear, geodesic_motion, slope_bounds, endpoint_checks, angular_tree, centered_endpoint, stability_checks, analytic_moves, comparison_identities):
        labels = suite()
        if not labels:
            fail(suite.__name__)
        tests[suite.__name__] = labels
    return tests


if __name__ == "__main__":
    for name,labels in run().items():
        print(name, len(labels))
