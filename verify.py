"""PC-91484. Exact arithmetic certificate. Run with ordinary Python 3.10+.
Only the standard library is needed. This checks the finite arithmetic and
the seven example boxes. The geometric argument is in README.md.
"""
from fractions import Fraction as F
from math import comb
from itertools import product, combinations


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def power_coeffs(values):
    """Interpolate a degree <= n polynomial at 0, 1, ..., n.
    Use exact forward differences and the Newton binomial basis."""
    v = list(map(F, values))
    result = [F(0)]*len(v)
    basis = [F(1)]
    while v:
        for i, a in enumerate(basis):
            result[i] += a*v[0]
        k = len(basis)
        basis = [(a-(k-1)*b)/k for a,b in zip([F(0)]+basis, basis+[F(0)])]
        v = [y-x for x,y in zip(v,v[1:])]
    return result


def coefficients(f, n, lo, hi):
    """Power coefficients after x=(lo+hi*T)/(1+T), clearing (1+T)^n."""
    lo,hi=F(lo),F(hi)
    g=lambda t: (1+t)**n * f((lo+hi*t)/(1+t))
    c=power_coeffs(g(i) for i in range(n+1))
    for v in (n+1,n+3):
        require(sum(a*v**i for i,a in enumerate(c)) == g(v), "degree")
    require(c[0] == f(lo) and c[-1] == f(hi), "endpoint")
    return c


def positive(name, f, n, nodes):
    c=[]
    for lo,hi in zip(nodes,nodes[1:]):
        c.extend(coefficients(f,n,lo,hi))
    require(min(c)>0,(name,min(c)))
    print(name,"entries",len(c),"minimum",min(c))
    return len(c)


def endpoint():
    # H(b,t)(1+t), b=9/10+w, t=x/(1+x), with denominator cleared.
    def H(w,x):
        b=F(9,10)+w
        t=F(x,1+x)
        return 1000*(1+x)**2*((1+t)*(11-2*t)*(2*b-1)*b*b
                    -(4*b*(1+t)-(2*t-1))*(b*b+t))
    c=[power_coeffs(H(w,x) for x in range(3)) for w in range(4)]
    rows=[power_coeffs(c[w][i] for w in range(4)) for i in range(3)]
    require(rows==[[3402,22140,36600,18000],[6740,61700,104000,50000],
                   [442,29440,58600,28000]],"line constraint")
    print("Line constraint: 12 positive coefficients")
    s=lambda t:(2*t-1)/(1+t)
    U=lambda t:(23-17*t+2*t*t)/((1+t)*(7-2*t))
    a,h=F(93,100),F(23,20)
    require(U(h)<s(h) and U(a)<F(9,10),"cutoffs")
    require(max(U(x)+F(11,8)*x for x in (a,h))<F(437,200),"secant")
    require(F(9,10)+F(11,8)*a<F(437,200),"small t")
    # 10 > (25/12 + sqrt(23/20))^2
    r=F(25,12)
    require(10-r*r-h>0 and (10-r*r-h)**2>4*r*r*h,"separation")
    K=F(81,200)
    require((1+h)/(1+r*r)<K and 1-F(4,5)*h/(1+h)-K>0,"convexity")
    require(9-F(90,16)+F(105,256)>F(9,10)*K*F(72,7),"fourth derivative")
    require(F(36,5)*K < F(43,10) and F(9,10)**2*F(43,10)<F(129,64)**2,
            "middle projection")
    print("Endpoint, convexity and directional constants OK")


def finite_polynomials():
    l,h,k=F(1,2),F(23,20),F(257,275)
    A=lambda t:F(89,80)+t/10
    n=positive("Tail", lambda w:2-w*(1-w)*(15*w-9)**2,4,
               [F(3,5),F(4,5),F(9,10),1])
    nodes=[0,F(1,5),F(3,10),F(7,20),F(2,5),F(4,5)]
    for t,y in product((l,h),(F(0),F(2,3))):
        def corner(u):
            p=u*(9-15*u*u)
            C=A(t)+y/3+(3*u*u-1)/2
            V=(1+t)*u/2+y
            return (11-t)*C*C-2*V*C*p-p*p
        n+=positive(f"Corner ({t},{y})",corner,6,nodes)
    n+=positive("Slope",lambda t:(210*t-32*(1+t))**2-
                441*t*(1+t)**2*(2+t)**2,5,[l,h])
    for tag,lo,hi in (("left",l,k),("right",k,h)):
        def margin(t):
            B=F(9,10) if tag=="left" else F(437,200)-11*t/8
            R=1+t
            return t*(9-6*t)**2-(R*R*(B*A(t)+F(3,200))-R*(2*t-1)/2)**2
        n+=positive("Margin "+tag,margin,6 if tag=="left" else 8,[lo,hi])
    print("Total univariate coefficient entries:",n)


def equations(x,y):
    # Barycentric coordinates (x,y,1-x-y), opposite squared sides (20,21,22).
    z=1-x-y
    q1=22*y*y+21*z*z+23*y*z+2
    q2=22*x*x+20*z*z+21*x*z+2
    q3=21*x*x+20*y*y+19*x*y+2
    return (400*x*x*q1**3-484*z*z*q3**3,400*y*y*q2**3-441*z*z*q3**3)


def check_boxes():
    points=[(27690,943504),(31360,32078),(214034,390190),(350293,344308),
            (361096,359305),(377696,238632),(949531,25021)]
    for p,q in combinations(points,2):
        require(max(abs(a-b) for a,b in zip(p,q))>2,"disjointness")
    N=10**6
    for i,(a,b) in enumerate(points,1):
        require(min(a,b)>1 and a+b+2<N,"inside the triangle")
        def evaluate(x,y):
            return equations(F(a+x,N),F(b+y,N))
        def minus(v,w):
            return tuple(s-t for s,t in zip(v,w))
        A,C=minus(evaluate(1,0),evaluate(-1,0))
        B,D=minus(evaluate(0,1),evaluate(0,-1))
        det=A*D-B*C
        require(det!=0,"matrix")
        def face(side,axis,v):
            f,g=evaluate(side,v) if axis==0 else evaluate(v,side)
            out=D*f-B*g if axis==0 else A*g-C*f
            return side*det*out
        for axis,side in product((0,1),(-1,1)):
            co=coefficients(lambda v:face(side,axis,v),8,-1,1)
            require(min(co)>0,("box",i,axis,side))
        print("Box",i,"all four faces OK")
    print("Seven disjoint boxes: 28 faces, 252 strict sign checks")


if __name__=="__main__":
    endpoint()
    finite_polynomials()
    check_boxes()
    print("All exact checks passed.")
