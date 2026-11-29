/* wavefun_j3_solver.cpp -- untwisted J=3 coordinate-space wavefunction
 *
 * The third-order equation is the one derived in SoVMainNikolay.tex,
 * Appendix "Derivation of the untwisted three-site cross-ratio equation":
 *
 *   A3 f''' + A2 f'' + A1 f' + A0 f = a0 f,
 *
 * for arbitrary inhomogeneities theta_1,theta_2,theta_3 and equal site spins
 * s_1=s_2=s_3=s.  We multiply the equation by x-1 and solve the resulting
 * polynomial-coefficient equation.  Its only singular points are 0,1,infinity.
 *
 * The code follows the architecture of wavefun_solver.cpp: arbitrary MPFR
 * precision, Frobenius bases, Taylor-chart continuation, connection matrices,
 * a hatted antiholomorphic system, and a stdin/stdout protocol suitable for a
 * Wolfram Language wrapper.
 *
 * Header (kept compatible with wavefun_solver):
 *   Ndig J maxN nshift mode
 *   phi                    (must be zero)
 *   h
 *   theta_1 theta_2 theta_3
 *   s_1 s_2 s_3            (must be equal)
 *   spinS                   (integer; hDot=h+spinS)
 * Every complex number is written as two decimals: Re Im.
 *
 * Modes:
 *   0: connection and pairing data at supplied a0,a0Dot.
 *      input:  a0 a0Dot
 *      output: 9 holomorphic connection entries, 9 hatted entries,
 *              3 diagonal entries of C, 6 off-diagonal residuals at x=1,
 *              and 6 relative residuals.
 *   1: quantise a0,a0Dot by Gauss--Newton.
 *      input:  a0Seed a0DotSeed maxIter tolExponent fdExponent
 *      output: nIter, a0, a0Dot, residualNorm, C_00,C_11,C_22.
 *   2: evaluate the symmetric remainder G(x,conj(x)).
 *      input:  a0 a0Dot nPts, followed by nPts complex x values.
 *      output: nPts complex values.
 *   3: evaluate the holomorphic and hatted bases and their first two
 *      derivatives.  The output is 18 complex values per point, ordered as
 *      f_1,f_2,f_3,f'_1,...,f''_3, followed by the same hatted data.
 *   4: evaluate the reduced equal-state norm integral for the homogeneous
 *      scalar quarter-spin chain.  The ordinary state and its canonical
 *      global shadow (h,hDot)->(1-h,1-hDot) are constructed internally.
 *      input:  a0 a0Dot, singularOrder bulkOrder patchFraction
 *      output: low/high point counts, r2, the analytic combined shadow
 *              factor, ordinary/global-shadow cyclicity residuals, low/high
 *              canonical integrals, low/high logarithmic coefficients, and
 *              the absolute/relative embedded-order change.
 *
 * On the Euclidean slice the dotted equation is represented by the hatted
 * data
 *   hHat=hDot, thetaHat_a=-conj(theta_a), a0Hat=-conj(a0Dot).
 * The extra minus sign is specific to the odd, three-site constant charge:
 * reversing the site order sends a0 -> -a0.  Parity-symmetric a0=0 tests
 * cannot detect this sign.  The bilinear
 *   H=sum_i C_ii f_i(x) conj(fHat_i(x))
 * is the channel remainder on which the ODE acts.  Mode 2 converts it to the
 * symmetric remainder using
 *   G=[x/(1-x)^2]^(s-h/3)
 *     [xDot/(1-xDot)^2]^(s-hDot/3) H.
 * The diagonal form of C is imposed in the x=0 Frobenius basis.  Its two
 * nontrivial ratios are found by least squares from the six forbidden
 * off-diagonal products in the x=1 basis.  At an eigenvalue all six vanish.
 * Mode 1 currently imposes these local single-valuedness conditions only; for
 * equal inhomogeneities the U=1 cyclicity condition is a separate selector.
 * Logarithmic/resonant Frobenius cases are detected and rejected explicitly.
 */

#include <algorithm>
#include <atomic>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <boost/multiprecision/mpfr.hpp>

#include "norm_quadrature.hpp"

namespace mp = boost::multiprecision;
using Real = mp::mpfr_float;
static unsigned long gDefaultPrecision = 0;

struct Cmplx {
    Real re, im;
    Cmplx() : re(0), im(0) {}
    Cmplx(Real r, Real i) : re(std::move(r)), im(std::move(i)) {}
    Cmplx(double r) : re(r), im(0) {}
};

static Cmplx operator+(const Cmplx& a,const Cmplx& b){return {a.re+b.re,a.im+b.im};}
static Cmplx operator-(const Cmplx& a,const Cmplx& b){return {a.re-b.re,a.im-b.im};}
static Cmplx operator-(const Cmplx& a){return {-a.re,-a.im};}
static Cmplx operator*(const Cmplx& a,const Cmplx& b){
    return {a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re};
}
static Cmplx operator/(const Cmplx& a,const Cmplx& b){
    Real d=b.re*b.re+b.im*b.im;
    return {(a.re*b.re+a.im*b.im)/d,(a.im*b.re-a.re*b.im)/d};
}
static Cmplx& operator+=(Cmplx& a,const Cmplx& b){a.re+=b.re;a.im+=b.im;return a;}
static Cmplx conj(const Cmplx& z){return {z.re,-z.im};}
static Real cabs(const Cmplx& z){return mp::sqrt(z.re*z.re+z.im*z.im);}
static Cmplx cexp(const Cmplx& z){
    Real e=mp::exp(z.re); return {e*mp::cos(z.im),e*mp::sin(z.im)};
}
static Cmplx clog(const Cmplx& z){
    return {mp::log(cabs(z)),mp::atan2(z.im,z.re)};
}
static Cmplx cpow(const Cmplx& z,const Cmplx& p){
    if(p.re==0&&p.im==0)return Cmplx(1.0);
    if(z.re==0&&z.im==0)return Cmplx(0.0);
    return cexp(p*clog(z));
}
static Cmplx readCmplx(std::istream& in){
    std::string a,b; in>>a>>b; return {Real(a),Real(b)};
}
static void writeCmplx(std::ostream& out,const Cmplx& z,int n){
    out<<z.re.str(n,std::ios_base::fixed)<<" "<<z.im.str(n,std::ios_base::fixed)<<"\n";
}

using Poly=std::vector<Cmplx>;
static Cmplx pc(const Poly& p,int k){
    return k>=0&&k<(int)p.size()?p[k]:Cmplx(0.0);
}
static Poly mulPoly(const Poly& a,const Poly& b){
    Poly c(a.size()+b.size()-1);
    for(size_t i=0;i<a.size();++i)for(size_t j=0;j<b.size();++j)c[i+j]+=a[i]*b[j];
    return c;
}
static Poly scalePoly(const Poly& a,const Cmplx& z){
    Poly c=a; for(auto& q:c)q=q*z; return c;
}
static Poly shiftPoly(const Poly& p,const Cmplx& x0){
    Poly a=p;
    for(int i=(int)a.size()-2;i>=0;--i)
        for(int j=i;j<(int)a.size()-1;++j)a[j]+=x0*a[j+1];
    return a;
}

/* P[j] multiplies the j-th derivative, j=0,...,3. */
struct J3ODE {
    Cmplx h,s,a0;
    std::array<Cmplx,3> th;
    std::array<Poly,4> P;

    void build(const Cmplx& hIn,const Cmplx& sIn,
               const std::array<Cmplx,3>& thIn,const Cmplx& a0In){
        h=hIn;s=sIn;th=thIn;a0=a0In;
        const Cmplx I(Real(0),Real(1)),one(1.0),two(2.0),three(3.0),four(4.0),seven(7.0);
        Cmplx t12=th[0]-th[1],t13=th[0]-th[2],t23=th[1]-th[2];
        Poly xm1={-one,one},x={Cmplx(0.0),one};

        Poly A3=scalePoly(mulPoly(mulPoly(x,x),mulPoly(xm1,xm1)),-I);
        Cmplx q0=I*(two-h+three*s)-t12;
        Cmplx q1=t13-I*(four+h-three*s);
        Poly A2=mulPoly(mulPoly(x,xm1),Poly{q0,q1});

        Cmplx b0=(one-h+s)*(t12-two*I*s);
        Cmplx b1=I*(two+h-h*h-s+four*h*s-seven*s*s)-two*t12-four*s*t23;
        Cmplx b2=(one+h-s)*(t13-two*I*(one-s));
        Poly A1={b0,b1,b2};

        Cmplx ctheta=h-h*h-three*s+two*h*s+s*s;
        Cmplx rs=I*s*(h*h-h+three*s-four*h*s+three*s*s);
        Cmplx n0=rs+ctheta*th[0]+two*s*(two*s-h)*th[1]
                   -two*s*s*th[2]+two*th[0]*th[1]*th[2];
        Cmplx n1=rs-ctheta*th[0]+two*s*s*th[1]
                   +two*s*(h-two*s)*th[2]-two*th[0]*th[1]*th[2];

        P[3]=mulPoly(A3,xm1);
        P[2]=mulPoly(A2,xm1);
        P[1]=mulPoly(A1,xm1);
        P[0]={n0+a0,n1-a0};
    }

    std::array<Cmplx,3> rho0()const{
        const Cmplx I(Real(0),Real(1));
        return {Cmplx(0.0),h-s,Cmplx(1.0)-Cmplx(2.0)*s-I*(th[0]-th[1])};
    }
    std::array<Cmplx,3> rho1()const{
        const Cmplx I(Real(0),Real(1));
        return {Cmplx(3.0)*s-h,Cmplx(2.0)*s,
                Cmplx(1.0)-h+s-I*(th[1]-th[2])};
    }
};

static Cmplx falling(Cmplx z,int j){
    Cmplx r(1.0); for(int k=0;k<j;++k)r=r*(z-Cmplx((double)k)); return r;
}

/* General Frobenius recurrence.  dmin is the lowest k-j occurring in
 * P_j(t)=sum_k P[j][k]t^k.  At a regular singular point, the coefficient of
 * a_m at the lowest power is the indicial polynomial evaluated at rho+m. */
static Poly frobeniusAt(const J3ODE& ode,const Cmplx& center,const Cmplx& rho,
                        int N,const Real& tiny){
    std::array<Poly,4> Q;
    int dmin=100;
    for(int j=0;j<=3;++j){
        Q[j]=shiftPoly(ode.P[j],center);
        for(int k=0;k<(int)Q[j].size();++k)
            if(cabs(Q[j][k])>tiny)dmin=std::min(dmin,k-j);
    }
    if(dmin==100)throw std::runtime_error("J3 Frobenius: zero differential operator");
    auto indicial=[&](const Cmplx& z){
        Cmplx v(0.0);
        for(int j=0;j<=3;++j){
            int k=j+dmin;
            if(k>=0)v+=pc(Q[j],k)*falling(z,j);
        }
        return v;
    };
    if(cabs(indicial(rho))>mp::sqrt(tiny))
        throw std::runtime_error("J3 Frobenius: supplied exponent fails the indicial equation");
    Poly a(N+1); a[0]=Cmplx(1.0);
    for(int m=1;m<=N;++m){
        Cmplx num(0.0);
        for(int j=0;j<=3;++j)for(int k=0;k<(int)Q[j].size();++k){
            int n=m+dmin-k+j;
            if(n>=0&&n<m)num+=pc(Q[j],k)*falling(Cmplx(Real(n),Real(0))+rho,j)*a[n];
        }
        Cmplx den=indicial(Cmplx(Real(m),Real(0))+rho);
        if(cabs(den)<mp::sqrt(tiny))
            throw std::runtime_error("J3 Frobenius: logarithmic/resonant basis is not implemented");
        a[m]=-num/den;
    }
    return a;
}

struct State { Cmplx f,fp,fpp; };
static State seriesEval(const Poly& a,const Cmplx& rho,const Cmplx& z){
    Cmplx s0(0.0),s1(0.0),s2(0.0);
    for(int k=(int)a.size()-1;k>=0;--k){
        Cmplx q=Cmplx(Real(k),Real(0))+rho;
        s0=s0*z+a[k]; s1=s1*z+a[k]*q; s2=s2*z+a[k]*q*(q-Cmplx(1.0));
    }
    Cmplx zr=cpow(z,rho);
    return {zr*s0,zr*s1/z,zr*s2/(z*z)};
}

static std::array<Poly,3> taylorBasisAt(const J3ODE& ode,const Cmplx& x0,int N){
    std::array<Poly,4> Q;
    for(int j=0;j<=3;++j)Q[j]=shiftPoly(ode.P[j],x0);
    if(cabs(pc(Q[3],0))==0)throw std::runtime_error("J3 Taylor: center is singular");
    std::array<Poly,3> out;
    for(int which=0;which<3;++which){
        Poly a(N+1); a[which]=Cmplx(1.0);
        for(int m=0;m+3<=N;++m){
            Cmplx num(0.0);
            for(int j=0;j<=3;++j)for(int k=0;k<(int)Q[j].size();++k){
                int n=m-k+j;
                if(n>=0&&n<=m+2)num+=pc(Q[j],k)*falling(Cmplx(Real(n),Real(0)),j)*a[n];
            }
            Cmplx den=pc(Q[3],0)*Cmplx(Real(m+3)*Real(m+2)*Real(m+1),Real(0));
            a[m+3]=-num/den;
        }
        out[which]=std::move(a);
    }
    return out;
}

static Real distToSingular(const Cmplx& x){
    Real d0=cabs(x),d1=cabs(x-Cmplx(1.0)); return d0<d1?d0:d1;
}
static std::array<State,3> transport(const J3ODE& ode,std::array<State,3> st,
                                     Cmplx from,const Cmplx& to,int N){
    Real total=cabs(to-from),stop=total*mp::pow(Real(10),-30);
    if(total==0)return st;
    for(int guard=0;guard<1000&&cabs(to-from)>stop;++guard){
        Real rem=cabs(to-from),step=distToSingular(from)*Real("0.35");
        if(rem<step)step=rem;
        if(step==0)throw std::runtime_error("J3 transport: path reached a singular point");
        Cmplx next=from+(to-from)/Cmplx(rem,Real(0))*Cmplx(step,Real(0));
        auto T=taylorBasisAt(ode,from,N);
        Cmplx dz=next-from;
        std::array<State,3> tv={seriesEval(T[0],Cmplx(0.0),dz),
                                seriesEval(T[1],Cmplx(0.0),dz),
                                seriesEval(T[2],Cmplx(0.0),dz)};
        for(auto& q:st){
            Cmplx a=q.f,b=q.fp,c=q.fpp/Cmplx(2.0);
            q={a*tv[0].f+b*tv[1].f+c*tv[2].f,
               a*tv[0].fp+b*tv[1].fp+c*tv[2].fp,
               a*tv[0].fpp+b*tv[1].fpp+c*tv[2].fpp};
        }
        from=next;
    }
    if(cabs(to-from)>stop)throw std::runtime_error("J3 transport: chart-step guard exhausted");
    return st;
}

static std::array<State,3> transportVia(const J3ODE& ode,std::array<State,3> st,
                                        const Cmplx& from,const Cmplx& to,int N){
    Cmplx seg=to-from; Real len=cabs(seg); if(len==0)return st;
    Cmplx dir=seg/Cmplx(len,Real(0));
    std::array<Cmplx,2> sing={Cmplx(0.0),Cmplx(1.0)};
    for(const Cmplx& q:sing){
        Cmplx rel=q-from;
        Real u=rel.re*dir.re+rel.im*dir.im;
        if(u<=len*Real("0.03")||u>=len*Real("0.97"))continue;
        Cmplx foot=from+Cmplx(u,Real(0))*dir;
        if(cabs(q-foot)<Real("0.12")){
            Cmplx perp(-dir.im,dir.re);
            Real side=(q-foot).re*perp.re+(q-foot).im*perp.im;
            Cmplx off=(side>0?Cmplx(Real("-0.16"),Real(0)):Cmplx(Real("0.16"),Real(0)))*perp;
            auto mid=transport(ode,st,from,foot+off,N);
            return transport(ode,mid,foot+off,to,N);
        }
    }
    return transport(ode,st,from,to,N);
}

using Mat3=std::array<std::array<Cmplx,3>,3>;
static std::array<Cmplx,3> solve3(Mat3 A,std::array<Cmplx,3> b,const Real& tiny){
    for(int k=0;k<3;++k){
        int p=k; for(int i=k+1;i<3;++i)if(cabs(A[i][k])>cabs(A[p][k]))p=i;
        if(cabs(A[p][k])<tiny)throw std::runtime_error("J3 linear solve: singular matrix");
        if(p!=k){std::swap(A[p],A[k]);std::swap(b[p],b[k]);}
        for(int i=k+1;i<3;++i){
            Cmplx q=A[i][k]/A[k][k];
            for(int j=k;j<3;++j)A[i][j]=A[i][j]-q*A[k][j];
            b[i]=b[i]-q*b[k];
        }
    }
    std::array<Cmplx,3>x;
    for(int i=2;i>=0;--i){Cmplx q=b[i];for(int j=i+1;j<3;++j)q=q-A[i][j]*x[j];x[i]=q/A[i][i];}
    return x;
}

struct System {
    J3ODE ode;
    std::array<Cmplx,3> r0,r1;
    std::array<Poly,3> f0,f1;
    Mat3 X; // f0_i = sum_k X[i][k] f1_k
    int N=0; Real tiny;

    void build(const Cmplx& h,const Cmplx& s,const std::array<Cmplx,3>& th,
               const Cmplx& a0,int n,const Real& eps){
        N=n;tiny=eps;ode.build(h,s,th,a0);r0=ode.rho0();r1=ode.rho1();
        for(int i=0;i<3;++i){
            f0[i]=frobeniusAt(ode,Cmplx(0.0),r0[i],N,tiny);
            f1[i]=frobeniusAt(ode,Cmplx(1.0),r1[i],N,tiny);
        }
        Cmplx xm(Real("0.5"),Real(0)),tm(Real("-0.5"),Real(0));
        Mat3 W;
        for(int k=0;k<3;++k){State q=seriesEval(f1[k],r1[k],tm);W[0][k]=q.f;W[1][k]=q.fp;W[2][k]=q.fpp;}
        for(int i=0;i<3;++i){
            State q=seriesEval(f0[i],r0[i],xm);
            auto c=solve3(W,{q.f,q.fp,q.fpp},tiny);
            for(int k=0;k<3;++k)X[i][k]=c[k];
        }
    }

    std::array<State,3> values(const Cmplx& x)const{
        if(cabs(x)<tiny||cabs(x-Cmplx(1.0))<tiny)
            throw std::runtime_error("J3 evaluation: x=0 and x=1 require a limiting prescription");
        if(cabs(x)<Real("0.65")){
            std::array<State,3> q;for(int i=0;i<3;++i)q[i]=seriesEval(f0[i],r0[i],x);return q;
        }
        Cmplx base(Real("0.25"),Real(0));
        std::array<State,3> q;for(int i=0;i<3;++i)q[i]=seriesEval(f0[i],r0[i],base);
        return transportVia(ode,q,base,x,N);
    }
};

struct Pairing {
    std::array<Cmplx,3> c;
    std::array<Cmplx,6> residual,relative;
};

static Pairing pairingAtOne(const System& hol,const System& hat,const Real& tiny){
    struct Row { Cmplx a0,a1,a2; };
    std::array<Row,6> rows; int n=0;
    for(int p=0;p<3;++p)for(int q=0;q<3;++q)if(p!=q){
        rows[n++]={hol.X[0][p]*conj(hat.X[0][q]),hol.X[1][p]*conj(hat.X[1][q]),
                   hol.X[2][p]*conj(hat.X[2][q])};
    }
    Cmplx H11(0.0),H12(0.0),H22(0.0),b1(0.0),b2(0.0);
    for(const auto& r:rows){
        H11+=conj(r.a1)*r.a1;H12+=conj(r.a1)*r.a2;H22+=conj(r.a2)*r.a2;
        b1+=-conj(r.a1)*r.a0;b2+=-conj(r.a2)*r.a0;
    }
    Cmplx det=H11*H22-H12*conj(H12);
    if(cabs(det)<tiny)throw std::runtime_error("J3 pairing: rank-deficient least-squares problem");
    Cmplx c1=(b1*H22-H12*b2)/det;
    Cmplx c2=(H11*b2-conj(H12)*b1)/det;
    Pairing out;out.c={Cmplx(1.0),c1,c2};
    for(int k=0;k<6;++k){
        const Row& r=rows[k];
        out.residual[k]=r.a0+c1*r.a1+c2*r.a2;
        Real scale=cabs(r.a0)+cabs(c1*r.a1)+cabs(c2*r.a2)+tiny;
        out.relative[k]=out.residual[k]/Cmplx(scale,Real(0));
    }
    return out;
}

struct Solver {
    System hol,hat; Pairing pairing;
    Cmplx h,hDot,s;
    void build(const Cmplx& h,const Cmplx& hDot,const Cmplx& s,
               const std::array<Cmplx,3>& th,const Cmplx& a0,const Cmplx& a0Dot,
               int N,const Real& tiny){
        this->h=h;this->hDot=hDot;this->s=s;
        std::array<Cmplx,3> thHat;
        for(int i=0;i<3;++i)thHat[i]=-conj(th[i]);
        hol.build(h,s,th,a0,N,tiny);
        hat.build(hDot,s,thHat,-conj(a0Dot),N,tiny);
        pairing=pairingAtOne(hol,hat,tiny);
    }
    Cmplx H(const Cmplx& x)const{
        auto f=hol.values(x),g=hat.values(x);Cmplx z(0.0);
        for(int i=0;i<3;++i)z+=pairing.c[i]*f[i].f*conj(g[i].f);
        return z;
    }
    Cmplx G(const Cmplx& x)const{
        Cmplx one(1.0),three(3.0),xd=conj(x);
        Cmplx r=x/((one-x)*(one-x));
        Cmplx rd=xd/((one-xd)*(one-xd));
        return cpow(r,s-h/three)*cpow(rd,s-hDot/three)*H(x);
    }
    std::vector<Real> residualVector()const{
        std::vector<Real> r;for(const auto& z:pairing.relative){r.push_back(z.re);r.push_back(z.im);}return r;
    }
};

/* ---------------- reduced J=3 norm quadrature -------------------------------

   The analytic reduction in SoVMainNikolay.tex leaves

     Ired = integral_C d^2x [x(1-x)]^(-2/3)
                         G_h(x) G_(1-h),can(x).

   Both G's solve the ordinary spin-s equation; the second one has the global
   shadow weights (1-h,1-hDot), the same cubic charges, and C00=1.  The finite
   punctures are treated sector by sector, so the fractional powers are built
   into Gauss-Jacobi rules rather than sampled by a generic cubature.          */

static Cmplx seriesEvalF(const Poly& a,const Cmplx& rho,const Cmplx& z){
    Cmplx value(0.0);
    for(int k=(int)a.size()-1;k>=0;--k)value=value*z+a[k];
    return cpow(z,rho)*value;
}

struct BasisChart3 {
    Cmplx center;
    Real radius;
    std::array<Poly,3> coefficient;
    Mat3 connection;
};

static Real chartRatio3(const BasisChart3& chart,const Cmplx& x){
    return cabs(x-chart.center)/chart.radius;
}

static std::array<Cmplx,3> valuesFromChart3(const BasisChart3& chart,
                                            const Cmplx& x){
    const Cmplx dz=x-chart.center,zero(0.0);
    std::array<Cmplx,3> local,out;
    for(int k=0;k<3;++k)local[k]=seriesEvalF(chart.coefficient[k],zero,dz);
    for(int i=0;i<3;++i){
        out[i]=Cmplx(0.0);
        for(int k=0;k<3;++k)out[i]+=chart.connection[i][k]*local[k];
    }
    return out;
}

struct PairRuntime3 {
    Solver solver;
    std::vector<BasisChart3> holCharts,hatCharts;

    void build(const Cmplx& h,const Cmplx& hDot,const Cmplx& s,
               const std::array<Cmplx,3>& theta,const Cmplx& a0,
               const Cmplx& a0Dot,int N,const Real& tiny){
        solver.build(h,hDot,s,theta,a0,a0Dot,N,tiny);
        holCharts.clear();hatCharts.clear();
        addChart(Cmplx(Real("0.25"),Real(0)));
    }

    static Real coverRatio(){return Real("0.58");}

    int findChart(const std::vector<BasisChart3>& charts,const Cmplx& x,
                  int hint)const{
        if(hint>=0&&hint<(int)charts.size()&&chartRatio3(charts[hint],x)<=coverRatio())
            return hint;
        int best=-1;Real ratio;
        for(int k=0;k<(int)charts.size();++k){
            const Real q=chartRatio3(charts[k],x);
            if(best<0||q<ratio){best=k;ratio=q;}
        }
        return best>=0&&ratio<=coverRatio()?best:-1;
    }

    static BasisChart3 makeChart(const System& system,const Cmplx& x,
                                 const std::array<State,3>& state){
        BasisChart3 chart;chart.center=x;chart.radius=distToSingular(x);
        chart.coefficient=taylorBasisAt(system.ode,x,system.N);
        for(int i=0;i<3;++i){
            chart.connection[i][0]=state[i].f;
            chart.connection[i][1]=state[i].fp;
            chart.connection[i][2]=state[i].fpp/Cmplx(2.0);
        }
        return chart;
    }

    void addChart(const Cmplx& x){
        if(cabs(x)<solver.hol.tiny||cabs(x-Cmplx(1.0))<solver.hol.tiny)
            throw std::runtime_error("wavefun_j3_solver: attempted to centre a norm chart at a puncture");
        const auto f=solver.hol.values(x),g=solver.hat.values(x);
        holCharts.push_back(makeChart(solver.hol,x,f));
        hatCharts.push_back(makeChart(solver.hat,x,g));
    }

    void ensureCover(const Cmplx& x,int& hint){
        int k=findChart(holCharts,x,hint);
        if(k<0){
            if(holCharts.size()>5000)
                throw std::runtime_error("wavefun_j3_solver: J3 norm chart-cover guard exhausted");
            addChart(x);k=(int)holCharts.size()-1;
        }
        hint=k;
    }

    void basisValues(const Cmplx& x,std::array<Cmplx,3>& f,
                     std::array<Cmplx,3>& g,int& hint)const{
        int k=findChart(holCharts,x,hint);
        if(k<0){
            const auto fs=solver.hol.values(x),gs=solver.hat.values(x);
            for(int i=0;i<3;++i){f[i]=fs[i].f;g[i]=gs[i].f;}
            return;
        }
        hint=k;f=valuesFromChart3(holCharts[k],x);g=valuesFromChart3(hatCharts[k],x);
    }

    Cmplx globalG(const Cmplx& x,int& hint)const{
        std::array<Cmplx,3> f,g;basisValues(x,f,g,hint);
        Cmplx H(0.0);
        for(int i=0;i<3;++i)H+=solver.pairing.c[i]*f[i]*conj(g[i]);
        const Cmplx one(1.0),three(3.0),xd=conj(x);
        const Cmplx r=x/((one-x)*(one-x));
        const Cmplx rd=xd/((one-xd)*(one-xd));
        return cpow(r,solver.s-holWeight()/three)*
               cpow(rd,solver.s-hatWeight()/three)*H;
    }

    Cmplx holWeight()const{return solver.h;}
    Cmplx hatWeight()const{return solver.hDot;}

    Cmplx localG(const Cmplx& x,int point,int sector)const{
        const Cmplx one(1.0),three(3.0),zero(0.0);
        const Cmplx z=point==0?x:x-one;
        const Poly& af=point==0?solver.hol.f0[sector]:solver.hol.f1[sector];
        const Poly& ag=point==0?solver.hat.f0[sector]:solver.hat.f1[sector];
        const Cmplx rf=point==0?solver.hol.r0[sector]:solver.hol.r1[sector];
        const Cmplx rg=point==0?solver.hat.r0[sector]:solver.hat.r1[sector];
        Cmplx coefficient;
        if(point==0)coefficient=solver.pairing.c[sector];
        else{
            coefficient=Cmplx(0.0);
            for(int i=0;i<3;++i)
                coefficient+=solver.pairing.c[i]*solver.hol.X[i][sector]*
                             conj(solver.hat.X[i][sector]);
        }
        const Cmplx H=coefficient*seriesEvalF(af,rf,z)*conj(seriesEvalF(ag,rg,z));
        const Cmplx xd=conj(x),r=x/((one-x)*(one-x)),rd=xd/((one-xd)*(one-xd));
        return cpow(r,solver.s-solver.h/three)*
               cpow(rd,solver.s-solver.hDot/three)*H;
    }

    Real radialPower(int point,int sector)const{
        const Cmplx three(3.0);
        Cmplx ah=solver.s-solver.h/three;
        Cmplx ad=solver.s-solver.hDot/three;
        if(point==0){ah+=solver.hol.r0[sector];ad+=solver.hat.r0[sector];}
        else{
            ah=-Cmplx(2.0)*(solver.s-solver.h/three)+solver.hol.r1[sector];
            ad=-Cmplx(2.0)*(solver.s-solver.hDot/three)+solver.hat.r1[sector];
        }
        return ah.re+ad.re;
    }
};

enum class J3NormTaskKind { Full, LocalPair };
struct J3NormTask {
    std::vector<normquad::PolarNode<Real>> nodes;
    J3NormTaskKind kind=J3NormTaskKind::Full;
    int point=-1,ordinarySector=-1,shadowSector=-1;
    bool cyclicTail=false;
};
struct J3PolarRectangle {Real r0,r1,t0,t1;};

static std::array<std::array<Real,2>,4> j3Corners(const J3PolarRectangle& b){
    return {{{b.r0,b.t0},{b.r1,b.t0},{b.r1,b.t1},{b.r0,b.t1}}};
}
static Cmplx j3Cart(const Real& r,const Real& t){return {r*mp::cos(t),r*mp::sin(t)};}
static Real j3Diameter(const J3PolarRectangle& b){
    Real d1=cabs(j3Cart(b.r1,b.t1)-j3Cart(b.r0,b.t0));
    Real d2=cabs(j3Cart(b.r1,b.t0)-j3Cart(b.r0,b.t1));
    Real d3=Real(2)*b.r1*mp::sin((b.t1-b.t0)/Real(2));
    return std::max(d1,std::max(d2,d3));
}
static std::vector<J3PolarRectangle> j3Split(const J3PolarRectangle& b){
    Real r=(b.r0+b.r1)/Real(2),t=(b.t0+b.t1)/Real(2);
    return {{b.r0,r,b.t0,t},{r,b.r1,b.t0,t},{r,b.r1,t,b.t1},{b.r0,r,t,b.t1}};
}
static std::vector<J3PolarRectangle> j3Isolate(const J3PolarRectangle& b,
                                                const std::array<Real,2>& s,
                                                const Real& fraction){
    Real r,t;
    if(mp::abs(s[0]-b.r0)<mp::abs(s[0]-b.r1))r=b.r0+fraction*(b.r1-b.r0);
    else r=b.r1-fraction*(b.r1-b.r0);
    if(mp::abs(s[1]-b.t0)<mp::abs(s[1]-b.t1))t=b.t0+fraction*(b.t1-b.t0);
    else t=b.t1-fraction*(b.t1-b.t0);
    std::vector<Real> rs{b.r0,r,b.r1},ts{b.t0,t,b.t1};
    std::sort(rs.begin(),rs.end());std::sort(ts.begin(),ts.end());
    return {{rs[0],rs[1],ts[0],ts[1]},{rs[1],rs[2],ts[0],ts[1]},
            {rs[1],rs[2],ts[1],ts[2]},{rs[0],rs[1],ts[1],ts[2]}};
}

struct J3NormRunResult {Cmplx canonical;std::size_t pointCount=0;};

static Real j3CyclicityResidual(const PairRuntime3& runtime,const Real& tiny){
    const Cmplx one(1.0),x(Real("1.37"),Real("0.41"));
    const Cmplx y=one-one/x;
    const Cmplx gx=runtime.solver.G(x),gy=runtime.solver.G(y);
    return cabs(gx-gy)/(cabs(gx)+cabs(gy)+tiny);
}

class J3NormIntegrator {
    PairRuntime3& ordinary_;
    PairRuntime3& globalShadow_;
    int singularOrder_;
    Real patchFraction_,tiny_;
    normquad::Rule1D<Real> singularLegendre_,bulkLegendre_;
    std::map<std::string,normquad::Rule1D<Real>> jacobiCache_;
    std::vector<J3NormTask> tasks_;
    static constexpr int maxDepth_=48;

    const normquad::Rule1D<Real>& jacobi(int order,const Real& power){
        std::string key=std::to_string(order)+"|"+power.str(25,std::ios_base::scientific);
        auto it=jacobiCache_.find(key);if(it!=jacobiCache_.end())return it->second;
        auto rule=normquad::gaussJacobi01<Real>(order,power+Real(1),Real(0));
        return jacobiCache_.emplace(key,std::move(rule)).first->second;
    }

    Real pairPower(int point,int a,int b)const{
        return ordinary_.radialPower(point,a)+globalShadow_.radialPower(point,b)-Real(4)/Real(3);
    }

    void addOriginTasks(const Real& radius,const Real& t0,const Real& t1){
        const auto angular=normquad::mapRule(singularLegendre_,t0,t1);
        for(int a=0;a<3;++a)for(int b=0;b<3;++b){
            const Real power=pairPower(0,a,b);
            if(power<=Real(-2))throw std::runtime_error("wavefun_j3_solver: non-integrable J3 norm exponent at x=0");
            const auto& radial=jacobi(singularOrder_,power);
            J3NormTask task;task.kind=J3NormTaskKind::LocalPair;
            task.point=0;task.ordinarySector=a;task.shadowSector=b;
            for(std::size_t i=0;i<radial.nodes.size();++i){
                const Real u=radial.nodes[i],r=radius*u;
                for(std::size_t j=0;j<angular.nodes.size();++j)
                    task.nodes.push_back({r,angular.nodes[j],
                        radial.weights[i]*angular.weights[j]*radius*radius*
                        mp::pow(u,-power),u});
            }
            tasks_.push_back(std::move(task));
        }
    }

    /* For a cyclic U=1 state, sigma(x)=1-1/x gives G(x)=G(sigma(x)).
       With y=1/x, the measure times [x(1-x)]^(-2/3) becomes exactly
       d^2y [y(1-y)]^(-2/3).  The whole infinite tail is therefore another
       finite Frobenius patch, now using the x=1 sectors at x=1-y.           */
    void addCyclicTailTasks(const Real& radius,const Real& t0,const Real& t1){
        const auto angular=normquad::mapRule(singularLegendre_,t0,t1);
        for(int a=0;a<3;++a)for(int b=0;b<3;++b){
            const Real power=pairPower(1,a,b);
            if(power<=Real(-2))throw std::runtime_error("wavefun_j3_solver: non-integrable cyclic J3 norm tail");
            const auto& radial=jacobi(singularOrder_,power);
            J3NormTask task;task.kind=J3NormTaskKind::LocalPair;task.cyclicTail=true;
            task.point=1;task.ordinarySector=a;task.shadowSector=b;
            for(std::size_t i=0;i<radial.nodes.size();++i){
                const Real u=radial.nodes[i],r=radius*u;
                for(std::size_t j=0;j<angular.nodes.size();++j)
                    task.nodes.push_back({r,angular.nodes[j],
                        radial.weights[i]*angular.weights[j]*radius*radius*
                        mp::pow(u,-power),u});
            }
            tasks_.push_back(std::move(task));
        }
    }

    void addOneDuffy(const std::array<Real,2>& s,const std::array<Real,2>& a,
                     const std::array<Real,2>& b,int ka,int kb){
        const Real power=pairPower(1,ka,kb);
        if(power<=Real(-2))throw std::runtime_error("wavefun_j3_solver: non-integrable J3 norm exponent at x=1");
        J3NormTask task;task.kind=J3NormTaskKind::LocalPair;
        task.point=1;task.ordinarySector=ka;task.shadowSector=kb;
        task.nodes=normquad::duffyTriangle(s,a,b,power,jacobi(singularOrder_,power),singularLegendre_);
        tasks_.push_back(std::move(task));
    }

    void addOnePatch(const J3PolarRectangle& box,const std::array<Real,2>& s){
        const auto c=j3Corners(box);int k=0;Real best=-1;
        for(int i=0;i<4;++i){Real dr=c[i][0]-s[0],dt=c[i][1]-s[1],d=dr*dr+dt*dt;
            if(best<0||d<best){best=d;k=i;}}
        for(int a=0;a<3;++a)for(int b=0;b<3;++b){
            addOneDuffy(s,c[(k+1)%4],c[(k+2)%4],a,b);
            addOneDuffy(s,c[(k+2)%4],c[(k+3)%4],a,b);
        }
    }

    static J3NormTask regularTask(const J3PolarRectangle& b,
                                  const normquad::Rule1D<Real>& rule){
        J3NormTask task;auto rr=normquad::mapRule(rule,b.r0,b.r1);
        auto tt=normquad::mapRule(rule,b.t0,b.t1);
        for(std::size_t i=0;i<rr.nodes.size();++i)for(std::size_t j=0;j<tt.nodes.size();++j)
            task.nodes.push_back({rr.nodes[i],tt.nodes[j],rr.weights[i]*tt.weights[j]*rr.nodes[i],Real(0)});
        return task;
    }

    void addRectangle(const J3PolarRectangle& box,int depth=0){
        const Real twoPi=Real(2)*mp::acos(Real(-1));
        std::vector<std::array<Real,2>> hits;
        for(const auto& s:std::vector<std::array<Real,2>>{{Real(1),Real(0)},{Real(1),twoPi}}){
            for(const auto& c:j3Corners(box)){
                Real dr=c[0]-s[0],dt=c[1]-s[1];
                if(mp::sqrt(dr*dr+dt*dt)<tiny_){hits.push_back(s);break;}
            }
        }
        if(hits.size()>1){
            if(depth>=maxDepth_)throw std::runtime_error("wavefun_j3_solver: confluent J3 norm panel");
            for(const auto& q:j3Split(box))addRectangle(q,depth+1);return;
        }
        if(hits.size()==1){
            if(j3Diameter(box)<=Real("0.35")||depth>=maxDepth_){addOnePatch(box,hits[0]);return;}
            for(const auto& q:j3Isolate(box,hits[0],patchFraction_))addRectangle(q,depth+1);return;
        }
        if(depth<maxDepth_){
            Real dmin=-1;
            for(const auto& s:std::vector<std::array<Real,2>>{{Real(1),Real(0)},{Real(1),twoPi}}){
                Real rr=s[0]<box.r0?box.r0:(s[0]>box.r1?box.r1:s[0]);
                Real tt=s[1]<box.t0?box.t0:(s[1]>box.t1?box.t1:s[1]);
                Real d=cabs(j3Cart(rr,tt)-j3Cart(s[0],s[1]));
                if(dmin<0||d<dmin)dmin=d;
            }
            if(dmin>=0&&j3Diameter(box)>Real("1.2")*dmin){
                for(const auto& q:j3Split(box))addRectangle(q,depth+1);return;
            }
        }
        tasks_.push_back(regularTask(box,bulkLegendre_));
    }

    Cmplx taskValue(const J3NormTask& task)const{
        Cmplx sum(0.0),one(1.0);int hintA=-1,hintS=-1;
        for(const auto& node:task.nodes){
            Cmplx coordinate(node.radius*mp::cos(node.angle),node.radius*mp::sin(node.angle));
            const Cmplx x=task.cyclicTail?one-coordinate:coordinate;
            Cmplx ga,gs;
            if(task.kind==J3NormTaskKind::Full){
                ga=ordinary_.globalG(x,hintA);gs=globalShadow_.globalG(x,hintS);
            }else{
                ga=ordinary_.localG(x,task.point,task.ordinarySector);
                gs=globalShadow_.localG(x,task.point,task.shadowSector);
            }
            const Cmplx measureCoordinate=task.cyclicTail?coordinate:x;
            const Real modulus=cabs(measureCoordinate*(one-measureCoordinate));
            const Real explicitWeight=mp::pow(modulus,-Real(4)/Real(3));
            sum+=Cmplx(node.weight*explicitWeight,Real(0))*ga*gs;
        }
        return sum;
    }

    void warmCover(){
        int hintA=-1,hintS=-1;
        for(const auto& task:tasks_)if(task.kind==J3NormTaskKind::Full)
            for(const auto& node:task.nodes){
                Cmplx x(node.radius*mp::cos(node.angle),node.radius*mp::sin(node.angle));
                ordinary_.ensureCover(x,hintA);globalShadow_.ensureCover(x,hintS);
            }
    }

public:
    J3NormIntegrator(PairRuntime3& ordinary,PairRuntime3& globalShadow,
                     int singularOrder,int bulkOrder,const Real& patchFraction,
                     const Real& tiny)
        :ordinary_(ordinary),globalShadow_(globalShadow),singularOrder_(singularOrder),
         patchFraction_(patchFraction),tiny_(tiny),
         singularLegendre_(normquad::gaussLegendre01<Real>(singularOrder)),
         bulkLegendre_(normquad::gaussLegendre01<Real>(bulkOrder)){}

    J3NormRunResult run(){
        tasks_.clear();const Real pi=mp::acos(Real(-1)),twoPi=Real(2)*pi;
        const Real originRadius=patchFraction_,outer=Real(2);
        std::vector<Real> angle{Real(0),pi/Real(2),pi,Real(3)*pi/Real(2),twoPi};
        for(std::size_t j=0;j+1<angle.size();++j)addOriginTasks(originRadius,angle[j],angle[j+1]);
        std::vector<Real> radial{originRadius,Real(1),outer};
        for(std::size_t i=0;i+1<radial.size();++i)for(std::size_t j=0;j+1<angle.size();++j)
            addRectangle({radial[i],radial[i+1],angle[j],angle[j+1]});
        for(std::size_t j=0;j+1<angle.size();++j)
            addCyclicTailTasks(Real(1)/outer,angle[j],angle[j+1]);
        warmCover();
        J3NormRunResult out;for(const auto& t:tasks_)out.pointCount+=t.nodes.size();
        std::vector<Cmplx> partial(tasks_.size());unsigned nt=std::thread::hardware_concurrency();
        if(nt==0)nt=1;if(nt>8)nt=8;
        if(const char* env=std::getenv("WAVEFUN_THREADS")){long q=std::atol(env);if(q>=1&&q<=64)nt=(unsigned)q;}
        if(nt<=1||tasks_.size()<2){for(std::size_t i=0;i<tasks_.size();++i)partial[i]=taskValue(tasks_[i]);}
        else{
            std::atomic<std::size_t> next{0};auto worker=[&](){
                if(gDefaultPrecision>0)mp::mpfr_float::default_precision(gDefaultPrecision);
                for(;;){std::size_t i=next.fetch_add(1);if(i>=tasks_.size())break;partial[i]=taskValue(tasks_[i]);}
            };
            std::vector<std::thread> pool;for(unsigned k=0;k<nt;++k)pool.emplace_back(worker);
            for(auto& t:pool)t.join();
        }
        for(const auto& z:partial)out.canonical+=z;return out;
    }
};

static Real vecNorm(const std::vector<Real>& v){Real q(0);for(const auto& x:v)q+=x*x;return mp::sqrt(q);}
static bool solveReal(std::vector<std::vector<Real>> A,std::vector<Real>b,std::vector<Real>&x){
    int n=(int)b.size();
    for(int k=0;k<n;++k){
        int p=k;for(int i=k+1;i<n;++i)if(mp::abs(A[i][k])>mp::abs(A[p][k]))p=i;
        if(A[p][k]==0)return false;if(p!=k){std::swap(A[p],A[k]);std::swap(b[p],b[k]);}
        for(int i=k+1;i<n;++i){Real q=A[i][k]/A[k][k];for(int j=k;j<n;++j)A[i][j]-=q*A[k][j];b[i]-=q*b[k];}
    }
    x.assign(n,Real(0));for(int i=n-1;i>=0;--i){Real q=b[i];for(int j=i+1;j<n;++j)q-=A[i][j]*x[j];x[i]=q/A[i][i];}return true;
}

int main(){
    std::ios_base::sync_with_stdio(false);
    try{
        int Ndig,J,N,nshift,mode;
        if(!(std::cin>>Ndig>>J>>N>>nshift>>mode))return 1;
        (void)nshift;
        if(Ndig<10||N<6)throw std::runtime_error("wavefun_j3_solver: require Ndig>=10 and maxN>=6");
        unsigned long bits=(unsigned long)(Ndig*3.3219280948874)+64;
        mp::mpfr_float::default_precision(bits);
        gDefaultPrecision=bits;
        Cmplx phi=readCmplx(std::cin),h=readCmplx(std::cin);
        std::array<Cmplx,3> th,sp;
        for(auto& z:th)z=readCmplx(std::cin);for(auto& z:sp)z=readCmplx(std::cin);
        int spinS;std::cin>>spinS;
        Real tiny=mp::pow(Real(10),-(Ndig>20?Ndig/2:10));
        if(J!=3)throw std::runtime_error("wavefun_j3_solver: J must equal 3");
        if(cabs(phi)>tiny)throw std::runtime_error("wavefun_j3_solver: only zero twist is implemented");
        if(cabs(sp[1]-sp[0])>tiny||cabs(sp[2]-sp[0])>tiny)
            throw std::runtime_error("wavefun_j3_solver: requires s1=s2=s3");
        Cmplx hDot=h+Cmplx(Real(spinS),Real(0));
        Solver S;
        if(mode==0){
            Cmplx a0=readCmplx(std::cin),a0Dot=readCmplx(std::cin);
            S.build(h,hDot,sp[0],th,a0,a0Dot,N,tiny);
            for(const System* sys:{&S.hol,&S.hat})for(int i=0;i<3;++i)for(int k=0;k<3;++k)
                writeCmplx(std::cout,sys->X[i][k],Ndig);
            for(const auto& z:S.pairing.c)writeCmplx(std::cout,z,Ndig);
            for(const auto& z:S.pairing.residual)writeCmplx(std::cout,z,Ndig);
            for(const auto& z:S.pairing.relative)writeCmplx(std::cout,z,Ndig);
        }else if(mode==1){
            Cmplx seed=readCmplx(std::cin),seedDot=readCmplx(std::cin);
            int maxIter;long tolExp,fdExp;std::cin>>maxIter>>tolExp>>fdExp;
            Real tol=mp::pow(Real(10),-tolExp),eps=mp::pow(Real(10),-(fdExp>0?fdExp:Ndig/2));
            std::vector<Real>x={seed.re,seed.im,seedDot.re,seedDot.im};
            auto eval=[&](const std::vector<Real>&v){
                S.build(h,hDot,sp[0],th,{v[0],v[1]},{v[2],v[3]},N,tiny);return S.residualVector();};
            auto F=eval(x);Real fn=vecNorm(F);int it=0;
            for(;it<maxIter&&fn>tol;++it){
                int m=(int)F.size(),nv=4;std::vector<std::vector<Real>>Jac(m,std::vector<Real>(nv));
                for(int k=0;k<nv;++k){auto xp=x;xp[k]+=eps;auto fp=eval(xp);for(int i=0;i<m;++i)Jac[i][k]=(fp[i]-F[i])/eps;}
                std::vector<std::vector<Real>>A(nv,std::vector<Real>(nv));std::vector<Real>b(nv);
                for(int i=0;i<nv;++i){for(int j=0;j<nv;++j)for(int q=0;q<m;++q)A[i][j]+=Jac[q][i]*Jac[q][j];for(int q=0;q<m;++q)b[i]-=Jac[q][i]*F[q];}
                std::vector<Real>dx;if(!solveReal(A,b,dx))break;
                Real lam(1),fnNew;std::vector<Real>xn,Fn;
                for(int tries=0;;++tries){xn=x;for(int k=0;k<nv;++k)xn[k]+=lam*dx[k];Fn=eval(xn);fnNew=vecNorm(Fn);if(fnNew<fn||tries>=7)break;lam/=2;}
                x=xn;F=Fn;fn=fnNew;
            }
            S.build(h,hDot,sp[0],th,{x[0],x[1]},{x[2],x[3]},N,tiny);
            std::cout<<it<<"\n";writeCmplx(std::cout,{x[0],x[1]},Ndig);writeCmplx(std::cout,{x[2],x[3]},Ndig);
            writeCmplx(std::cout,{vecNorm(S.residualVector()),Real(0)},Ndig);
            for(const auto& z:S.pairing.c)writeCmplx(std::cout,z,Ndig);
        }else if(mode==2||mode==3){
            Cmplx a0=readCmplx(std::cin),a0Dot=readCmplx(std::cin);int np;std::cin>>np;
            std::vector<Cmplx>pts(np);for(auto& z:pts)z=readCmplx(std::cin);
            S.build(h,hDot,sp[0],th,a0,a0Dot,N,tiny);
            for(const auto& x:pts){
                if(mode==2)writeCmplx(std::cout,S.G(x),Ndig);
                else{
                    auto f=S.hol.values(x),g=S.hat.values(x);
                    for(int d=0;d<3;++d)for(int i=0;i<3;++i)
                        writeCmplx(std::cout,d==0?f[i].f:(d==1?f[i].fp:f[i].fpp),Ndig);
                    for(int d=0;d<3;++d)for(int i=0;i<3;++i)
                        writeCmplx(std::cout,d==0?g[i].f:(d==1?g[i].fp:g[i].fpp),Ndig);
                }
            }
        }else if(mode==4){
            Cmplx a0=readCmplx(std::cin),a0Dot=readCmplx(std::cin);
            int singularOrder,bulkOrder;std::string patchText;
            std::cin>>singularOrder>>bulkOrder>>patchText;
            const Real patchFraction(patchText);
            if(singularOrder<2||bulkOrder<2||patchFraction<=0||patchFraction>=Real("0.5"))
                throw std::runtime_error("wavefun_j3_solver: invalid J3 norm quadrature parameters");
            if(spinS!=0||mp::abs(h.im)>tiny)
                throw std::runtime_error("wavefun_j3_solver: J3 reduced norm is currently implemented for scalar real h");
            const Cmplx quarter(Real(1)/Real(4),Real(0));
            if(cabs(sp[0]-quarter)>tiny)
                throw std::runtime_error("wavefun_j3_solver: J3 reduced norm is normalised only for s1=s2=s3=1/4");
            for(const auto& q:th)if(cabs(q)>tiny)
                throw std::runtime_error("wavefun_j3_solver: J3 reduced norm currently requires theta1=theta2=theta3=0");

            PairRuntime3 ordinary,globalShadow;
            ordinary.build(h,hDot,sp[0],th,a0,a0Dot,N,tiny);
            const Cmplx one(1.0);
            globalShadow.build(one-h,one-hDot,sp[0],th,a0,a0Dot,N,tiny);
            const Real cyclicResidual=j3CyclicityResidual(ordinary,tiny);
            const Real cyclicShadowResidual=j3CyclicityResidual(globalShadow,tiny);
            const Real cyclicTolerance=Real(10)*mp::sqrt(tiny);
            if(cyclicResidual>cyclicTolerance||cyclicShadowResidual>cyclicTolerance)
                throw std::runtime_error(
                    "wavefun_j3_solver: J3 reduced norm requires the cyclic U=1 branch");
            J3NormRunResult low,high;
            J3NormIntegrator lowIntegrator(ordinary,globalShadow,singularOrder,
                                           bulkOrder,patchFraction,tiny);
            J3NormIntegrator highIntegrator(ordinary,globalShadow,singularOrder+2,
                                            bulkOrder+2,patchFraction,tiny);
            low=lowIntegrator.run();high=highIntegrator.run();

            const Real pi=mp::acos(Real(-1)),hr=h.re;
            const Real gammaRatio=
                mp::tgamma(Real(3)/Real(4)-hr)*mp::tgamma(Real(7)/Real(4)-hr)*
                mp::tgamma(Real(2)*hr-Real(1))/
                (mp::tgamma(Real(2)-Real(2)*hr)*mp::tgamma(hr-Real(3)/Real(4))*
                 mp::tgamma(hr+Real(1)/Real(4)));
            const Cmplx r2=ordinary.solver.pairing.c[2];
            const Cmplx combined=-r2*Cmplx(gammaRatio/(Real(4)*pi*pi),Real(0));
            const Cmplx shapeLow=combined*low.canonical,shapeHigh=combined*high.canonical;
            const Cmplx logLow=Cmplx(Real(2)*pi,Real(0))*shapeLow;
            const Cmplx logHigh=Cmplx(Real(2)*pi,Real(0))*shapeHigh;
            const Real absoluteChange=cabs(logHigh-logLow);
            const Real relativeChange=cabs(logHigh)==0?absoluteChange:absoluteChange/cabs(logHigh);
            std::cout<<low.pointCount<<"\n"<<high.pointCount<<"\n";
            writeCmplx(std::cout,r2,Ndig);writeCmplx(std::cout,combined,Ndig);
            writeCmplx(std::cout,{cyclicResidual,Real(0)},Ndig);
            writeCmplx(std::cout,{cyclicShadowResidual,Real(0)},Ndig);
            writeCmplx(std::cout,low.canonical,Ndig);writeCmplx(std::cout,high.canonical,Ndig);
            writeCmplx(std::cout,shapeLow,Ndig);writeCmplx(std::cout,shapeHigh,Ndig);
            writeCmplx(std::cout,logLow,Ndig);writeCmplx(std::cout,logHigh,Ndig);
            writeCmplx(std::cout,{absoluteChange,Real(0)},Ndig);
            writeCmplx(std::cout,{relativeChange,Real(0)},Ndig);
        }else throw std::runtime_error("wavefun_j3_solver: unknown mode");
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
    return 0;
}
