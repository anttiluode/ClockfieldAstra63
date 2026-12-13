// Direct finite-amplitude evolution in real space. No spectral decomposition.
// Computes deviations from an exact background, whose derivatives are analytic.
#include <cmath>
#include <complex>
#include <vector>
#include <iostream>
#include <iomanip>
#include <cstdlib>
using C=std::complex<double>;
using std::vector;
int main(int argc,char** argv){
 if(argc<7 || argc>12) return 2;
 // Optional launch polarity and speed-law ablation mask.
 // bit 1 freezes W at the background, bit 2 removes its kinetic derivative J.
 const int sign=argc>7?std::atoi(argv[7]):1, mask=argc>8?std::atoi(argv[8]):0;
 if(std::abs(sign)!=1 || mask<0 || mask>3) return 5;
 const double k=std::atof(argv[1]), eps=std::atof(argv[2]);
 const int K=std::atoi(argv[3]), dir=std::atoi(argv[4]), n=std::atoi(argv[5]), w=std::atoi(argv[6]);
 if(n<128 || n%32 || std::abs(w)!=1 || std::abs(dir)>1 || k<0 || eps<=0) return 3;
 const double pi=std::acos(-1.),L=1.2, dx=2*pi/n, sig=.16;
 const int M=3*n/32, len=n*(2*M+1);
 const double dy=L/M, step=.66/std::cosh(L)/std::hypot(1/dy,1.16/dx);
 const double stop=argc>9?std::atof(argv[9]):pi+.45;
 if(stop<=0) return 6;
 // Optional second paired launch at a positive integer step, in physical field units.
 const double delay=argc>10?std::atof(argv[10]):0;
 const double probe=argc>11?std::atof(argv[11]):0;
 const int nt=std::ceil(stop/step);
 const double dt=stop/nt;
 const int fire=std::lround(delay/dt);
 vector<C> bg(len),a(len),b(len),v(len);
 vector<double> coef(len);
 const C I(0,1);
 for(int j=0;j<=2*M;++j)for(int i=0;i<n;++i){
   const int p=j*n+i;
   double y=(j-M)*dy,x=(i<n/2?i:i-n)*dx;
   bg[p]=std::polar(std::exp(y),w*x);
   coef[p]=.25*std::exp(-2*y);
   if(j==0 || j==2*M)continue;
   double g=sign*eps*std::exp(-.5*(K*y*y+x*x/(sig*sig)));
   a[p]=(dir?1.:2.)*g*std::cos(K*x);
   v[p]=dir*g*(K*std::sin(K*x)+x/(sig*sig)*std::cos(K*x));
 }
 vector<C> kick;
 if(probe!=0){
   if(dir!=0 || fire<1 || fire>=nt) return 7;
   kick=a;
   for(auto &x:kick)x*=probe/(eps*sign);
 }
 // b is previous displacement. First iteration constructs the negative-time step.
 std::cout<<std::setprecision(16);
 for(int t=-1;t<=nt;++t){
   // Shift both adjacent time levels to leave backward velocity unchanged.
   if(probe!=0 && t==fire){
     for(int p=0;p<len;++p){a[p]+=kick[p]; b[p]+=kick[p];}
   }
   if(t>=0){
     C val=a[M*n+n/2]/eps;
     if(!std::isfinite(std::abs(val)))return 4;
     std::cout<<t*dt<<" "<<val.real()<<" "<<val.imag()<<"\n";
   }
   for(int j=1;j<2*M;++j)for(int i=0;i<n;++i){
     int l=j*n,p=l+i;
     C e=a[p],z=bg[p],u=z+e;
     C l1=a[l+(i+n-1)%n],r1=a[l+(i+1)%n];
     C l2=a[l+(i+n-2)%n],r2=a[l+(i+2)%n];
     C ex=(8.*(r1-l1)+l2-r2)/(12*dx), ey=(a[p+n]-a[p-n])/(2*dy);
     C lap=(16.*(r1+l1)-30.*e-l2-r2)/(12*dx*dx)+(a[p+n]+a[p-n]-2.*e)/(dy*dy);
     double s=std::norm(u), h=2*k/(1+k*s), sw=(mask&1)?std::norm(z):s, W=coef[p]*(1+sw)*(1+sw);
     C speed=t<0?v[p]:(e-b[p])/dt;
     C rhs=W*(lap-h*std::conj(u)*(ex*ex+ey*ey+2.*z*(ey+double(w)*I*ex)))
           +(h+((mask&2)?0.:2/(1+s)))*std::conj(u)*speed*speed;
     b[p]=t<0?e-dt*v[p]+.5*dt*dt*rhs:2.*e-b[p]+dt*dt*rhs;
   }
   if(t>=0)a.swap(b);
 }
}
