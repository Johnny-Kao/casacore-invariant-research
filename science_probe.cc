#include <casacore/scimath/StatsFramework/ClassicalStatistics.h>
#include <casacore/scimath/Functionals/Interpolate1D.h>
#include <casacore/scimath/Functionals/ScalarSampledFunctional.h>
#include <casacore/scimath/Mathematics/InterpolateArray1D.h>
#include <casacore/scimath/Mathematics/VanVleck.h>
#include <casacore/casa/Arrays/Vector.h>
#include <omp.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace casacore;

int main(int argc,char** argv) {
  if(argc!=3) return 2;
  std::cout<<std::setprecision(17);
  std::ifstream spectra(argv[1]);
  if(!spectra) throw std::runtime_error("spectra unavailable");
  std::string name;
  size_t n;
  using A=InterpolateArray1D<double,double>;
  using S=Interpolate1D<double,double>;
  while(spectra>>name>>n) {
    Vector<double> x(n),y(n),q(3*(n-1));
    for(size_t i=0;i<n;++i) {x[i]=i; if(!(spectra>>y[i])) throw std::runtime_error("truncated spectrum");}
    for(size_t i=0;i<n-1;++i) for(size_t j=0;j<3;++j) q[3*i+j]=i+.25*(j+1);
    ScalarSampledFunctional<double> fx(x),fy(y);
    S s(fx,fy); s.setMethod(S::spline);
    Array<double> out, masked, linear;
    Array<bool> flags(y.shape(),true),outFlags;
    A::interpolate(out,q,x,y,A::spline);
    A::interpolate(masked,outFlags,q,x,y,flags,A::spline,true,false);
    A::interpolate(linear,q,x,y,A::linear);
    auto o=out.begin(),m=masked.begin(),l=linear.begin(); auto f=outFlags.begin();
    for(size_t i=0;i<q.size();++i,++o,++m,++l,++f)
      std::cout<<"spline,"<<name<<","<<q[i]<<","<<s(q[i])<<","<<*o<<","<<*m<<","<<*f<<","<<*l<<"\n";
  }
  for(int levels:{3,9}) {
    double threshold=levels==3?.61200318096:.26691110435;
    VanVleck::setEquiSpaced(threshold,threshold,0.,0.,levels);
    Vector<double> x,y;
    VanVleck::getTable(x,y);
    for(size_t i=0;i<x.size();++i) std::cout<<"vvnode,"<<levels<<","<<x[i]<<","<<y[i]<<"\n";
    for(size_t i=0;i+1<x.size();++i) for(double p:{.25,.5,.75}) {
      double q=x[i]+p*(x[i+1]-x[i]);
      std::cout<<"vv,"<<levels<<","<<q<<","<<VanVleck::r(q)<<"\n";
    }
  }
  std::ifstream weighted(argv[2]);
  if(!weighted) throw std::runtime_error("weights unavailable");
  using I=std::vector<double>::const_iterator;
  using M=std::vector<bool>::const_iterator;
  omp_set_dynamic(0);
  while(weighted>>name>>n) {
    std::vector<double> x(n),w(n); std::vector<bool> mask(n);
    for(size_t i=0;i<n;++i) {int valid; if(!(weighted>>x[i]>>w[i]>>valid)) throw std::runtime_error("truncated weights"); mask[i]=valid!=0;}
    for(int threads:{1,2,4}) {
      omp_set_num_threads(threads);
      ClassicalStatistics<double,I,M> s;
      s.setData(x.cbegin(),w.cbegin(),mask.cbegin(),n);
      auto a=s.getStatistics();
      std::cout<<"stats,"<<name<<","<<threads<<","<<n<<","<<a.npts<<","<<a.sumweights<<","<<a.mean<<","<<a.variance<<"\n";
    }
  }
}
