#include <casacore/scimath/StatsFramework/ClassicalStatistics.h>
#include <casacore/scimath/Functionals/Interpolate1D.h>
#include <casacore/scimath/Functionals/ScalarSampledFunctional.h>
#include <casacore/scimath/Mathematics/InterpolateArray1D.h>
#include <casacore/casa/Arrays/Vector.h>
#include <cmath>
#include <iostream>
#include <vector>
#include <omp.h>
using namespace casacore;
int main() {
  using Iter = std::vector<double>::const_iterator;
  using MaskIter = std::vector<bool>::const_iterator;
  std::vector<double> values(8000,1), weights(8000,1);
  for (size_t i=4000;i<8000;++i) { values[i]=3; weights[i]=3; }
  ClassicalStatistics<double,Iter,MaskIter> cs;
  cs.setData(values.cbegin(),weights.cbegin(),values.size());
  auto s=cs.getStatistics();
  bool stats = std::abs(s.mean-2.5)<1e-10 && std::abs(s.sumweights-16000)<1e-8;
  std::cout<<"threads="<<omp_get_max_threads()<<" weighted mean="<<s.mean
           <<" sumweights="<<s.sumweights<<" expected=2.5,16000 "<<(stats?"PASS":"FAIL")<<std::endl;
  Vector<double> x(4),y(4),xo(1); 
  for (size_t i=0;i<4;++i) {x[i]=i;y[i]=i==2?1.:0.;}
  xo[0]=0.5;
  ScalarSampledFunctional<double> fx(x),fy(y);
  Interpolate1D<double,double> interp(fx,fy);
  interp.setMethod(Interpolate1D<double,double>::spline);
  const double scalar=interp(0.5);
  Array<double> out,masked;
  Array<bool> flags(y.shape(),true),outFlags;
  using A=InterpolateArray1D<double,double>;
  A::interpolate(out,xo,x,y,A::spline);
  A::interpolate(masked,outFlags,xo,x,y,flags,A::spline,true,false);
  const double av=*out.begin(), mv=*masked.begin();
  // Natural endpoint conditions M0=M3=0; 4M1+M2=6, M1+4M2=-12.
  // Hence M1=2.4, S(0.5)=-0.15.
  bool spline=std::abs(scalar+0.15)<1e-10 && std::abs(av+0.15)<1e-10 && std::abs(mv+0.15)<1e-10;
  std::cout<<"spline scalar="<<scalar<<" array="<<av<<" masked="<<mv<<" expected=-0.15 "<<(spline?"PASS":"FAIL")<<std::endl;
  return (stats?0:1)+(spline?0:2);
}
