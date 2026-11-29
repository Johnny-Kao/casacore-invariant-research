#include <casacore/scimath/StatsFramework/ClassicalStatistics.h>
#include <casacore/scimath/StatsFramework/StatisticsUtilities.h>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <omp.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace casacore;
using HP = boost::multiprecision::cpp_dec_float_50;
template<class A, class D>
using CS = ClassicalStatistics<A, typename std::vector<D>::const_iterator,
    std::vector<bool>::const_iterator, typename std::vector<D>::const_iterator>;

std::vector<double> load(const std::string& file) {
  std::ifstream f(file, std::ios::binary | std::ios::ate);
  if (!f || f.tellg() <= 0 || f.tellg() % sizeof(double)) throw std::runtime_error("invalid data: "+file);
  std::vector<double> a(static_cast<size_t>(f.tellg()) / sizeof(double));
  f.seekg(0);
  if (!f.read(reinterpret_cast<char*>(a.data()), a.size()*sizeof(double))) throw std::runtime_error("read failed");
  return a;
}
template<class A, class D>
StatsData<A> native(const std::vector<D>& x, const std::vector<D>& w, size_t begin, size_t count) {
  CS<A,D> s;
  if (w.empty()) s.setData(x.cbegin()+begin, count);
  else s.setData(x.cbegin()+begin, w.cbegin()+begin, count);
  return s.getStatistics();
}
template<class A, class D>
StatsData<A> evaluate(const std::vector<D>& x,const std::vector<D>& w,size_t block) {
  if (!block) return native<A>(x,w,0,x.size());
  std::vector<StatsData<A>> parts;
  for (size_t i=0;i<x.size();i+=block)
    parts.push_back(native<A>(x,w,i,std::min(block,x.size()-i)));
  return StatisticsUtilities<A>::combine(parts);
}
template<class D>
HP oracle(const std::vector<D>& x,const std::vector<D>& w) {
  HP sw=0, sx=0, ss=0;
  for(size_t i=0;i<x.size();++i) {
    HP wi=w.empty()?HP(1):HP(w[i]);
    sw+=wi; sx+=wi*HP(x[i]);
  }
  HP mu=sx/sw;
  for(size_t i=0;i<x.size();++i) {
    HP delta=HP(x[i])-mu;
    ss+=(w.empty()?HP(1):HP(w[i]))*delta*delta;
  }
  return ss/(sw-1);
}
template<class A,class D>
void matrix(const std::string& name,const std::vector<double>& input,bool isreal) {
  std::vector<D> x(input.begin(),input.end()), w;
  for (int wm=0;wm<=(isreal?0:2);++wm) {
    w.clear();
    if(wm) { w.resize(x.size()); for(size_t i=0;i<w.size();++i) w[i]=wm==1?D(2):D(1+i%3); }
    HP expected=oracle(x,w);
    for(int threads: {1,2,4}) {
      // Variable-weight parallel iteration is a separate upstream issue (CASA-13).
      // Keep it out of the merge experiment, but test constant weights in parallel.
      if(wm==2 && threads!=1) continue;
      omp_set_num_threads(threads);
      for(size_t block: {size_t(0),size_t(1024),size_t(4000),size_t(16000)}) {
        auto s=evaluate<A>(x,w,block);
        HP err=abs(HP(s.variance)-expected);
        HP rel=expected==0?err:err/abs(expected);
        std::cout<<"result,"<<name<<","<<isreal<<","<<sizeof(D)*8<<","<<sizeof(A)*8<<","
          <<wm<<","<<threads<<","<<block<<","<<x.size()<<","<<s.npts<<","<<s.sumweights
          <<","<<expected<<","<<s.variance<<","<<err<<","<<rel<<"\n";
      }
    }
  }
}
int main(int argc,char** argv) {
  omp_set_dynamic(0);
  std::cout<<std::setprecision(19);
  if(argc==4 && std::string(argv[1])=="bench") {
    auto x=load(argv[2]); std::vector<double> w;
    int threads=std::stoi(argv[3]); omp_set_num_threads(threads);
    volatile double sink=0;
    for(size_t block:{size_t(0),size_t(4000)}) {
      auto start=std::chrono::steady_clock::now();
      for(int i=0;i<8;++i) sink=sink+evaluate<double>(x,w,block).variance;
      std::cout<<"bench,"<<threads<<","<<block<<","<<x.size()<<","
        <<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<","<<sink<<"\n";
    }
    return 0;
  }
  std::cout<<"kind,dataset,real,input_bits,accum_bits,weight_mode,threads,chunk,n,npts,sumweights,oracle,variance,abs_error,rel_error\n";
  for(auto p: {std::pair<double,double>{0,1},{1000,0.125},{1e6,0.125},{1e9,0.001},{1e12,0.001}}) {
    std::vector<double> x(32768);
    for(size_t i=0;i<x.size();++i) x[i]=p.first+p.second*(double((i/4000)%4)+double(i%7)/16);
    std::string name="synthetic_"+std::to_string(p.first)+"_"+std::to_string(p.second);
    matrix<double,double>(name,x,false);
    matrix<double,float>(name,x,false);
    matrix<float,float>(name,x,false);
  }
  for(int i=1;i<argc;++i) {
    auto x=load(argv[i]);
    matrix<double,double>(argv[i],x,true);
    matrix<double,float>(argv[i],x,true);
    matrix<float,float>(argv[i],x,true);
  }
}
