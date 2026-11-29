#include <casacore/scimath/StatsFramework/StatisticsUtilities.h>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace casacore;

// Exact constant-group summaries isolate the merge from within-group accumulation.
template<class T>
StatsData<T> group(T x, unsigned n, unsigned weight) {
  auto s = initializeStatsData<T>();
  s.npts = n;
  s.mean = x;
  s.sumweights = T(n) * T(weight);
  s.sum = s.sumweights * x;
  s.sumsq = s.sumweights * x * x;
  s.weighted = weight != 1;
  return s;
}

template<class T>
int check(const char* label, T a, T b, unsigned n, unsigned m, unsigned w1, unsigned w2) {
  auto x = group(a,n,w1), y = group(b,m,w2);
  const long double wa = static_cast<long double>(n)*w1;
  const long double wb = static_cast<long double>(m)*w2;
  const long double d = static_cast<long double>(b)-static_cast<long double>(a);
  // Exact two-group identity for represented inputs, frequency-weight normalization.
  const long double expected = d*d*(wa/(wa+wb))*wb/(wa+wb-1);
  const auto s = StatisticsUtilities<T>::combine({x,y});
  const auto reverse = StatisticsUtilities<T>::combine({y,x});
  const long double rel = expected == 0 ? std::abs(static_cast<long double>(s.variance)) :
    std::abs(static_cast<long double>(s.variance)-expected)/expected;
  const long double revrel = expected == 0 ? std::abs(static_cast<long double>(reverse.variance)) :
    std::abs(static_cast<long double>(reverse.variance)-expected)/expected;
  const long double tolerance = sizeof(T)==4 ? 1e-5L : 1e-10L;
  bool pass = std::isfinite(s.variance) && std::isfinite(reverse.variance) &&
    rel <= tolerance && revrel <= tolerance;
  std::cout << std::setprecision(18) << label << " type_bytes=" << sizeof(T)
    << " a=" << a << " b=" << b << " counts=" << n << "," << m
    << " weights=" << w1 << "," << w2 << " expected=" << expected
    << " observed=" << s.variance << " reverse=" << reverse.variance
    << " rel_error=" << rel << " reverse_rel_error=" << revrel
    << " tolerance=" << tolerance << " " << (pass?"PASS":"DIFFERENCE") << '\n';
  return pass?0:1;
}

int main() {
  int differences=0;
  differences += check<double>("ordinary_control",1.,3.,4000,4000,1,1);
  differences += check<double>("weighted_control",1.,3.,4000,4000,1,3);
  differences += check<double>("offset_control",1000.,1000.125,4000,4000,1,1);
  differences += check<double>("offset_small_spread",1e9,1e9+0.001,4000,4000,1,1);
  differences += check<double>("offset_unequal_groups",1e9,1e9+0.001,4000,12000,1,1);
  differences += check<double>("offset_weighted",1e9,1e9+0.001,4000,4000,1,3);
  differences += check<double>("stress",1e12,1e12+0.001,4000,4000,1,3);
  differences += check<double>("one_ulp",1e15,std::nextafter(1e15, INFINITY),4000,4000,1,1);
  differences += check<float>("float_control",1.f,3.f,4000,4000,1,1);
  differences += check<float>("float_offset",1000.f,1000.125f,4000,4000,1,3);
  differences += check<float>("float_stress",1e6f,std::nextafter(1e6f,INFINITY),4000,4000,1,1);
  std::cout << "differences=" << differences << "/11; diagnostic tolerance, not a scientific acceptance threshold\n";
  return differences ? 1 : 0;
}
