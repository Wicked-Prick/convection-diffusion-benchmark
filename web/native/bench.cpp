#include "solver.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
int main(int argc,char**argv){
 if(argc!=4 && argc!=5) return 2;
 const std::string kind=argv[1];
 if(kind!="step"&&kind!="transport")return 2;
 const bool steady=kind=="step";
 const int n=std::stoi(argv[2]),reps=std::stoi(argv[3]),count=n*n;
 if(n<1||n>1000||reps<1)return 2;
 const int steps=steady?1:10;
 std::vector<double> field(count*steps),ms;
 int team=1;
#ifdef _OPENMP
 omp_set_dynamic(0);
 #pragma omp parallel
 #pragma omp single
 team=omp_get_num_threads();
#endif
 using Clock=std::chrono::steady_clock;
 power::Diagnostics d;
 uint64_t expected=0;
 for(int k=-2;k<reps;++k){
  auto t=Clock::now();
  d=steady?power::step(n,field.data()):power::transport(n,0.005,steps,field.data());
  const double elapsed=std::chrono::duration<double,std::milli>(Clock::now()-t).count();
  uint64_t checksum=14695981039346656037ull;
  for(double x:field){if(!std::isfinite(x))return 3;uint64_t w;std::memcpy(&w,&x,sizeof w);checksum=(checksum^w)*1099511628211ull;}
  if(k==-2)expected=checksum;
  if(expected!=checksum)return 4;
  if(k>=0)ms.push_back(elapsed);
 }
 std::sort(ms.begin(),ms.end());
 double sq=0,maxerr=0;
 for(int j=0;j<n;++j)for(int i=0;i<n;++i){
  auto x=(i+.5)/n,y=(j+.5)/n;
  const double exact=steady?(j>i?100:j<i?0:50):x*x-y*y-.05;
  double e=field[(steps-1)*count+j*n+i]-exact;
  sq+=e*e; maxerr=std::max(maxerr,std::abs(e));
 }
 if (argc == 5) {
  std::ofstream out(argv[4], std::ios::binary);
  if (!out.write(reinterpret_cast<const char*>(field.data()+(steps-1)*count),
                 static_cast<std::streamsize>(count*sizeof(double)))) return 5;
 }
 std::cout<<std::setprecision(16)<<kind<<","<<n<<","<<team<<","<<reps<<","<<ms[ms.size()/2]
  <<","<<d.residual<<","<<d.max_iterations<<","<<std::sqrt(sq/count)<<","<<maxerr<<","<<std::hex<<expected<<"\n";
}
