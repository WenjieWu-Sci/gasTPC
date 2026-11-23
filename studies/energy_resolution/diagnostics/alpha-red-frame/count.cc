#include <cmath>
// Cube rounding selects the nearest centre on this regular hexagonal lattice.
extern "C" void count_cloud(const double *z, int n, double x, double y, double s0,
                            double s1, const int *layout, int *counts) {
  for (int i=0;i<n;++i) {
    for(int field=0;field<2;++field) {
      const double sigma=field?s1:s0;
      const double r=(y+z[2*i+1]*sigma)/(6*std::sqrt(3.0));
      const double q=(x+z[2*i]*sigma)/12-r/2;
      const double t=-q-r;
      int a=std::lround(q), b=std::lround(r), c=std::lround(t);
      const double da=std::abs(q-a), db=std::abs(r-b), dc=std::abs(t-c);
      if (da>db && da>dc) a=-b-c;
      else if (db>dc) b=-a-c;
      if (a>=-32 && a<32 && b>=-32 && b<32)
        ++counts[field*100+layout[(b+32)*64+a+32]];
    }
  }
}
