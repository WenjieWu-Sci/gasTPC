// Apply the existing hexagonal pad assignment to four fields using paired normal draws.
#include "../diagnostics/alpha-red-frame/count.cc"

extern "C" void count_alpha_steps(const double *normal, const int *charge,
                                  const double *positions, int steps, const double *ct,
                                  const int *layout, int *counts) {
    for (int i = 0; i < steps; ++i) {
        const double x = positions[3*i];
        const double y = positions[3*i+1];
        const double root_drift = std::sqrt(positions[3*i+2]);
        for (int field = 0; field < 4; field += 2) {
            count_cloud(normal, charge[i], x, y, ct[field]*root_drift,
                        ct[field+1]*root_drift, layout, counts + field*100);
        }
        normal += 2*charge[i];
    }
}
