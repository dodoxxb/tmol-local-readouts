#include <cmath>
#include <tmol/score/elec/potentials/potentials.hh>

// All arrays describe one validated, fixed-support capsule. Rows may be in
// arbitrary order and only the partner lists for those rows are visited.
extern "C" void selected_fp64(int count, const int* rows, const int* sources,
                              const int* offsets, const int* targets,
                              const double* xyz, const double* charges,
                              const double* constants, double* out) {
    using namespace tmol::score::elec::potentials;
    const ElecGlobalParams<double> p = {
        constants[0], constants[1], constants[2], constants[3], constants[4],
        constants[5], constants[6], constants[7], constants[8], constants[9],
        constants[10]};
    for (int i = 0; i < count; ++i) {
        int row = rows[i], a = sources[row];
        double sum = 0;
        for (int k = offsets[row]; k < offsets[row+1]; ++k) {
            int b = targets[k];
            double dx = xyz[3*a]-xyz[3*b], dy = xyz[3*a+1]-xyz[3*b+1];
            double dz = xyz[3*a+2]-xyz[3*b+2];
            double d = std::sqrt(dx*dx+dy*dy+dz*dz);
            sum += elec(d, charges[a], charges[b], 5., p);
        }
        out[i] = sum;
    }
}
