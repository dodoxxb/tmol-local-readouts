#pragma once
#include <cmath>
#include <tmol/score/elec/potentials/potentials.hh>

namespace directed {
using Params = tmol::score::elec::potentials::ElecGlobalParams<float>;

TMOL_HOST_DEVICE_FUNC Params parameters(const float *v) {
    return {v[0],v[1],v[2],v[3],v[4],v[5],v[6],v[7],v[8],v[9],v[10]};
}

struct Contribution {float value, x, y, z;};

template<bool Gradient>
TMOL_HOST_DEVICE_FUNC Contribution contribution(
    const float *positions, const float *charge, int a, int b, const Params &p) {
    const float x = positions[3*a]   - positions[3*b];
    const float y = positions[3*a+1] - positions[3*b+1];
    const float z = positions[3*a+2] - positions[3*b+2];
    const float d = sqrtf(x*x+y*y+z*z);
    using namespace tmol::score::elec::potentials;
    if constexpr (Gradient) {
        float v, derivative;
        tmol::score::common::tie(v,derivative) = elec_delec_ddist(d,charge[a],charge[b],5.0f,p);
        const float scale = d>0 ? derivative/d : 0;
        return {v,scale*x,scale*y,scale*z};
    }
    return {elec(d,charge[a],charge[b],5.0f,p),0,0,0};
}
}
