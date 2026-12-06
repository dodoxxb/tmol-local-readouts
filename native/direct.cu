#include <cuda_runtime.h>
#include "contact.hh"

template<bool Gradient>
__global__ void accumulate(const float *x,const float *q,const float *constants,const int *aidx,
                           const int *off,const int *bidx,const float *weights,float *values,float *grad) {
    const int i=blockIdx.x, lane=threadIdx.x, a=aidx[i];
    const auto params=directed::parameters(constants);
    float sum=0, sx=0, sy=0, sz=0;
    for(int k=off[i]+lane;k<off[i+1];k+=32) {
        const int b=bidx[k];
        auto v=directed::contribution<Gradient>(x,q,a,b,params);
        sum+=v.value;
        if constexpr (Gradient) {
            const float w=weights[i];
            sx+=w*v.x; sy+=w*v.y; sz+=w*v.z;
            atomicAdd(grad+3*b,-w*v.x);
            atomicAdd(grad+3*b+1,-w*v.y);
            atomicAdd(grad+3*b+2,-w*v.z);
        }
    }
    for (int d=16;d>0;d/=2) {
        sum+=__shfl_down_sync(0xffffffff,sum,d);
        if constexpr(Gradient) {
            sx+=__shfl_down_sync(0xffffffff,sx,d);
            sy+=__shfl_down_sync(0xffffffff,sy,d);
            sz+=__shfl_down_sync(0xffffffff,sz,d);
        }
    }
    if(lane==0) {
        values[i]=sum;
        if constexpr(Gradient) {
            atomicAdd(grad+3*a,sx);
            atomicAdd(grad+3*a+1,sy);
            atomicAdd(grad+3*a+2,sz);
        }
    }
}

extern "C" int direct(int n,const float *x,const float *q,const float *p,const int *a,
                      const int *off,const int *b,const float *w,float *v,float *g,void *stream) {
    if (n==0) return 0;
    if(g) accumulate<true><<<n,32,0,(cudaStream_t)stream>>>(x,q,p,a,off,b,w,v,g);
    else accumulate<false><<<n,32,0,(cudaStream_t)stream>>>(x,q,p,a,off,b,w,v,g);
    return (int)cudaGetLastError();
}
