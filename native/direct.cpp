#include "contact.hh"

template<bool Gradient>
void accumulate(int count, const float *positions, const float *charge, const float *constants,
                const int *source, const int *offset, const int *partner, const float *weight,
                float *values, float *gradient) {
    const auto params = directed::parameters(constants);
    for (int i=0;i<count;++i) {
        const int a=source[i];
        float sum=0;
        for (int k=offset[i];k<offset[i+1];++k) {
            const int b=partner[k];
            auto v=directed::contribution<Gradient>(positions,charge,a,b,params);
            sum+=v.value;
            if constexpr (Gradient) {
                const float w=weight[i];
                gradient[3*a]+=w*v.x; gradient[3*b]-=w*v.x;
                gradient[3*a+1]+=w*v.y; gradient[3*b+1]-=w*v.y;
                gradient[3*a+2]+=w*v.z; gradient[3*b+2]-=w*v.z;
            }
        }
        values[i]=sum;
    }
}

extern "C" int direct(int count,const float *x,const float *q,const float *p,const int *a,
                      const int *off,const int *b,const float *w,float *v,float *g,void*) {
    if(g) accumulate<true>(count,x,q,p,a,off,b,w,v,g);
    else accumulate<false>(count,x,q,p,a,off,b,w,v,g);
    return 0;
}
