#ifndef ADVNTR_READ_CPU_H
#define ADVNTR_READ_CPU_H
#include <math.h>
#include <stdlib.h>
#include <string.h>
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define ADVNTR_X86
#endif

/* All lanes visit each state's predecessors in the original order. A strict
 * comparison keeps the first predecessor on ties; the two additions stay
 * separate and ordered. Silent states are handled after these independent rows. */
static inline void read_scalar(int start, int p, int degree, const int *src,
                               const double *trans, const double *emit,
                               const double *prev, double *next, int *path) {
    for (int i=start; i<p; ++i) {
        double best = -INFINITY;
        int from = 0;
        for (int j=0; j<degree; ++j) {
            int k = j*p+i;
            double x = (prev[src[k]] + trans[k]) + emit[i];
            if (x > best) {
                best = x;
                from = src[k];
            }
        }
        next[i] = best;
        path[i] = from;
    }
}

#ifdef ADVNTR_X86
__attribute__((target("avx2")))
static void read_avx2(int p, int degree, const int *src, const double *trans,
                      const double *emit, const double *prev, double *next, int *path) {
    int i = 0;
    for (; i+4<=p; i+=4) {
        __m256d best = _mm256_set1_pd(-INFINITY);
        __m128i from = _mm_setzero_si128();
        const __m256d e = _mm256_loadu_pd(emit+i);
        for (int j=0; j<degree; ++j) {
            int k = j*p+i;
            __m128i idx = _mm_loadu_si128((const __m128i *)(src+k));
            __m256d value = _mm256_i32gather_pd(prev, idx, 8);
            value = _mm256_add_pd(_mm256_add_pd(value, _mm256_loadu_pd(trans+k)), e);
            __m256d take = _mm256_cmp_pd(value, best, _CMP_GT_OQ);
            best = _mm256_blendv_pd(best, value, take);
            __m128i mask = _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(
                _mm256_castpd_si256(take), _mm256_setr_epi32(0,2,4,6,0,0,0,0)));
            from = _mm_blendv_epi8(from, idx, mask);
        }
        _mm256_storeu_pd(next+i, best);
        _mm_storeu_si128((__m128i *)(path+i), from);
    }
    read_scalar(i,p,degree,src,trans,emit,prev,next,path);
}

__attribute__((target("avx512f,avx512vl")))
static void read_avx512(int p, int degree, const int *src, const double *trans,
                        const double *emit, const double *prev, double *next, int *path) {
    int i = 0;
    for (; i+8<=p; i+=8) {
        __m512d best = _mm512_set1_pd(-INFINITY);
        __m256i from = _mm256_setzero_si256();
        const __m512d e = _mm512_loadu_pd(emit+i);
        for (int j=0; j<degree; ++j) {
            int k = j*p+i;
            __m256i idx = _mm256_loadu_si256((const __m256i *)(src+k));
            __m512d value = _mm512_i32gather_pd(idx, prev, 8);
            value = _mm512_add_pd(_mm512_add_pd(value, _mm512_loadu_pd(trans+k)), e);
            __mmask8 take = _mm512_cmp_pd_mask(value, best, _CMP_GT_OQ);
            best = _mm512_mask_mov_pd(best, take, value);
            from = _mm256_mask_mov_epi32(from, take, idx);
        }
        _mm512_storeu_pd(next+i, best);
        _mm256_storeu_si256((__m256i *)(path+i), from);
    }
    read_scalar(i,p,degree,src,trans,emit,prev,next,path);
}
#endif

static int read_isa(void) {
    const char *s = getenv("ADVNTR_CPU_ISA");
    int automatic = !s || strcmp(s,"auto")==0;
#ifdef ADVNTR_X86
    if ((automatic || !strcmp(s,"avx512")) && __builtin_cpu_supports("avx512f")
        && __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx2")) return 512;
    if ((automatic || !strcmp(s,"avx2")) && __builtin_cpu_supports("avx2")) return 256;
#endif
    return automatic || !strcmp(s,"scalar") ? 0 : -1;
}

#ifdef ADVNTR_X86
#define AD_LANES 4
#include "read_lanes.inc"
#define AD_LANES 8
#include "read_lanes.inc"
#endif

static inline void read_batch(int w, int m, int p, int length, int start,
                              const int* code, const double* alphabet,
                              const int* edge, const int* source, const double* transition,
                              const int* silent, double* work, unsigned char* trace, int stride) {
#ifdef ADVNTR_X86
    if (w == 8) read_batch8(m,p,length,start,code,alphabet,edge,source,transition,silent,work,trace,stride);
    else read_batch4(m,p,length,start,code,alphabet,edge,source,transition,silent,work,trace,stride);
#endif
}

static inline void read_emit(int isa, int p, int degree, const int *src, const double *trans,
                             const double *emit, const double *prev, double *next, int *path) {
#ifdef ADVNTR_X86
    if (isa == 512) { read_avx512(p,degree,src,trans,emit,prev,next,path); return; }
    if (isa == 256) { read_avx2(p,degree,src,trans,emit,prev,next,path); return; }
#endif
    read_scalar(0,p,degree,src,trans,emit,prev,next,path);
}
#endif
