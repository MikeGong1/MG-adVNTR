/* One SIMD lane per independent read of the same length. Preserve the two
 * orders of predecessors used by the scalar decoder (emitting, then silent).
 * MAXPD returns its second operand on ties and unordered comparisons.
 * Keep the old score in that position and replace the index only on >.
 * Include with AD_LANES=4 and AD_LANES=8. */
#if AD_LANES == 8
#define AD_BATCH read_batch8
#define AD_ATTR __attribute__((target("avx512f,avx512vl,avx2")))
#define VEC __m512d
#define VSET _mm512_set1_pd
#define LOAD _mm512_loadu_pd
#define STORE _mm512_storeu_pd
#define ADD _mm512_add_pd
#define BETTER _mm512_max_pd
#define GT(x,y) _mm512_cmp_pd_mask(x,y,_CMP_GT_OQ)
#define SLOT __m256i
#define INDEX(x) _mm256_set1_epi32(x)
#define SELECT(m,a,b) _mm256_mask_blend_epi32(m,a,b)
#define WRITE(p,x) do { \
    __m256i slots = (x); \
    if (stride == 1) _mm_storel_epi64((__m128i*)(p), _mm256_cvtepi32_epi8(slots)); \
    else _mm256_storeu_si256((__m256i*)(p), slots); \
} while (0)
#else
#define AD_BATCH read_batch4
#define AD_ATTR __attribute__((target("avx2")))
#define VEC __m256d
#define VSET _mm256_set1_pd
#define LOAD _mm256_loadu_pd
#define STORE _mm256_storeu_pd
#define ADD _mm256_add_pd
#define BETTER _mm256_max_pd
#define GT(x,y) _mm256_cmp_pd(x,y,_CMP_GT_OQ)
#define SLOT VEC
#define INDEX(x) VSET(x)
#define SELECT(m,a,b) _mm256_blendv_pd(a,b,m)
#define WRITE(p,x) do { \
    __m128i slots = _mm256_cvttpd_epi32(x); \
    if (stride == 1) { \
        __m128i lo = _mm_packs_epi32(slots,slots); \
        int word = _mm_cvtsi128_si32(_mm_packus_epi16(lo,lo)); \
        memcpy((p), &word, sizeof word); \
    } else _mm_storeu_si128((__m128i*)(p), slots); \
} while (0)
#endif

AD_ATTR static void AD_BATCH(int m, int p, int length, int start_index,
                           const int* code, const double* alphabet,
                           const int* edge, const int* source, const double* transition,
                           const int* silent, double* work, unsigned char* traceback, int stride) {
    const int w = AD_LANES;
    double *prev = work, *next = work + m*w;
    for (int l=0; l<m; ++l)
        STORE(prev+l*w, VSET(l == start_index ? 0.0 : -INFINITY));
    for (int t=0; t<=length; ++t) {
        unsigned char* row = traceback + (size_t)t*m*w*stride;
        const double* input = prev;
        if (t) {
#if AD_LANES == 8
            __m512i symbols = _mm512_cvtepu32_epi64(_mm256_loadu_si256((const __m256i*)(code+(t-1)*8)));
#else
            __m128i symbol = _mm_loadu_si128((const __m128i*)(code+(t-1)*4));
            __m256i symbols = _mm256_add_epi32(
                _mm256_slli_epi32(_mm256_permutevar8x32_epi32(
                    _mm256_castsi128_si256(symbol), _mm256_setr_epi32(0,0,1,1,2,2,3,3)), 1),
                _mm256_setr_epi32(0,1,0,1,0,1,0,1));
#endif
            for (int l=0; l<p; ++l) {
                const __m256d lut = _mm256_loadu_pd(alphabet + 4*l);
#if AD_LANES == 8
                VEC emit = _mm512_permutexvar_pd(symbols, _mm512_castpd256_pd512(lut));
#else
                VEC emit = _mm256_castsi256_pd(_mm256_permutevar8x32_epi32(_mm256_castpd_si256(lut),symbols));
#endif
                VEC best = VSET(-INFINITY);
                SLOT from = INDEX(0);
                /* The common three-edge row has constant traceback slots. */
                int begin = edge[l], end = edge[l+1];
#define EMIT_EDGE(k) do { \
    VEC x = ADD(ADD(LOAD(input + w*source[k]), VSET(transition[k])), emit); \
    __typeof__(GT(x,best)) take = GT(x,best); \
    from = SELECT(take,from,INDEX((k)-begin)); \
    best = BETTER(x,best); \
} while (0)
                if (end-begin == 3) {
                    EMIT_EDGE(begin);
                    EMIT_EDGE(begin+1);
                    EMIT_EDGE(begin+2);
                } else {
                    for (int k=begin; k<end; ++k) EMIT_EDGE(k);
                }
#undef EMIT_EDGE
                STORE(next + w*l, best);
                WRITE(row + w*l*stride, from);
            }
        } else {
            next = prev;
        }
        /* All emitting states in this row are final. Visit silent states in
           topological order, with their incoming edges in the original order. */
        for (int l=p; l<m; ++l) {
            if (t==0 && l==start_index) continue;
            VEC best = VSET(-INFINITY);
            SLOT from = INDEX(0);
            const int begin = edge[l], end = edge[l+1];
#define SILENT_EDGE(k) do { \
    VEC x = ADD(LOAD(next + w*source[k]), VSET(transition[k])); \
    __typeof__(GT(x,best)) take = GT(x,best); \
    from = SELECT(take,from,INDEX((k)-begin)); \
    best = BETTER(x,best); \
} while (0)
            if (t && end-begin == 3) {
                SILENT_EDGE(begin);
                SILENT_EDGE(begin+1);
                SILENT_EDGE(begin+2);
            } else {
                for (int k = t ? begin : silent[l]; k < end; ++k) SILENT_EDGE(k);
            }
#undef SILENT_EDGE
            STORE(next + w*l, best);
            WRITE(row + w*l*stride, from);
        }
        if (t==0) next = work + m*w;
        else { double *swap = prev; prev = next; next = swap; }
    }
}
#undef AD_BATCH
#undef AD_ATTR
#undef VEC
#undef VSET
#undef LOAD
#undef STORE
#undef ADD
#undef BETTER
#undef GT
#undef SLOT
#undef INDEX
#undef SELECT
#undef WRITE
#undef AD_LANES
