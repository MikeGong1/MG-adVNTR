# MGadVNTR

Optimize HMM decoding, model reuse and read filtering

Based on adVNTR 1.5.0. Rebuild the bundled pomegranate extension and filtering executable when changing branches. The compatibility branch keeps the original flanking-match logic. The optional reader helpers in scripts/cpu require separate HTSlib builds.

Base revision `9dcbc2f3c9273e240969db5730d2c3ecde4c1c94`

## Optional streaming reader

This branch trades scratch space for memory. Benchmark peak RSS and elapsed time independently. Build HTSlib 1.25 from source first. The helper needs its internal CRAM headers and the static library for cram_get_seq. Set HTS_SRC to the matching source directory and HTS_PREFIX to the installation prefix. Adjust the dependency libraries for your HTSlib configuration.

```sh
c++ -O3 -std=c++14 -fno-fast-math -ffp-contract=off -DADVNTR_HTSLIB_125 -DADVNTR_STREAM -I"$HTS_SRC" scripts/cpu/unmapped.cpp filtering/main.cc "$HTS_PREFIX/lib/libhts.a" -L"$HTS_PREFIX/lib" -lpthread -lz -lm -lbz2 -llzma -ldeflate -lcurl -o adVNTR-Stream
export ADVNTR_CPU_STREAM="$PWD/adVNTR-Stream"
```

An optional jemalloc preload can be confined to the helper in a wrapper. Avoid changing the global allocator.
