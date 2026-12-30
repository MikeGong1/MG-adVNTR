# MGadVNTR

Optimize HMM decoding, model reuse and read filtering

Based on adVNTR 1.5.0. Rebuild the bundled pomegranate extension and filtering executable when changing branches. The compatibility branch keeps the original flanking-match logic. The optional reader helpers in scripts/cpu require separate HTSlib builds.

Base revision `9dcbc2f3c9273e240969db5730d2c3ecde4c1c94`

## Optional streaming reader

This branch trades scratch space for memory. Benchmark peak RSS and elapsed time independently. With HTSlib 1.25 development files available, build the helper from the repository root.

```sh
c++ -O3 -std=c++14 -fno-fast-math -ffp-contract=off -DADVNTR_HTSLIB_125 -DADVNTR_STREAM $(pkg-config --cflags htslib) scripts/cpu/unmapped.cpp filtering/main.cc $(pkg-config --libs htslib) -pthread -o adVNTR-Stream
export ADVNTR_CPU_STREAM="$PWD/adVNTR-Stream"
```

An optional jemalloc preload can be confined to the helper in a wrapper. Avoid changing the global allocator.
