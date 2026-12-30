# MGadVNTR

VNTR genotyping based on adVNTR 1.5.0. Accelerates HMM decoding, reuses model catalogs and reduces CRAM extraction overhead.

This repository builds on [mehrdadbakhtiari/adVNTR](https://github.com/mehrdadbakhtiari/adVNTR). See the [baseline documentation](https://github.com/MikeGong1/MGadVNTR/blob/9dcbc2f3c9273e240969db5730d2c3ecde4c1c94/README.md) and the [MG source revision](https://github.com/MikeGong1/MGadVNTR/tree/508124cab8e92ae0f86dcc8b28a432d179d52753) for the two code snapshots.

## What changed

- [pomegranate/read_decoder.pxi](pomegranate/read_decoder.pxi) — Uses specialized CPU paths to decode read sequences while retaining the original flanking-match decision.
- [advntr/decoder_catalog.py](advntr/decoder_catalog.py) — Stores reusable matcher data. The uncached path constructs the models during the run.
- [scripts/cpu/unmapped.cpp](scripts/cpu/unmapped.cpp) — Groups consecutive read names and resolves conflicting copies before FASTA output. The filter also checks input and output errors.

## Performance and memory

One 5 Mb multi-reference CRAM test with 29 targets on Xeon Platinum 8358, one logical CPU and one thread. Two runs per configuration in opposite order. Wall time includes extraction, filtering and calling. RSS is the highest process peak per configuration. The candidate used an HTSlib 1.25 extractor and a 1.9-compatible window reader. These timings predate the additional filter I/O checks. Rebuild the bundled pomegranate extension and native filter as part of the 1.5.0 environment before testing the optimized path. See MG.md for reader requirements.

These measurements come from development builds. Unless specified otherwise, elapsed time and peak RSS are medians across runs. A fresh build can differ with the compiler, linked libraries and input. Times are wall-clock seconds. Speedup is baseline time divided by MG time. Peak RSS is in MiB. Negative RSS changes indicate savings.

| Workload | Baseline (s) | MG (s) | Speedup | Baseline RSS | MG RSS | RSS change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.5.0 vs on-demand models | 81.407 | 7.397 | 11.01× | 1830.59 | 543.96 | -70.3% |
| 1.5.0 vs existing catalog | 81.407 | 4.937 | 16.49× | 1830.59 | 544.06 | -70.3% |

## Result agreement and limits

All six runs matched the complete VCF, extracted FASTA, keywords, filter output and 953 decoded paths. The cached row includes loading but excludes the one-time 927.85 s spent building the larger 8,891-model catalog. The separate mg-stream branch reduces temporary files. Its throughput and peak memory can be worse. Neither that experiment nor the alternative flanking-match fix is part of these comparisons.

## Quick start

Run these commands in an environment with the [upstream prerequisites](https://github.com/MikeGong1/MGadVNTR/blob/9dcbc2f3c9273e240969db5730d2c3ecde4c1c94/README.md). Replace example paths with your own.

```bash
git clone --branch mg-optimized https://github.com/MikeGong1/MGadVNTR.git
cd MGadVNTR
python -m pip install .
advntr --help
```

[Build and usage notes](MG.md) · [Source changes](https://github.com/MikeGong1/MGadVNTR/compare/9dcbc2f3c9273e240969db5730d2c3ecde4c1c94...508124cab8e92ae0f86dcc8b28a432d179d52753)

## License

See the [upstream license](LICENSE). MITNC applies only to separately licensable original MG contributions, including the new documentation and benchmark commentary. Upstream materials, third-party components, and rights already granted remain governed by their existing terms. See [MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) for the exclusion and its scope.

## Citation

Please cite the original method and identify the software revision used in your analysis. For this MG source snapshot, cite [MikeGong1, MGadVNTR (2026), 508124cab8e9](https://github.com/MikeGong1/MGadVNTR/tree/508124cab8e92ae0f86dcc8b28a432d179d52753). [CITATION.cff](CITATION.cff) contains the software citation.

- [Bakhtiari et al. Targeted genotyping of variable number tandem repeats with adVNTR. Genome Research, 2018](https://doi.org/10.1101/gr.235119.118)
