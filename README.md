# MG-adVNTR

Single-core comparison with adVNTR 1.5.0 on a 29-target CRAM window.

| Workload | Speedup | Peak RSS vs. baseline |
| --- | ---: | ---: |
| 1.5.0 vs on-demand models | 11.01× | 70.3% lower |
| 1.5.0 vs existing catalog | 16.49× | 70.3% lower |

VCFs and decoded paths matched. The cached run excludes one-time catalog construction.

## Quick start

Download the Linux x86-64 archive and its SHA-256 file from [v1.0.0](https://github.com/MikeGong1/MG-adVNTR/releases/tag/v1.0.0). Run these commands in the download directory, replacing the example inputs with your own.

```bash
sha256sum -c MG-adVNTR-v1.0.0-linux-x86_64.tar.gz.sha256
tar -xzf MG-adVNTR-v1.0.0-linux-x86_64.tar.gz
export PATH="$PWD/MG-adVNTR-v1.0.0-linux-x86_64/bin:$PATH"
advntr genotype -a input.bam -r ref.fa -m models.db
```

Supply a compatible model database and indexed alignment. This package targets the original flanking-match rules and excludes the experimental streaming branch. [Upstream documentation](https://github.com/mehrdadbakhtiari/adVNTR).

## Citation and license

Cite [MikeGong1, MG-adVNTR v1.0.0](https://github.com/MikeGong1/MG-adVNTR/releases/tag/v1.0.0) and the original research listed in [CITATION.cff](CITATION.cff).

[MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) covers separately licensable original MG contributions. Upstream and third-party licenses remain in effect.
