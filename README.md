# MGadVNTR

Single-core comparison with adVNTR 1.5.0 on a 29-target CRAM window.

| Workload | Speedup | Peak RSS vs. baseline |
| --- | ---: | ---: |
| 1.5.0 vs on-demand models | 11.01× | 70.3% lower |
| 1.5.0 vs existing catalog | 16.49× | 70.3% lower |

VCFs and decoded paths matched. The cached run excludes one-time catalog construction.
