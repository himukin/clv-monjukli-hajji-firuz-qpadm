# Does Sarazm support the Monjukli result?

The [main test](../README.md) favours Monjukli-Depe over Hajji Firuz as an extra source for Khvalynsk and Berezhnovka-Progress. Monjukli is one genome, so this follow-up repeats the test with **Sarazm** (Tajikistan, Chalcolithic, two genomes, about 3700-3300 BCE), and also tests Sarazm itself.

**Result**

- **Supported:** both Volga groups need an eastern Iranian-related source that Hajji Firuz does not replace. Sarazm gives the same pattern as Monjukli.
- **Not shown:** that the source was Monjukli specifically. The test cannot separate Monjukli from Sarazm.
- **Exception:** Progress-Vonyuchka favours Hajji Firuz, but its models fit poorly on all SNPs.

This is an exploratory analysis that has not been peer reviewed.

## A. Sarazm in place of Monjukli

T = EHG + CHG + Tutkaul + Sarazm + Hajji Firuz, then one source is removed. Nested p-values, all SNPs / transversions only. Low means the source is still needed.

| Target | Version | Remove Sarazm | Remove Hajji Firuz |
|---|---|---|---|
| Berezhnovka-Progress (5) | `trio` | 0.0017 / 0.0007 | 0.08 / 1 |
| | `main` | 0.009 / 0.003 | 0.06 / 1 |
| | `s4910` | 0.003 / 0.0008 | 0.06 / 1 |
| | `s4290` | 0.0017 / 0.0013 | 0.20 / 1 |
| | `s4910sg` | 0.003 / 0.0005 | 0.016 / 0.58 |
| Khvalynsk (30) | `trio` | 0.020 / 0.006 | 0.57 / 1 |
| | `main` | 0.056 / 0.018 | 0.55 / 1 |
| | `s4910` | 0.026 / 0.004 | 0.42 / 1 |
| | `s4290` | 0.019 / 0.011 | 1 / 1 |
| | `s4910sg` | 0.027 / 0.003 | 0.21 / 0.76 |
| Progress-Vonyuchka (2) | `trio` | 1 / 0.24 | 0.0007 / 0.050 |
| | `main` | 1 / 0.59 | 0.00002 / 0.030 |
| | `s4910` | 1 / 0.13 | 0.0004 / 0.051 |
| | `s4290` | 0.25 / 0.34 | 0.047 / 0.27 |
| | `s4910sg` | 1 / 0.18 | 0.00002 / 0.007 |

| Version | Sarazm | Hajji Firuz |
|---|---|---|
| `trio` | I4290 + I4910 | I2323, I2328, I4241 |
| `main` | I4290 + I4910 | I4241, I4349 |
| `s4910`, `s4290` | one genome each | as `trio` |
| `s4910sg` | I4910, shotgun data instead of capture | as `trio` |

The simpler model EHG + CHG + Sarazm, without Tutkaul, already fits both Volga groups (`trio`):

| Target | EHG | CHG | Sarazm | Model p, all SNPs / transversions |
|---|---|---|---|---|
| Berezhnovka-Progress | 49.2 ± 1.8% | 21.6 ± 3.1% | 29.1 ± 4.0% | 0.40 / 0.92 |
| Khvalynsk | 70.2 ± 1.5% | 11.1 ± 2.6% | 18.7 ± 3.4% | 0.88 / 0.88 |
| Progress-Vonyuchka | 43.9 ± 2.5% | 29.8 ± 4.4% | 26.3 ± 5.6% | 0.000008 / 0.027 (fails) |

## Other tests (`trio`, all SNPs / transversions)

- **B. Monjukli and Sarazm together.** The weights are undefined, with standard errors far above 100%, and in the Volga groups either source can be removed. The very low nested p-values for Progress-Vonyuchka come from impossible weights and should be ignored.
- **C. Sarazm on the right, Monjukli as a source.** Monjukli is still needed in Berezhnovka-Progress (0.004 / 0.0002) and Khvalynsk (0.015 / 0.005). On all SNPs Berezhnovka-Progress also needs Hajji Firuz (0.004 / 1).
- **D. Monjukli on the right, Sarazm as a source.** The pattern in A holds: removing Sarazm gives 0.0016 / 0.0019 in Berezhnovka-Progress and 0.025 / 0.010 in Khvalynsk.
- **E. Sarazm as the target.** Sarazm fits as Monjukli 64.2 ± 4.5% + Tutkaul 19.3 ± 2.0% + Hajji Firuz 16.5 ± 3.6% (p = 0.48). Removing Monjukli is rejected at p = 4e-47 / 1e-21. The Hajji Firuz share is less secure: with EHG and CHG also offered, it is not needed on transversions (p = 0.41).

All fits are in [expected/fits.csv](expected/fits.csv), including failures, and all nested tests are in [expected/nested.csv](expected/nested.csv).

## Reproduce it

Set up the software as in the [main README](../README.md#reproduce-it), then run from the top folder:

```bash
python sarazm/verify_sarazm.py quick
```

This refits all 660 models from the stored f-statistics. To rebuild the f-statistics from the public AADR genotypes first:

```bash
python sarazm/verify_sarazm.py full --aadr /path/to/v66.p1_1240K.aadr.patch.PUB
```

Both end with `REPRODUCED` if every χ² is within 0.05 and every defined weight within 0.005. Models with undefined weights (a standard error of 100% or more) are compared on χ² only. `--parts trio` runs one version only and is about five times faster.

## Samples

Sarazm is AADR group `Tajikistan_C`: I4290.AG and I4910.AG (Narasimhan et al. 2019, [doi:10.1126/science.aat7487](https://doi.org/10.1126/science.aat7487)), and I4910.SG, a shotgun version of the same person (AADR label `AkbariReichNature2026`). All other samples are in [../samples.csv](../samples.csv). Satsurblia and Tepe Abdul Hosein are on the right in every model.

## Limits

- **Sarazm is later than the Volga groups,** so it can only stand in for an earlier relative. It was not itself the source.
- **Sarazm may carry some Hajji Firuz-related ancestry** (test E). That could partly explain why Hajji Firuz is not needed beside it.
- **I4290 may be slightly contaminated** (AADR mtDNA match to consensus 0.91-0.97). The pattern holds with I4910 alone.
- **Many related tests** were run, with no correction for multiple testing. The Khvalynsk p-values are modest.
- **Not tested:** single Volga genomes with Sarazm, or simulated mixtures.
