# The five key genomes: PG2004 and Berezhnovka

The [main test](../README.md) uses a Berezhnovka-Progress group of five genomes: PG2004 and four from Berezhnovka (I22199, I22200, I22201, I22202). PG2001 and VJ1001 were a separate target there, but were still present when the f-statistics were estimated. This follow-up leaves those two out completely, reruns the test, and adds Aknashen (Armenia, Neolithic) to ask whether the five carry Anatolian-related ancestry from the south.

**Result**

- **Unchanged:** the five genomes need an eastern Iranian-related source (Monjukli or Sarazm). Leaving out PG2001 and VJ1001 moved no weight by more than 0.5 points.
- **No firm sign of Aknashen-type ancestry** in the five. It appears only when Tutkaul is also offered, and only on all SNPs.
- **Not tested:** whether PG2001 and VJ1001 themselves are this group plus Aknashen-related ancestry.

This is an exploratory analysis that has not been peer reviewed.

All values are nested p-values for removing a source, all SNPs / transversions only. Low means the source is still needed.

## 1. Five genomes pooled

T = EHG + CHG + Tutkaul + eastern source + Hajji Firuz, then one source is removed.

| Target | Panel | Eastern source | Remove eastern source | Remove Hajji Firuz |
|---|---|---|---|---|
| PG2004 + Berezhnovka (5) | `trio5` | Monjukli | 0.0008 / 0.0004 | 0.009 / 1 |
| | | Sarazm | 0.0015 / 0.0009 | 0.085 / 1 |
| | `main5` | Monjukli | 0.005 / 0.001 | 0.008 / 1 |
| | | Sarazm | 0.008 / 0.003 | 0.059 / 1 |
| Khvalynsk (30) | `trio5` | Monjukli | 0.014 / 0.006 | 0.15 / 1 |
| | | Sarazm | 0.020 / 0.006 | 0.55 / 1 |
| | `main5` | Monjukli | 0.046 / 0.018 | 0.16 / 1 |
| | | Sarazm | 0.058 / 0.021 | 0.52 / 1 |

Simpler models without Tutkaul already fit the five genomes (`trio5`):

| Third source | EHG | CHG | Third source | Model p, all SNPs / transversions |
|---|---|---|---|---|
| Monjukli | 55 ± 1% | 22 ± 3% | 24 ± 3% | 0.19 / 0.98 |
| Sarazm | 49 ± 2% | 22 ± 3% | 29 ± 4% | 0.40 / 0.91 |
| Hajji Firuz | 57 ± 2% | 34 ± 3% | 9 ± 3% | < 0.000001 / 0.0004 (fails) |

## 2. Is there Aknashen-type ancestry?

T = EHG + CHG + Tutkaul + Monjukli + Aknashen.

| Target | Remove Monjukli | Remove Aknashen | Aknashen share |
|---|---|---|---|
| All five | 0.0002 / 0.001 | 0.008 / 1 | 10 ± 4% / 3 ± 6% |
| Berezhnovka (4) | 0.0001 / 0.0015 | 0.031 / 1 | 9 ± 4% / 1 ± 7% |
| PG2004 | 0.21 / 0.021 | 0.052 / 1 | 11 ± 6% / 1 ± 10% |

Without Tutkaul, Aknashen is not needed in any of the three (p ≥ 0.19). Aknashen and Hajji Firuz behave alike here, so this test cannot say which one a small southern share would come from.

## 3. By place and genome

T = EHG + CHG + Tutkaul + Monjukli + Hajji Firuz, and the same without Tutkaul.

| Target | Remove Monjukli | Remove Hajji Firuz | No Tutkaul: remove Monjukli | No Tutkaul: remove Hajji Firuz |
|---|---|---|---|---|
| Berezhnovka (4) | 0.0005 / 0.0006 | 0.033 / 1 | < 0.000001 / < 0.000001 | 0.60 / 0.44 |
| PG2004 | 0.24 / 0.012 | 0.090 / 1 | 0.005 / 0.016 | 0.30 / 0.25 |
| I22199 | 0.16 / 0.064 | 0.074 / 1 | 0.0001 / 0.00005 | 1 / 0.34 |
| I22200 | 0.012 / 0.012 | 0.12 / 1 | 0.00002 / 0.0004 | 0.32 / 1 |
| I22201 | 0.038 / 0.78 | 0.005 / 0.039 | 0.0000002 / 0.001 | 0.14 / 0.39 |
| I22202 | 0.009 / 0.036 | 1 / 0.13 | 0.0002 / 0.004 | 0.39 / 0.042 |

For I22202, the low p-value for removing Hajji Firuz comes with a negative Hajji Firuz share, so it is not evidence for that source. The first two rows use the `split5` f-statistics, the others `indiv5`.

All fits are in [expected/fits.csv](expected/fits.csv), including failures, and all nested tests are in [expected/nested.csv](expected/nested.csv).

## Reproduce it

Set up the software as in the [main README](../README.md#reproduce-it), then run from the top folder:

```bash
python bp5/verify_bp5.py quick
```

This refits all 396 models from the stored f-statistics. To rebuild the f-statistics from the public AADR genotypes first:

```bash
python bp5/verify_bp5.py full --aadr /path/to/v66.p1_1240K.aadr.patch.PUB
```

Both end with `REPRODUCED` if every χ² is within 0.05 and every defined weight within 0.005. `--parts trio5` runs one panel only.

The main README also shows [how to run one of these tests by hand](../README.md#nested-qpadm-step-by-step-on-the-command-line) with `qpAdm` alone.

## Samples

Aknashen is AADR group `Armenia_Aknashen_N`: I3931.AG.TW (Lazaridis et al. 2022, [doi:10.1126/science.abm4247](https://doi.org/10.1126/science.abm4247); this data version from Lazaridis et al. 2025, [doi:10.1038/s41586-024-08531-5](https://doi.org/10.1038/s41586-024-08531-5)) and NEO110.SG (Allentoft et al. 2024, [doi:10.1038/s41586-023-06865-0](https://doi.org/10.1038/s41586-023-06865-0)). Sarazm is I4290.AG and I4910.AG, as in [../sarazm](../sarazm/README.md). All other samples are in [../samples.csv](../samples.csv). Satsurblia and Tepe Abdul Hosein are on the right in every model.

## Limits

- **Transversions are about a fifth of the SNPs,** so p = 1 there is weaker evidence of absence than it looks. The estimated Hajji Firuz or Aknashen share in the five also falls to 2-3%, though.
- **Monjukli and Sarazm cannot be separated.** This supports a type of ancestry, not Monjukli specifically.
- **Single genomes are noisy.** On transversions, PG2004 gets a negative Tutkaul share (-12 ± 12%). NEO110 also has very low coverage (0.07x).
- **Many related tests** were run, with no correction for multiple testing.
