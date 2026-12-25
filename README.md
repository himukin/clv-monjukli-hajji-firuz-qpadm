# Monjukli or Hajji Firuz ancestry on the Eneolithic Volga steppe: a nested qpAdm test

Khvalynsk and Berezhnovka-Progress carry ancestry beyond Eastern hunter-gatherers (EHG) and Caucasus hunter-gatherers (CHG). This repository tests whether that extra ancestry is better represented by **Monjukli-Depe** (Turkmenistan, Eneolithic, one genome) or **Hajji Firuz** (north-west Iran, Neolithic). It holds the sample lists, code, f-statistics and expected results needed to check the answer independently.

**Result.** Monjukli is favoured in both Volga groups. Hajji Firuz is not cleanly excluded, and the evidence for Khvalynsk is modest. This is an independent, exploratory analysis that has not been peer reviewed.

## The test

Fitted separately, both sources can pass qpAdm, so neither is excluded. The test therefore offers both at once and removes one at a time:

    full model    T = EHG + CHG + Tutkaul + Monjukli + Hajji Firuz
    without X     the same model with Monjukli, or Hajji Firuz, removed
    nested test   chi2(without X) - chi2(full), 1 degree of freedom

A low p-value means the model still needs that source. The right-hand (reference) populations are identical in every model. To run the test by hand, see [Nested qpAdm step by step](#nested-qpadm-step-by-step-on-the-command-line).

People are pooled by group because the two sources are genetically similar and one genome is usually too noisy to separate them. The single-genome results are included to show this.

## Results

p-value for removing each source, all SNPs / transversions only (main panel, Hajji Firuz = I4241 + I4349):

| Target | Remove Monjukli | Remove Hajji Firuz | Full-model p |
|---|---|---|---|
| Berezhnovka-Progress (5) | 0.005 / 0.001 | 0.007 / 1.0 | 0.85 / 0.92 |
| Khvalynsk (30) | 0.043 / 0.013 | 0.18 / 1.0 | 0.90 / 0.80 |
| Progress-Vonyuchka (2) | 1.0 / 0.37 | 0.00003 / 0.026 | 0.004 / 0.10 |

The same test on single genomes, against the pooled groups (all SNPs, Hajji Firuz = I2323 + I2328 + I4241, "needed" = nested p < 0.05):

| Group | Only Monjukli needed | Only Hajji Firuz needed | Neither clearly needed | Pooled p, removing Monjukli / Hajji Firuz |
|---|---|---|---|---|
| Khvalynsk (30) | 6 | 3 | 21 | 0.014 / 0.16 |
| Berezhnovka-Progress (5) | 2 | 1 | 2 | 0.001 / 0.010 |
| Progress-Vonyuchka (2) | 0 | 1 | 1 | 0.24 / 0.0004 |

All fits, including failures, are in [expected/fits.csv](expected/fits.csv).

## Follow-up with Sarazm

Monjukli is one genome, so the [sarazm](sarazm/README.md) folder repeats the test with Sarazm (Tajikistan, Chalcolithic, two genomes). Sarazm gives the same pattern in both Volga groups, and qpAdm cannot separate it from Monjukli. This supports an eastern Iranian-related source, but not Monjukli specifically. The folder has its own code, f-statistics and expected results.

## Follow-up with the five key genomes

The [bp5](bp5/README.md) folder leaves PG2001 and VJ1001 (the Progress-Vonyuchka target) out of every f-statistic and repeats the test on PG2004 and the four Berezhnovka genomes. The result is unchanged: they need an eastern source, Monjukli or Sarazm. Adding Aknashen as a source gives no firm sign of Anatolian-related ancestry from the south in these five.

## Reproduce it

Install ADMIXTOOLS 8.0.2 and numpy, for example with conda:

```bash
conda env create -f environment.yml && conda activate clv-qpadm
```

**Quick check, no genotypes needed.** Refits all 207 models from the f-statistics in `fstats/`:

```bash
python verify.py quick
```

**Full check from public genotypes.** Download the 1240K files (`.geno`, `.snp`, `.ind`) of the Allen Ancient DNA Resource, release v66.p1, from the [AADR Dataverse page](https://doi.org/10.7910/DVN/FFIDCW). This rebuilds every f-statistic and then refits the models:

```bash
python verify.py full --aadr /path/to/v66.p1_1240K.aadr.patch.PUB
```

The files used here have these MD5 checksums, the same as on Dataverse:

| File | MD5 |
|---|---|
| `v66.p1_1240K.aadr.patch.PUB.geno` (7.1 GB) | `5ea1d2675a271c81e55b8f8b08b3ff3b` |
| `v66.p1_1240K.aadr.patch.PUB.snp` | `50f66178fc81b8aa087cc4b135317e59` |
| `v66.p1_1240K.aadr.patch.PUB.ind` | `19a434ac954bcd10dbb8dba1d1188a09` |

Both commands write to a new folder, print the nested tests and compare every fit with `expected/fits.csv`. They end with `REPRODUCED` if every χ² is within 0.05 and every weight within 0.005. The quick check tests the model fitting only; the full check also tests how the f-statistics were made. `--parts main` runs just the first results table. On a busy 8-core Mac with 3 threads, the full check took about 30 minutes and the quick check takes a few minutes.

## Nested qpAdm step by step on the command line

The scripts above only automate this. The test itself needs nothing beyond `qpAdm` from ADMIXTOOLS.

**What it asks.** An ordinary qpAdm p-value asks whether a model fits. A nested test asks whether one source is really needed. You fit the full model, fit it again with one source removed and everything else unchanged, and compare the misfit (χ²). With one source removed, the rise in χ² is tested on 1 degree of freedom: a rise above 3.84 gives p < 0.05, and above 10.83 gives p < 0.001.

The two p-values read in opposite directions:

| p-value | Low means |
|---|---|
| Ordinary model p | The model is rejected |
| Nested p | The removed source is needed |

The example is the first result in [bp5](bp5/README.md#1-five-genomes-pooled): the five Berezhnovka-Progress genomes on all SNPs. Run each step from the top folder of this repository, with the software installed as in [Reproduce it](#reproduce-it).

**1. Write the input files.** The left list has the target first, then the sources. The right list has the reference populations.

```bash
mkdir -p out_by_hand
gunzip -c bp5/fstats/trio5_ALL.fs.gz > out_by_hand/trio5_ALL.fs
printf '%s\n' BP EHG CHG TTK Mon Haj > out_by_hand/full.left
printf '%s\n' Mbuti Ust Tian WHG Anat Nat Sat WSHG AG3 TAH Onge > out_by_hand/all.right
cat > out_by_hand/full.par <<'EOF'
fstatsname: out_by_hand/trio5_ALL.fs
popleft: out_by_hand/full.left
popright: out_by_hand/all.right
inbreed: NO
details: YES
seed: 100013
EOF
```

**2. Fit the full model.** This takes a few seconds.

```bash
qpAdm -p out_by_hand/full.par > out_by_hand/full.out
grep -E 'fixed pat|^ +[01]{5} |best pat' out_by_hand/full.out
```

**3. Read the table.** qpAdm also tries every smaller model. Each digit in the pattern is a source, in the order of the left list, and `1` means it was removed. These are the lines that matter here (the weights are left out):

```text
fixed pat  wt  dof     chisq       tail prob
    00000   0    6     3.255        0.776213     full model
    00001   1    7    10.281        0.173225     without Hajji Firuz
    00010   1    7    14.803       0.0386073     without Monjukli
best pat:  00001  0.173225  chi(nested):  7.025  p-value for nested model:  0.00803606
```

The `best pat` lines already give a nested p-value, but only for the best model with each number of sources. Here that covers removing Hajji Firuz, not Monjukli.

**4. Work out the nested p-value for any other source.** Subtract the two χ² values. For Monjukli, 14.803 - 3.255 = 11.548:

```bash
python -c "from math import erfc, sqrt; print(erfc(sqrt(11.548 / 2)))"
```

This prints about 0.0007, so Monjukli is needed. The formula is for removing one source only. If the χ² does not rise, the p-value is 1.

**5. Match the published values.** The results in this repository come from fitting each smaller model in its own run. qpAdm then re-estimates its covariance, so the numbers differ slightly from the table above. To do the same for Monjukli:

```bash
grep -v '^Mon$' out_by_hand/full.left > out_by_hand/no_Mon.left
sed 's/full.left/no_Mon.left/' out_by_hand/full.par > out_by_hand/no_Mon.par
qpAdm -p out_by_hand/no_Mon.par > out_by_hand/no_Mon.out
grep '^f4rank: *4' out_by_hand/full.out
grep '^f4rank: *3' out_by_hand/no_Mon.out
```

Use the f4rank that is one less than the number of sources: 4 for the full model, 3 with one source removed. The `chisq` values are 3.255 and 14.389, a rise of 11.134, which gives the published p = 0.0008.

**Before trusting a nested p-value**

- Use the same f-statistics file and the same right-hand populations in both models.
- Check that the full model fits and has no clearly negative weights.
- Remember that "needed" means needed given these sources and references. It points to a type of ancestry, not to descent from one site.
- Look for results that hold in several panels and on transversions. Here Monjukli does (p = 0.0004 on transversions) and Hajji Firuz does not (p = 1).

To run it on transversions, replace `trio5_ALL` with `trio5_TV` everywhere in step 1.

## Samples and settings

[samples.csv](samples.csv) lists every genome with its AADR ID, role, group, site, date and source publication.

| Role | Label | Genomes |
|---|---|---|
| Target | `BP` Berezhnovka-Progress | I22199, I22200, I22201, I22202, PG2004 |
| Target | `KhvAll` Khvalynsk | 30: 28 from the Khvalynsk cemeteries, I20188 (Saratov) and I6908 (Lebyazhinka) |
| Target | `PV` Progress-Vonyuchka | PG2001, VJ1001 |
| Source | `EHG` | I0061, I0211 |
| Source | `CHG` | Kotias KK1 |
| Source | `TTK` | Tutkaul TTK001 |
| Source | `Mon` | Monjukli-Depe NEO310 |
| Source | `Haj` | I4241, I4349 (main); I2323, I2328, I4241 (sensitivity, `trio`) |
| Right | | Mbuti, Ust'-Ishim, Tianyuan, WHG (Villabruna), Anatolia N, Natufian, Satsurblia, West Siberian HG, Afontova Gora 3, Tepe Abdul Hosein, Onge |

Because Kotias stands for CHG on the left, Satsurblia and Tepe Abdul Hosein are both on the right in every model. The `trio` panel also carries Ganj Dareh, Wezmeh, Seh Gabi and Sarazm when its f-statistics are estimated. None of them is used in the main models.

- 1,150,639 autosomal 1240K SNPs; 228,560 transversions
- qpfstats with `allsnps: YES`, `inbreed: NO`, `blgsize: 0.05`, base population Mbuti
- qpAdm with `inbreed: NO`, `seed: 100013`

## Limits

- **Exploratory.** The nested test was added after earlier fits had been seen, and p-values are not corrected for multiple testing.
- **It depends on Tutkaul.** Without it, Monjukli is strongly needed in both Volga groups (p ≤ 0.00001) and Hajji Firuz is not.
- **Nested p-values are approximate.** qpAdm re-estimates its covariance for each model, so a full model can have a slightly higher χ² than a reduced one. Those cases are reported as p = 1.
- **Progress-Vonyuchka has no good model on all SNPs,** so its preference for Hajji Firuz is weak evidence.
- **Monjukli is one genome,** and it can itself be modelled with some Hajji Firuz ancestry. [Sarazm fits equally well](sarazm/README.md), and other untested sources may too.
- **This favours a type of ancestry.** It does not show a migration from Monjukli-Depe, that every person had this ancestry, or anything about language.

## Data and citation

No individual genotypes are included. `fstats/` holds f-statistics: group averages, and one-genome versions for the 37 published ancient targets. The genotypes come from the [AADR](https://doi.org/10.7910/DVN/FFIDCW). If you use this, please cite the AADR, the original publications listed in `samples.csv` and [ADMIXTOOLS](https://github.com/DReichLab/AdmixTools).

## Licence

This repository is released under the [MIT licence](LICENSE). The AADR genotypes it is built from are published separately under CC0 1.0.
