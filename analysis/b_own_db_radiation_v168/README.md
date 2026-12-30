# v168 — Context-dependent reproductive assurance and diversity/dispersion contrasts

This extension of v167 uses the existing owner-authorized island flora, dated-tree,
coordinate, and environment panels. It is a macroecological comparison, not a
species-level local pollinator exclusion experiment or a causal diversification estimate.

## Data and design

- Public source acquisition workflow: run 52735837687. Original Razanajatovo et al.
  2016 supplement, [NCBI OA S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC5095580.1/ncomms13313-s2.xlsx),
  SHA256 cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0.
  1,752 taxa in the workbook; usable fruit-set AF: 834 species (872 rows),
  seed-per-flower AF: 281 species (285 rows). Keep endpoints distinct. Rodger
  overlap: 382 fruit (rho=.917), 116 seed (rho=.793). Underlying publications
  can overlap, so agreement is not independent replication.
- Rank fruit and seed endpoints separately, average within the 2016 source first,
  and then average source ranks with the existing Rodger data, exact binomial
  species names only. 1,567 species in the pooled source, 425 matching native
  ledger species (3,587 island-species records); 254 islands support a nonfocal
  context measure. Sources do not identify the local experimental geography.
- Assurance context is projected from other native plants excluding the focal genus,
  not a measurement of the focal lineage or the island population.
- Inherit exact v167 response rosters; pair standardized outcomes directly:
  observed native congeneric accumulation, absolute climate dispersion, climate
  dispersion relative to available island climate spread; dated split-density and
  existing BM/OU quantities; functional dispersion on trait-complete rosters.
  Full status ledger endemic/native counts are tested separately, not interpreted
  as observed diversification rates. Control existing geographic/environmental
  covariates and age where available, island weighting and clustered uncertainty.
- Test assurance interactions with external/internal isolation, terrain fragmentation,
  environmental heterogeneity and projected visitor guild diversity; also examine
  visitor richness, nonfocal plant animal-pollination fraction, and pollen adequacy.
  These biotic measures are not measurements of local interaction network
  completeness. Additive and interaction fits use identical support per protocol.
- Decompose the v167 guild-covered cohort by fixing shared keys, then examine
  nonshared keys; test previously unused islands and spatial folds. No inference
  assumes independence of overlapping source protocols or nearby islands.

## Results

The 95-island coordinate panel has 1,547 island-genus observations, 296 genera,
42 blocks, and 7,977 exact-roster species-island rows (431 endemic rows).
Pooled assurance rank does not reproduce the general positive species/climate
contrast; dated split-density minus BM (-.056, Holm p=1) and OU (-.067, p=1).
The v167 62-island guild-covered direction is not reproduced on the nonshared
groups. On 757 shared keys, the coordinate-only and guild-roster directions are
similar but uncertainty differs; this does not establish a selection mechanism.

The all-endpoint rank x within-island fragmentation interaction on the native
accumulation minus *relative* climate disparity contrast is negative
(beta=-.174, Holm p=.00003734). Component slopes are -.073 (accumulation),
+.101 (relative climate disparity), neither significant alone after correction.
At low, mean and high standardized fragmentation, contrast simple slopes are
+.061 (CI -.180,.302), -.101 (-.314,.113), -.263 (-.460,-.066), respectively.
Fruit-only rank gives -.172 (Holm p=.0005424); curated source union -.181
(p=.00003897). These are consistency checks, not independent replication.
Absolute climate contrast is weaker (-.128, Holm p=.0793); dated rates and
functional outcomes do not support transferring this conclusion to evolution rates.
Spatial-fold contrast MSE gains: positive on 4/5 folds for the relative
contrast when adding the interaction block (mean gain .105).
This is a relative association, not proof of absolute niche expansion.

Separate status-ledger analysis: original fruit-set AF x external isolation
predicts endemic relative to native counts (190 islands, 111,542 status-known
species-island records; contrast +.074, Holm p=.03145); not consistent across
all pooled ranks. No robust general interaction with visitor diversity or
other biotic proxies. Functional rosters (guild 67, height 72, seed mass 75
islands) do not yield a corrected assurance contrast supporting a common rule.

Held-island transfer: 77 evaluable novel island-genus observations, on previously
unused islands and known genera; pooled additive/moderation predictors improve
raw climate-contrast prediction but not all dated contrasts. A prediction gain
does not establish a universally positive coefficient. Small held panel.

## Reproduction boundary

With the owner-authorized v161/v166/v167 inputs and the acquired zip in PRIVATE:
```bash
python analysis/b_own_db_radiation_v168/breeding_sources.py --private PRIVATE
python analysis/b_own_db_radiation_v168/original_sources.py --private PRIVATE
python analysis/b_own_db_radiation_v168/fit_context.py --private PRIVATE --output v168_fit.json
python analysis/b_own_db_radiation_v168/fit_original.py --private PRIVATE --previous v168_fit.json --output v168_full.json
```
The public aggregate archive contains support counts, anonymous pooled regression
moments, coefficients, contrasts, inference and held-fold summaries, not raw
species/coordinates. GitHub Actions reconstructs the gzip with SHA256 verification
and independently rechecks 78 panels (74 fitted), 10,214 slopes, 3,091 contrasts,
2,365 cluster-SE/p checks and 7,149 Holm tests. The raw DB joins and held-fold
prediction are owner-side computations; the CI does not rerun them from source.
No changes to main or Article A.
