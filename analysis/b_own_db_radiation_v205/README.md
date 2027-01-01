# B v205 — distinct ecological and endemic accumulation responses

Article B independent analysis version; A's DB2 v09 adoption is not
changed or constrained. Native and outcome ledgers are frozen B carrier,
not newly extracted records. 51,881 native angiosperms / 425 islands /
150,531 incidences, 20,353 distinct positive island-plant-visitor links /
125 islands (v202). No new external observations in this version.
All private joins owner-side. No raw status, trait, occurrence or network
rows transferred to GitHub.

## Design
Rebuild genus-excluded observed guild FD (distinct identity pairwise
probability of different guilds), nonfocal same-guild backup and
equal-genus FD from latest B link set. FD is breadth of recorded visitor
guilds, not census or pollination effectiveness. Compare standardized
log endemic, nonendemic and total species counts, smoothed endemic odds,
realized climatic disparity and available separate floral/time-scaled
outcomes on identical genus-island sampled species sets within each panel.
Equal island weight, within-genus FE, geographically adjusted covariates
and observation effort, separate block and genus clustered CIs. Moderate
and strict thresholds fixed before fit; they are overlapping sensitivities.
Full and reduced controls use identical complete cases. Size-conditioned
panel adds log sampled native richness to compare composition/ecological
disparity, not causal mediating effect. True leave-region fits recalculate
weights, standardization and genus FE. Region FE are additional sensitivity
with limited within-region variation, not the primary estimand.
Historical and current visitor contexts swapped together on identical
eligible rows. Remoteness >=100 km is not geological oceanic status.
Distinct, fixed sampled splitting density and BM/fixed-OU time-scaled
scores are not historical speciation/evolutionary-rate estimates.

Contextual AF from v203 expanded 558 experimentally referenced species
(356 native matches; 170 islands have eligible five nonfocal species/
three genera), prior 476 species, exclusion/open 1101 species, pollen
deficit 658 species kept distinct. No local focal selfing attribution.
Context excludes focal genus; species assay values projected across native
range, not measured locally on every island. Assay common species values
preserved from previous source, so matched values equal by construction.
Common-FD-support AF models trim to intersection of weighted 10-90%
FD ranges in adjacent low/high half AF contexts. Refit standardized
interaction and regional effects on remaining species sets; not select
significant models. Actual observed within-island congener visitor
disparity calculated on exactly same observed native species set as
endemic counts, not conflated with larger climate species panel. Recorded
ITD (2671 taxa, 472 network visitor taxa) separate from coarse guild FD;
no estimated tongue.

## Main results
- Moderate climate 1,183 genus-island units / 42 islands / 272 genera /
  18 blocks, 6,900 species incidences incl. 491 endemic. Full FD slopes:
  endemic −0.289 [−0.503,−0.075]; nonendemic −0.008
  [−0.192,0.176]; smoothed endemic odds −0.182 [−0.315,−0.049];
  climate +0.169 [−0.091,0.429]. Direct paired endemic-minus-climate
  contrast −0.458 [−0.654,−0.263], genus interval [−0.713,−0.204].
  18/18 true block-deletion estimates negative; reduced −0.318
  [−0.449,−0.186]; size-conditioned −0.435 [−0.624,−0.246].
  Equal-genus FD −0.402 [−0.776,−0.029]. Old/new exact 39-island,
  1091-unit shared carrier −0.506 / −0.441, respectively.
  Thus relative response difference robust to refreshed visits and sampled
  richness; neither the direct climate slope nor endemic composition
  association is individually invariant across specifications.
- Strict 900 units / 27 islands / 16 blocks, 5,388 incidences including
  417 endemic. Full contrast −0.221 [−0.404,−0.039], genus
  [−0.432,−0.010]; 16/16 true deletions negative; size-conditioned
  −0.200 [−0.394,−0.006] (genus crosses zero); reduced uncertain.
  Moderate region-FE contrast −0.406 [−0.758,−0.054] (genus crosses
  zero); strict region-FE full imprecise. Remote-only reduced −0.151
  [−0.316,0.013]. Southern hemisphere insufficient (3 islands after
  repeated-genus fit); avoid universal all-oceanic-islands extrapolation.
- AF x fragmentation directly modifies the endemic-minus-climate
  contrast: expanded AF moderate full +0.167 [0.038,0.296], genus
  [0.009,0.324], 31 islands/1127 units; strict +0.274
  [0.163,0.386], genus [0.028,0.521], 24 islands/877 units.
  All 15/15 true block deletions positive for both thresholds. Common-FD-
  support reduced moderate +0.326 [0.208,0.444], genus [0.162,0.490],
  23 islands/781 units (endemic +0.131; climatic disparity −0.195);
  strict +0.507 [0.116,0.897], genus [0.126,0.887], 18 islands/654
  units (endemic −0.032; climatic disparity −0.539). Region-FE
  estimates positive but less precise; full common-support region
  models collinear. More fragmentation with stronger assurance appears
  to favor endemic accumulation RELATIVE TO niche disparity; not direct
  evidence of an increase in speciation.
- AF x FD itself: positive full global carrier, +0.570 moderate /
  +0.529 strict contrast, but sign reverses within common FD support
  (reduced −0.455 / −0.718). Thus not a stable universal mechanistic
  direction. The two interactions are different. Do not claim AF
  amplifies or dampens FD's relative effect everywhere.
- Direct visitor disparity panel moderate m2 87 units/24 islands,
  strict m2 84/21: inconsistent response contrast across thresholds.
  m3 full models under support threshold. Dated moderate joint
  split-minus-BM +0.003 [−0.112,0.118], split-minus-OU −0.032
  [−0.145,0.080]; no demonstrated rate difference. B v203 anchored
  visitor and v204 floral results retained as separate complementary
  observations, not promoted to same-species causal tests.

## Reproducibility
Run macro.py, geo.py, conditional.py, verify.py on private owner directory,
then pack.py. 366 locally numerically replayed fitted multi-outcome models
(208 macro, 144 geographic, 14 conditional). GitHub Actions replays 18
preselected design families' selected response columns and exact
paired contrasts (all full matrices retained privately), not raw joins.
No merge to main, Article A untouched. A separate manuscript can prioritize
the accumulation–niche response contrast and terrain × assurance
hypothesis without asserting adaptive radiation or causal speciation.
