# v164: reproductive assurance × island isolation and terrain

Exploratory continuation of v163, not a manuscript result or a causal estimate.
The dated v160.1 species carriers are fixed. Original source acquisition ran in
[Actions 52714224047](https://github.com/zuizui0223/island-B/actions/runs/52714224047);
artifact 18224174332. All locally consumed source file sizes and SHA-256 values
are verified against that receipt. The confidential owner-side native ledger
(in the existing v161 checkpoint: 150,531 species–island records, 425 islands)
and occurrence/trait carrier remain local. Only aggregate model moments,
coefficients and source counts are versioned.

## Source expansion

- [Quitian et al. 2026 original observations](https://doi.org/10.5281/zenodo.19221853):
  2,745 source rows, 318 deduplicated positive binomial-pair × named-island claims
  on four Ogasawara islands. Named-island mapping uses the UNESCO component points,
  not invented visit coordinates.
- [Magnolia bagging](https://doi.org/10.6084/m9.figshare.31856383.v1):
  54 fine bags vs 56 open controls; coarse bags and Tokyo garden excluded.
- [Lotus bagging and visits](https://doi.org/10.6084/m9.figshare.25559724.v1):
  60 excluded vs 60 controls; 3 explicitly named legitimate visitor species;
  other invertebrates aggregate is not a species.
- [Aslan et al. 2019](https://doi.org/10.1002/ajb2.1233): source paper Table 1,
  eight species; bagged/unmanipulated and unmanipulated/hand-supplemented means,
  reported UTM location. Original Dryad raw file access failed, so table means
  only, no reconstructed observations.
- EMLN at e66e8702910728358e71f7814d01afd3c7b00c30: 79 RDA files acquired,
  metadata-screened pollination/multiple networks; positive intralayer edges
  between verified species, exact original point containment. Source failures
  (six acquisition targets including blocked Dryad downloads and Psychotria)
  are retained in the output, without substitution.

New assays cover ten species, six exact native island-species joins (four with
supplementation) but only one new assay species on the frozen dated islands.
Actual native positive unique flower-visitor edges: 11,223 → 11,388 (+165);
97 extra edges on dated carrier islands. Respect the fixed v163 guild ontology:
unclassified partners are not counted as a new guild. Nonfocal network contexts
now qualify on 23 islands (21 previously), local exclusion on five islands,
local supplementation on six. All three measured locally overlap on only one
island before the repeated-genus gate, zero rows after it. No local global
moderation is estimable. No transplantation of evidence to local sites.

## Analysis and interpretation

Equal-island weighted genus fixed effects; paired standardized outcome
contrasts with two-way genus/spatial clustered intervals. Joint interactions
autonomous capacity × mainland gap, inter-island gap, within-island terrain
fragmentation, climate heterogeneity, with all lower order effects, area,
relief, neighboring area, biotic background, network and sampling coverage.
Same rows for baseline and interaction model. Separate local-only, mixed and
all-projected scopes. Projected reproductive outcomes are external documented
species-level measurements and projected network portfolios are not local
networks. Interactions are jointly standardized on common support; simple
slopes are descriptive model slopes, not separate estimates or significance
tests. Prespecified within-run Holm families: coordinate and seed axis joint
primary, other estimable interactions secondary, historical restriction separate.

In the projected coordinate carrier (1,411 genus-island rows, 78 islands, 7,253
species-island rows), assurance × within-island fragmentation contrast between
sampled split density and climate OU10 diffusion is −0.064 (95% CI −0.098
to −0.030, primary Holm p=0.0416); availability-relative OU10 contrast −0.182
(Holm p=0.0396). Seed axis relative OU10 contrast −0.196 (Holm p=0.00355).
Height axis OU10 contrast −0.069 (secondary Holm p≈1.5e-6). BM absolute
contrast in coordinate carrier is negative but does not survive primary Holm.
Other modifiers do not establish universal support. Lower terrain fragmentation
is consistent with stronger *relative* assurance association with split density
compared with climate centroid diffusion; no evidence of causal increased
speciation or an absence of climate niche expansion. The no-LGM-land-connection
restriction (fixed v163 projected context, 34 coordinate islands) has the same
negative contrast direction but no Holm-supported interactions. Potential
historical land connection is not geological oceanic origin.

The split-density outcome is a sampled lineage branching-density proxy, not
net speciation; BM and fixed-alpha OU10 quantify fitted climate centroid
diffusion, not niche breadth, adaptive radiation, or direction of expansion.
Present-day measurements are not ancestral traits. The next bottleneck is
**paired local assay coverage on dated carrier islands**, not just more raw
network rows. Keep Article A and main unchanged.

## Reproduction

Run `conditions.py --private ... --output ...` and
`historical.py --private ... --output ...` owner-side with original source receipt
and v161/v163 checkpoints, then combine anonymous JSON; concatenate gzip parts
and verify their SHA-256 in CI. CI re-estimates coefficients and paired contrasts
from anonymous cross-products and verifies Holm calculations. It does not have
access to the private species joins or clustered score matrix, so cannot
independently reproduce source matching or cluster standard errors.
