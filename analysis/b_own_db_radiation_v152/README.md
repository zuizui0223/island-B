# B v152 — directly recorded visitor niche differentiation among native congeners

Source acquisition [run 52547869297](https://github.com/zuizui0223/island-B/actions/runs/52547869297) passed both independent source jobs. Not a substitute for v151's global GloBI archive scan (still running when these results were produced), and not pooled with GloBI. Same original own-DB native/endemic status, GBIF climate centroids, trait ledgers and raster geography as v150.

## Original empirical source acquisition and exact geography

| Source | Positive site–species links (deduplicated) | Exact island links | Islands | Native species–island pairs | Also GBIF climate centroids |
|---|---:|---:|---:|---:|---:|
| EuPPollNet v1.3.0, 623,476 original events, 54 studies | 55,634 | 8,079 | 13 | 526 | 409 |
| Web of Life, 175 georeferenced networks (174 qualifying) | 33,402 | 7,037 | 18 | 390 | 259 |

EuPPollNet both original file hashes pinned; WOL source catalogue hash recorded. Source original positive links have exact plant and visitor species names (no genus-only, infraspecific or qualified name imputation), original source taxonomy and study/network/site identity. Encrypt the source summary for owner-local linkage. Source ZIP and authenticated inner seal verified; exact GSHHG polygon membership only. No private row or location exported. WOL network keys are not independent authenticated paper identifiers; sources may overlap in original studies. EuPPollNet Europe-only.

## Realized niche metric and actual overlap

Require at least two distinct taxonomically classified visitor species for each plant, and at least two native congeners documented at the very same source network/study site. Duplicate plant–visitor claims collapsed. Compare the same plant pairs for climatic centroid distance and visitor dissimilarity. For each plant pair, equal-weight sites within a study and then equal-weight studies. Taxonomic Sørensen dissimilarity; guild Jensen–Shannon distance; availability-adjusted *documentary* excess dissimilarity = (a*b/P minus observed shared visitors)/min(a,b), where P is the site-wide documented classified visitor species pool. Equal-availability null does NOT describe actual local abundance, visit preference or effective pollen transfer.

| Source | Co-survey island-genus rows | Islands | Pairs | Native species–island rows | Endemic species–island rows | Mean Sørensen | Mean excess | Mean guild JS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| EuPPollNet | 18 | 5 | 27 | 42 | 0 | .720 | -.175 | .384 |
| Web of Life | 14 | 4 | 16 | 30 | 1 | .787 | -.256 | .529 |

Observed pair differences are substantial but pairs share more visitors than the simple uniform documented visitor-pool null; this is descriptive and conditional on documentation, not an estimate of competition or selection. Both the >=3 visitor and three-congener sensitivity shrink coverage further. Reported pollination traits overlap with only 12 and 6 genus-island rows, respectively. Cross-sectional count and climate/realized-niche models must additionally pass the unchanged v150 minimum 200 rows, 30 islands, 15 geographic blocks, 20 genera; after repeat-genus and covariate gates only 9 rows/5 islands and 2 rows/2 islands remain for the primary sources. Both geographic models and independent nonfocal actual interaction driver fits are **unsupported**, not null effects. Do not claim realized niche differentiation drivers or geological oceanic island adaptation until adequate replicated support exists.

Scripts: `network_sources.py`, `match_source.py`, `fit_realized_niches.py`, `verify_realized.py`. Results: anonymous `results/realized_niches.json.gz`; source receipts and aggregate support serialized. CI tests metric arithmetic and source/coverage gates, refits only if empirical anonymous global moments exist. No A-repository/main changes.

## GloBI extension

After v151 completed, reran the co-site analysis with GloBI separately; the GloBI shared bibliography key and coordinate are only co-documented site evidence, not independently verified co-survey or independent publication. Within GloBI, 13 island-genus rows/4 islands, 32 congener pairs, 36 native species-island rows (one documented endemic); mean Sorensen .5763, uniform documented-pool excess -.3065, guild JS .3448. The same source-specific v152 gate still prevents geographic effect estimation. Original EuPPollNet/WOL results unchanged. `results/realized_niches_all_sources.json.gz` serializes all 15 source-specific panels. Source union at island level (not a shared survey) is separately tested in v153.
