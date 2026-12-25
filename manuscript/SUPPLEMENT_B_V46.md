# Supporting Information

Companion to *Rare floral neighbourhoods on islands: random thinning and a tropical genus-associated excess*. Design details and sensitivity results accompany the three main questions. Full numerical evidence and exploratory analyses are preserved separately for reproducibility; reported values are unchanged.

## 1. Reference and coverage estimands

The main reference is restricted to 2,234 species with three directly documented single-state floral axes (colour, form, symmetry) and 100 recorded profiles. The nominal-diversity cohort requires 30 characterized species on both island and comparison side; the 928 island-eligible and 926 source-comparable counts must not be interchanged. Later equal-genus, focal-name-excluded designs use their own fixed eligibility masks. Table S1 reproduces the reported regional nominal-diversity denominator audit. The original concentration statistic and older two-axis analyses have separate definitions; they are preserved in the detailed evidence appendix, not treated as synonyms for the three-axis coverage measure.

For a reference profile r, define Hamming distance as the number of differing axes. A radius-zero hit is an exact combination; radius one includes both exact and one-axis-different combinations. Write P_d for the expected probability of at least one hit at radius d. The neighborhood-only increment P_1 − P_0 is the probability of a radius-one hit without any exact hit; it is not a count of neighboring profiles or ecological functional redundancy.

For G eligible genera, let h_g(r,d) be the fraction of characterized species in genus g matching within radius d and q_g = 1 − h_g. A uniformly selected n-subset of genera, with one independently sampled species per genus, yields P_d = 1 − e_n(q_1,…,q_G)/C(G,n). The elementary symmetric polynomial can be computed by D[0] = 1, D[k>0] = 0; for each q_g update D[k] ← D[k] + q_g D[k−1] in descending k, then divide D[n] by C(G,n). Averaging over the 29 species-defined rare or 37 genus-defined rare profiles gives the corresponding rare coverage. Common bins are 25 and 11 profiles, respectively (counts ≥26); rare bins use counts ≤2. The realized-k adjustment uses a uniform k-profile-centre reference, with two 1,000-draw seeds in the refined calculation. Absolute rare-only and adjusted rare-minus-common endpoints are distinct.

The following full reported-precision tables preserve both rarity conventions, both radii, genus counts, origins and cluster weightings. Effect units are percentage points. The older support convention and the later stricter 30/10/10 gate remain distinct; † marks failure of the stricter gate. NA means not estimable, not zero.

**Table S1.** Original carrier and source eligibility.

| Region | Island eligible | Source comparable | Regional spatial-block count in report |
|---|---:|---:|---:|
| Northern midlatitude | 743 | 743 | 53 |
| Northern high latitude | 53 | 53 | 7 |
| Tropical | 106 | 106 | 42 |
| Southern extratropical | 26 | 24 | 13 |
| Total | 928 | 926 | Not additive as an independent-sample claim |

**Table S2.** Rare-profile coverage and geometry.

| Region / scope / n | Islands / blocks / sources | Species radius 0 | Species radius 1 | Genera radius 0 | Genera radius 1 |
|---|---|---|---|---|---|
| North broad 10 | 742/52/65 | −.190 [−.840,.501] / −.514 [−1.019,.005] | −1.769 [−3.130,−.487] / −1.652 [−2.699,−.589] | +.502 [−.864,1.843] / +.715 [−.393,1.785] | −3.203 [−4.864,−1.631] / −2.344 [−3.691,−1.003] |
| North broad 15 | 742/52/65 | +.013 [−.952,.942] / −.565 [−1.336,.213] | −2.627 [−4.244,−1.089] / −2.442 [−3.791,−1.123] | +1.209 [−.631,3.038] / +1.142 [−.312,2.699] | −3.666 [−5.218,−2.184] / −2.931 [−4.296,−1.623] |
| Tropical broad 10 | 106/42/36 | −.975 [−1.645,−.309] / −.932 [−1.743,−.132] | −3.091 [−4.673,−1.481] / −3.153 [−4.759,−1.458] | −4.980 [−6.521,−3.412] / −4.963 [−6.702,−3.001] | −3.034 [−4.302,−1.780] / −3.075 [−4.549,−1.661] |
| Tropical broad 15 | 106/42/36 | −.888 [−1.833,.063] / −.910 [−2.078,.146] | −3.456 [−5.011,−1.680] / −3.454 [−5.131,−1.723] | −6.003 [−8.107,−3.989] / −6.105 [−8.455,−3.733] | −3.594 [−4.986,−2.243] / −3.555 [−5.069,−1.981] |
| South broad 10† | 26/13/11 | −.123 [−1.475,1.197] / −.452 [−1.754,.869] | −.746 [−3.083,1.535] / −.816 [−3.103,1.456] | +1.033 [−1.614,4.074] / +.808 [−2.890,4.748] | −.349 [−2.044,1.601] / −1.366 [−3.212,.475] |
| South broad 15† | 26/13/11 | +.700 [−1.154,2.777] / +.139 [−1.865,2.236] | −1.205 [−3.824,1.406] / −1.267 [−3.735,1.136] | +2.829 [−1.105,7.647] / +2.395 [−2.406,8.309] | −1.141 [−3.521,1.069] / −2.241 [−4.492,.022] |
| North native 10 | 67/16/23 | +.694 [−.303,1.706] / +.707 [−.173,1.553] | +2.019 [−.117,4.143] / +2.156 [.330,3.900] | +2.337 [−.105,4.690] / +2.930 [1.073,4.721] | −.666 [−2.800,1.374] / +.118 [−1.663,1.922] |
| North native 15 | 67/16/23 | +1.165 [−.216,2.491] / +1.238 [.070,2.378] | +1.459 [−.918,3.866] / +1.767 [−.389,3.881] | +3.655 [.418,6.955] / +4.443 [1.930,7.015] | −.773 [−2.762,1.217] / −.072 [−2.067,1.833] |
| Tropical native 10† | 17/10/9 | −.506 [−2.366,1.412] / −.511 [−2.442,1.423] | −1.250 [−4.321,1.707] / −2.318 [−5.289,.179] | −5.393 [−9.031,−1.129] / −5.486 [−9.869,−.792] | −3.446 [−6.030,−.866] / −4.078 [−7.008,−1.144] |
| Tropical native 15† | 17/10/9 | −.303 [−3.069,2.474] / −.198 [−2.826,2.404] | −.858 [−4.395,2.418] / −1.757 [−5.207,1.214] | −6.489 [−11.128,−1.195] / −6.220 [−11.408,−.278] | −2.678 [−5.560,.097] / −3.156 [−6.354,.068] |
| North high broad 10 and 15† | 53/7/3 | NA | NA | NA | NA |
| South native 10 and 15† | 3/3/2 | NA | NA | NA | NA |

**Table S3.** Rare-profile coverage and geometry.

| Region / definition | Rare block | Rare source | Common block | Common source |
|---|---|---|---|---|
| North species r0 | +.208 [−.015,.441] | +.208 [.001,.415] | +.195 [−.695,1.112] | +.773 [.072,1.471] |
| North species r1 | −3.273 [−5.015,−1.644] | −3.027 [−4.581,−1.577] | −.594 [−1.164,−.037] | −.550 [−1.104,.020] |
| North genera r0 | +.456 [.258,.670] | +.460 [.276,.632] | −.752 [−2.613,1.115] | −.683 [−2.128,.796] |
| North genera r1 | −3.040 [−4.586,−1.469] | −2.843 [−4.307,−1.333] | +.722 [.130,1.292] | +.149 [−.372,.694] |
| Tropical species r0 | −.309 [−.783,.102] | −.331 [−.845,.175] | +.579 [−.201,1.335] | +.579 [−.331,1.488] |
| Tropical species r1 | −3.339 [−4.997,−1.736] | −3.171 [−4.855,−1.488] | +.267 [−.150,.685] | +.400 [−.266,1.054] |
| Tropical genera r0 | +.036 [−.316,.393] | +.058 [−.337,.447] | +6.039 [4.189,7.858] | +6.163 [3.908,8.197] |
| Tropical genera r1 | −3.929 [−5.426,−2.373] | −3.736 [−5.215,−2.204] | −.155 [−.548,.172] | −.042 [−.419,.288] |

## 2. Prospective test, alternative donors and flower-form coding

For the same cohort, U samples n genus identities independently from each full roster, while M samples n identities from their intersection and then samples species independently on the two sides. Both arms preserve n, realized-k adjusted score and the 40-draw/399-reference-null specification. At five genera, the planned primary uses a two-region Holm family and requires positive block-equal and first-source-equal intervals. Both primary slots failed. Eight-genus, native and alternative-reference comparisons are sensitivities, not substitutes or independent replications. The following table retains every reported primary and sensitivity slot, in the original fractional coverage units.

Reusing the same eligible islands for each paired comparison distinguishes donor-definition effects from a change in cohort. The nearest-only reference frequently lacks adequate shared-genus support in the tropics. Tables reproduce the reported paired and joint-region results, including NA, and the donor-side component accounting. All effects in the source tables are percentage points; intervals are the conditional cluster-bootstrap intervals, not equivalence tests.

The temporary coding of 67 composite-head alternatives (51 previously placed in a residual form category and 16 tubular) is a sensitivity, not a correction to underlying data. Both fixed rarity bins and bins re-estimated after recoding were examined in the 927 matched 15-genus island–donor slots. The northern and tropical adjusted radius-one contrasts remain negative. The primary same-five-genus test fails in both regions, regardless of the post-result eight-genus and donor sensitivities.

**Table S4.** Prospective same-genus-identity comparison.

| Scope | Region | n genera | parent / matched islands | blocks / sources | U (block) | M (block) | M−U (block, 95% CI) | M−U (source, 95% CI) | primary Holm |
|---|---|---:|---:|---:|---:|---:|---|---|---:|
| broad | North midlatitude | 5 | 736 / 733 | 50 / 63 | −0.008273 | −0.009009 | −0.000736 [−0.014976, 0.013030] | −0.001358 [−0.013887, 0.010832] | 0.5725 |
| broad | Tropical | 5 | 106 / 81 | 33 / 30 | −0.015548 | +0.005014 | +0.020562 [−0.002948, 0.042423] | +0.025391 [−0.003472, 0.049424] | 0.064 |
| broad | North midlatitude | 8 | 736 / 714 | 46 / 57 | −0.005559 | −0.013407 | −0.007848 [−0.023869, 0.008223] | −0.002791 [−0.015911, 0.010883] | sensitivity |
| broad | Tropical | 8 | 106 / 50 | 21 / 19 | −0.036576 | +0.009939 | +0.046514 [0.013000, 0.077982] | +0.049813 [0.011049, 0.090034] | sensitivity |
| literal source-native | North midlatitude | 5 | 67 / 67 | 16 / 23 | +0.022717 | −0.002520 | −0.025236 [−0.042676, −0.010377] | −0.025513 [−0.039385, −0.011881] | sensitivity |
| literal source-native | Tropical | 5 | 17 / 14 | 8 / 7 | — | — | nonestimable | nonestimable | sensitivity |
| literal source-native | North midlatitude | 8 | 67 / 66 | 15 / 22 | +0.004300 | −0.004377 | −0.008677 [−0.027003, 0.009890] | −0.018284 [−0.035262, −0.001340] | sensitivity |
| literal source-native | Tropical | 8 | 17 / 5 | 3 / 3 | — | — | nonestimable | nonestimable | sensitivity |

**Table S5.** Alternative mainland references.

| Scope / region | n | Alternative | N / blocks / sources | Pooled block | Alternative block | Paired difference block | Pooled source | Alternative source | Paired difference source |
|---|---:|---|---|---|---|---|---|---|---|
| Broad north | 5 | nearest | 627/39/48 | −.724 [−2.235,.826] | +.649 [−.879,2.251] | +1.373 [.417,2.383] | −.073 [−1.448,1.360] | +.707 [−.439,1.972] | +.781 [−.155,1.712] |
| Broad tropics | 5 | nearest | 29/15/11 | NA | NA | NA | NA | NA | NA |
| Broad north | 5 | omit | 731/49/62 | −.268 [−1.475,.960] | −.056 [−1.329,1.203] | +.212 [.010,.446] | −.034 [−1.196,1.129] | +.196 [−1.065,1.564] | +.229 [−.046,.587] |
| Broad tropics | 5 | omit | 78/30/28 | +2.454 [.089,4.543] | +2.292 [−.032,4.455] | −.162 [−.443,.124] | +2.933 [.273,5.308] | +2.816 [.164,5.425] | −.117 [−.434,.218] |
| Broad north | 8 | nearest | 598/35/44 | −.788 [−2.310,.781] | +.816 [−.859,2.715] | +1.604 [.546,2.789] | −.305 [−1.593,1.078] | +.668 [−.628,1.959] | +.974 [−.169,2.172] |
| Broad tropics | 8 | nearest | 7/4/4 | NA | NA | NA | NA | NA | NA |
| Broad north | 8 | omit | 713/46/57 | −.747 [−2.307,.776] | −.637 [−2.295,1.069] | +.110 [−.065,.296] | −.349 [−1.700,.960] | −.319 [−1.802,1.034] | +.030 [−.138,.181] |
| Broad tropics | 8 | omit | 46/21/19 | +3.965 [.798,7.247] | +4.053 [.865,7.315] | +.088 [−.429,.790] | +4.573 [.506,8.206] | +4.797 [.535,8.546] | +.224 [−.342,.963] |
| Literal native north | 5 | nearest | 44/13/20 | −1.879 [−3.368,−.422] | −1.510 [−3.470,1.286] | +.368 [−1.362,2.348] | −2.283 [−3.568,−1.010] | −1.675 [−3.995,.744] | +.609 [−1.662,2.733] |
| Literal native tropics | 5 | nearest | 3/2/2 | NA | NA | NA | NA | NA | NA |
| Literal native north | 5 | omit | 66/16/23 | −2.188 [−3.476,−.811] | −2.238 [−3.493,−.971] | −.050 [−.305,.153] | −2.489 [−3.655,−1.305] | −2.511 [−3.699,−1.321] | −.022 [−.209,.133] |
| Literal native tropics | 5 | omit | 14/8/7 | NA | NA | NA | NA | NA | NA |
| Literal native north | 8 | nearest | 30/11/16 | −2.800 [−4.561,−.907] | −2.549 [−4.110,−.961] | +.251 [−1.291,1.834] | −3.474 [−5.156,−1.689] | −1.849 [−3.983,.494] | +1.625 [−.155,3.665] |
| Literal native tropics | 8 | nearest | 0/0/0 | NA | NA | NA | NA | NA | NA |
| Literal native north | 8 | omit | 65/15/22 | −2.117 [−4.023,−.256] | −2.151 [−3.885,−.212] | −.033 [−.348,.198] | −2.544 [−4.165,−.832] | −2.541 [−4.162,−.999] | +.002 [−.223,.176] |
| Literal native tropics | 8 | omit | 5/3/3 | NA | NA | NA | NA | NA | NA |

**Table S6.** Alternative mainland references.

| n | Reference / cohort | Block | Original-first-source |
|---|---|---|---|
| 5 | pooled full | +2.328 [−.249,4.841] | +2.691 [−.188,5.460] |
| 5 | nearest pooled common | NA | NA |
| 5 | nearest alternative common | NA | NA |
| 5 | nearest paired difference | NA | NA |
| 5 | omit pooled common | +2.722 [.014,5.157] | +2.967 [.021,5.611] |
| 5 | omit alternative common | +2.348 [−.270,4.926] | +2.620 [−.395,5.530] |
| 5 | omit paired difference | −.374 [−.733,−.037] | −.346 [−.815,.091] |
| 8 | pooled full | +4.672 [1.130,8.295] | +4.873 [.669,9.100] |
| 8 | nearest pooled common | NA | NA |
| 8 | nearest alternative common | NA | NA |
| 8 | nearest paired difference | NA | NA |
| 8 | omit pooled common | +4.712 [1.252,8.265] | +4.922 [.462,8.871] |
| 8 | omit alternative common | +4.690 [.901,8.364] | +5.116 [.654,9.231] |
| 8 | omit paired difference | −.021 [−.576,.645] | +.194 [−.431,.949] |

**Table S7.** Alternative mainland references.

| Metric | Pool5 block | Pool5 source | Rank2–5 block | Rank2–5 source |
|---|---|---|---|---|
| Island rare shift | −2.314 [−4.925,.357] | −1.099 [−4.163,2.245] | −3.008 [−5.528,−.333] | −1.881 [−5.081,1.326] |
| Island common shift | −.017 [−2.715,2.474] | −.089 [−2.854,2.408] | −.260 [−2.948,2.216] | −.311 [−3.192,2.361] |
| Donor rare shift | −3.308 [−5.629,−1.095] | −2.739 [−5.162,−.445] | −3.883 [−6.022,−1.741] | −3.491 [−5.723,−1.278] |
| Donor common shift | +2.979 [.508,5.619] | +2.851 [.307,5.470] | +2.920 [.313,5.630] | +2.856 [.345,5.510] |
| Net rare shift | +.994 [−1.301,3.184] | +1.640 [−1.612,4.424] | +.875 [−1.317,3.136] | +1.610 [−1.672,4.473] |
| Net common shift | −2.996 [−5.287,−.686] | −2.941 [−5.380,−.601] | −3.180 [−5.506,−.848] | −3.167 [−5.788,−.583] |
| U adjusted gap | −3.282 [−4.979,−1.601] | −3.585 [−5.680,−1.492] | −2.942 [−4.538,−1.203] | −3.331 [−5.257,−1.278] |
| M adjusted gap | +.683 [−1.694,3.233] | +.988 [−1.886,3.848] | +1.110 [−1.432,3.859] | +1.466 [−1.613,4.634] |

**Table S8.** Adjusted rare-minus-common island-minus-donor score, by rarity definition, radius, and cluster weighting, for the three coding/bin scenarios. Values are percentage points [conditional 95% cluster bootstrap interval]. Radius zero is exact and radius one includes at most one categorical mismatch. Block and source indicate the alternative block-equal and first-source-equal summaries. The northern high-latitude slot is nonestimable as described above. Source: rounded aggregate.

| Region | Rarity | Radius | Cluster | Frozen | Head, fixed bins | Head, re-estimated bins |
| --- | --- | --- | --- | --- | --- | --- |
| Tropical | Species | 0 | Block | -0.888 [-1.833, 0.063] | -0.155 [-1.137, 0.814] | -0.948 [-1.770, -0.131] |
| Tropical | Species | 0 | Source | -0.910 [-2.078, 0.146] | -0.205 [-1.426, 0.870] | -0.843 [-1.800, -0.004] |
| Tropical | Species | 1 | Block | -3.456 [-5.011, -1.680] | -3.275 [-4.797, -1.525] | -3.484 [-5.078, -1.660] |
| Tropical | Species | 1 | Source | -3.454 [-5.131, -1.723] | -3.246 [-4.934, -1.559] | -3.451 [-5.216, -1.650] |
| Tropical | Genus | 0 | Block | -6.003 [-8.107, -3.989] | -5.582 [-7.797, -3.524] | -5.802 [-7.924, -3.839] |
| Tropical | Genus | 0 | Source | -6.105 [-8.455, -3.733] | -5.629 [-8.070, -3.192] | -5.821 [-8.165, -3.497] |
| Tropical | Genus | 1 | Block | -3.594 [-4.986, -2.243] | -3.422 [-4.789, -2.068] | -3.568 [-4.982, -2.163] |
| Tropical | Genus | 1 | Source | -3.555 [-5.069, -1.981] | -3.357 [-4.873, -1.749] | -3.503 [-5.064, -1.865] |
| Northern midlatitude | Species | 0 | Block | 0.013 [-0.952, 0.942] | 1.289 [0.249, 2.344] | -0.120 [-1.073, 0.767] |
| Northern midlatitude | Species | 0 | Source | -0.565 [-1.336, 0.213] | 0.970 [0.119, 1.820] | -0.698 [-1.467, 0.045] |
| Northern midlatitude | Species | 1 | Block | -2.627 [-4.244, -1.089] | -2.382 [-3.812, -0.967] | -2.583 [-4.061, -1.102] |
| Northern midlatitude | Species | 1 | Source | -2.442 [-3.791, -1.123] | -2.245 [-3.465, -1.039] | -2.547 [-3.808, -1.300] |
| Northern midlatitude | Genus | 0 | Block | 1.209 [-0.631, 3.038] | 2.170 [0.343, 4.188] | 1.670 [-0.123, 3.610] |
| Northern midlatitude | Genus | 0 | Source | 1.142 [-0.312, 2.699] | 2.426 [0.775, 4.229] | 1.775 [0.225, 3.495] |
| Northern midlatitude | Genus | 1 | Block | -3.666 [-5.218, -2.184] | -3.513 [-4.982, -2.068] | -3.612 [-5.118, -2.170] |
| Northern midlatitude | Genus | 1 | Source | -2.931 [-4.296, -1.623] | -2.991 [-4.266, -1.739] | -3.132 [-4.429, -1.847] |
| Southern extratropical | Species | 0 | Block | 0.700 [-1.154, 2.777] | 4.874 [2.884, 7.170] | -0.796 [-2.335, 0.865] |
| Southern extratropical | Species | 0 | Source | 0.139 [-1.865, 2.236] | 4.139 [2.234, 6.333] | -1.325 [-3.051, 0.476] |
| Southern extratropical | Species | 1 | Block | -1.205 [-3.824, 1.406] | -0.216 [-2.802, 2.437] | -0.687 [-3.362, 2.034] |
| Southern extratropical | Species | 1 | Source | -1.267 [-3.735, 1.136] | -0.293 [-2.797, 2.190] | -0.846 [-3.403, 1.642] |
| Southern extratropical | Genus | 0 | Block | 2.829 [-1.105, 7.647] | 5.640 [1.333, 11.268] | 3.867 [-0.382, 9.373] |
| Southern extratropical | Genus | 0 | Source | 2.395 [-2.406, 8.309] | 5.301 [-0.164, 12.327] | 3.587 [-1.820, 10.439] |
| Southern extratropical | Genus | 1 | Block | -1.141 [-3.521, 1.069] | -0.522 [-2.733, 1.590] | -0.679 [-3.007, 1.515] |
| Southern extratropical | Genus | 1 | Source | -2.241 [-4.492, 0.022] | -1.639 [-3.685, 0.488] | -1.852 [-4.050, 0.386] |

**Table S9.** Paired change in the adjusted genus-count radius-one score between each head-coding scenario and the fixed scenario. Values are percentage points [conditional 95% interval]; a positive difference weakens a negative deficit. These intervals are computed from paired cluster resampling, not subtraction of the limits in Table S23.

| Region | Cluster | Fixed bins − fixed | Re-estimated bins − fixed |
| --- | --- | --- | --- |
| Tropical | Block | 0.172 [0.002, 0.347] | 0.026 [-0.163, 0.206] |
| Tropical | Source | 0.198 [0.012, 0.379] | 0.052 [-0.149, 0.244] |
| Northern midlatitude | Block | 0.153 [-0.104, 0.420] | 0.054 [-0.199, 0.315] |
| Northern midlatitude | Source | -0.061 [-0.281, 0.187] | -0.201 [-0.418, 0.035] |
| Southern extratropical | Block | 0.619 [0.351, 0.955] | 0.462 [0.213, 0.740] |
| Southern extratropical | Source | 0.603 [0.309, 0.948] | 0.389 [0.137, 0.668] |

## 3. Random thinning and completion

For each mainland-supported profile, the probability of zero exactly-one-mismatch neighbours among n shared species drawn from N candidates with K supporting species is C(N−K,n)/C(N,n), zero when n>N−K. Stratified nulls multiply stratum-specific zero-hit probabilities. The centre does not count as support. Island-equal means compare rare and common profiles; approximate intervals use the larger geographic-block or first-donor cluster standard error and smaller degrees of freedom. The equal-genus coverage contrast is not this endpoint. All thinning comparisons are retrospective.

**Table S10.** Mean rare-minus-common empty-neighbourhood gap, percentage points (approximate 95% interval).

| Benchmark | Northern midlatitudes | Tropics |
|---|---:|---:|
| Observed shared species | 18.97 [15.46, 22.49] | 29.15 [23.98, 34.33] |
| Random subset | 18.99 [17.05, 20.93] | 24.73 [21.04, 28.43] |
| Residual, uniform | −0.01 [−1.95, 1.93] | 4.42 [1.99, 6.85] |
| Residual, regional frequency | 0.28 [−1.35, 1.91] | 4.57 [2.27, 6.87] |
| Residual, genus counts | 0.27 [−0.34, 0.88] | −0.14 [−0.56, 0.28] |
| All recorded | 15.22 [12.17, 18.27] | 15.99 [13.04, 18.93] |
| Gap reduction | 3.76 [1.64, 5.88] | 13.17 [7.09, 19.25] |

**Table S11.** Sensitivity of key tropical contrasts (mean and interval, pp).

| Candidate specification | Islands | Uniform residual | Genus-conditioned residual | Gap reduction |
|---|---:|---:|---:|---:|
| Five nearest | 106 | 4.42 [1.99,6.85] | −0.14 [−0.56,0.28] | 13.17 [7.09,19.25] |
| Exclude Salix | 106 | 4.41 [1.97,6.84] | −0.14 [−0.56,0.28] | 13.14 [7.08,19.20] |
| Ten nearest | 106 | 4.11 [1.92,6.31] | 0.09 [−0.33,0.51] | 11.73 [6.10,17.37] |
| Climate-selected 10 of 50 | 105 | 3.62 [1.92,5.32] | 0.28 [−0.21,0.77] | 10.63 [6.79,14.47] |

## 4. Origin and native-status uncertainty

Tropical rare-only completion (16.60 percentage points) is allocated to documented introduced 3.397, documented native 1.081, unresolved with strict geographic GloNAF match 0.984, and remaining unresolved 11.138. GloNAF 2.02 (Davis et al., 2025a,b) matches use exact accepted names and polygon overlap gates (each ≥90%, intersection-over-union ≥0.80; ambiguous multi-island units excluded). Explicit naturalization adds 0.811 points; broad regional matching adds 3.122. Deleting documented introduced records loses 1.256 points and including strict candidates in deletion loses 1.722 in total. Without Hawaii, rare-only completion is 12.977 points and strict expanded deletion loses 1.009. Allocation and deletion are distinct descriptive estimands, not causal shares. Conflicts remain unresolved.

The documented-native frame compares all recorded species, excluding documented introductions, restricting the latter to genera with documented natives, and documented natives only. At 15 genera the native-eligible frame has 36 tropical and 82 northern floras; the tropical-minus-north neighbourhood-only contrast is −4.08 points (−7.91 to −0.46) under genus rarity. The main ordered change is restricting genera to those with documented natives. A carrier-count-stratified opportunity null preserves the number of selected genera within characterized carrier strata (1, 2, 3–5, ≥6), not identities. The exact membership sensitivity enumerates 3,348 island-local assignments across 35 tropical islands and 94 disputed records, yielding 21,682 eligible cohort configurations; negative regional neighbourhood-only bounds persist, but actual resolved tropical support is 15 islands/8 blocks/9 sources, below the 30/10/10 gate. Trait-state concordance restricted to 2,029 carriers attenuates the native contrast. Neither conditional eligibility nor source linkage establishes a complete native flora (Figures S2–S3).

## 5. Auxiliary prediction and biological interpretation

### Joint occurrence given fixed marginal probabilities

Six binary pairs were evaluated with geographic holdouts excluding all paired-trait species occurring in the held-out block from training. Smoothed donor genus-specific joint probabilities and within-genus independence used the same observed target genus counts, predicted marginal probabilities and (in a sensitivity) unseen-genus fallback. Brier score and log loss evaluate composition; association-slope error is separate. In the original species-direct evidence analysis, 13 of 19 estimable panels improved both composition scores; nine improved slope error (ten in the matched-fallback sensitivity). Colour–symmetry improved both scores in all four regions. A common within-genus odds ratio accounted for much of the gain; additional genus-specific gains were sensitive to genus-equal weighting (Figure S4). This retrospective prediction conditions on known taxonomy and does not predict colonisation.

Table S12. Matched unknown-genus fallback, all evidence scopes

| Scope | Fit | Common vs independence | Genus joint vs common | Genus joint vs independence | Slope improved |
|---|---:|---:|---:|---:|---:|
| Exact atomic species-direct evidence | 19/24 | 10 (8) | 16 (13) | 13 (10) | 10 |
| Axis-level species-direct evidence | 19/24 | 10 (8) | 16 (12) | 11 (9) | 9 |
| High only | 18/24 | 7 (7) | 11 (7) | 10 (8) | 11 |
| Literal native | 10/24 | 6 (4) | 6 (3) | 6 (3) | 5 |
| Exact atomic species-direct evidence, ≥30 | 17/24 | 10 (9) | 14 (11) | 11 (9) | 9 |

Table S13. Colour–symmetry, species-direct evidence

| Region | Islands | Common Brier | Joint increment Brier | Common log loss | Joint increment log loss | Genus-equal joint increment |
|---|---:|---:|---:|---:|---:|---:|
| Northern midlatitude | 1440 | 0.00243 | 0.00142 | 0.00835 | 0.00703 | -0.00058 |
| Northern high latitude | 161 | 0.00259 | 0.00051 | 0.00911 | 0.00737 | -0.00024 |
| Tropical | 610 | 0.00523 | 0.00292 | 0.01329 | 0.00843 | -0.00021 |
| Southern extratropical | 135 | 0.00391 | 0.00259 | 0.01105 | 0.00802 | 0.00136 |

### Phylogenetic and visitor-network diagnostics

The reconstructed six-axis reference (2,214 species) includes petal differentiation, corolla fusion and display unit; provisional taxonomic states and default codes do not replace direct measurements. Among 18 tropical islands (36 cells), eight native-farther and eight introduced-farther comparisons with two ties occurred across correlated tree panels (component-sign p=0.750 and 0.875). The comparison holds island, target and filler profile fixed and contrasts distances to the same mapped missing mainland neighbours; permutations group records linked by species and geography. Relative candidate richness, phylogenetic diversity and candidate-to-donor distance did not consistently predict origin in independent groups.

EuPPollNet v1.3.0 visitor records matched by plant name and confident identification showed a three-axis raw Jaccard slope of −0.0231 per mismatch (23 source components, exploratory p=0.012); exclusion of congeners and adjustment for phylogeny and degree-fixed expected overlap yielded −0.0104 (−0.0219 to +0.0012; p=0.076). Six-axis and broad-visitor comparisons were inconsistent. Uniform half-visitor virtual removal without rewiring yielded complete-partner-loss risk for rare six-axis plants of 27.8% on islands versus 24.1% on mainland; island-by-rarity contrast +11.2 points (−25.1 to 47.5; p=0.430). Targeted removal did not consistently show a greater island excess. Additional Canary and Mauritius inventories had no exact-name rare reference matches. Recorded-link risks do not establish functional pollen loss.

Additional exploratory Mahé checks (Kaiser-Bunbury et al., 2017) of coflowering resources, independently trained visitor overlap and lagged other-plant activity did not materially improve held-site visitation prediction. An exploratory linkage of public fruit-set and visitation records by inferred flower density likewise did not improve fruit-set prediction. The latter lacks direct site/month identifiers, excludes zero/missing and ambiguous keys, and samples abundant species only. These analyses do not establish a rare-profile effect, facilitation, competition or pollen limitation. Detailed exploratory results are preserved separately. Kaiser-Bunbury et al. (2017), *Nature*, 542, 223–227, https://doi.org/10.1038/nature21071.

## Supporting figure legends

## Figure S1. Shared-genus sampling frame and mainland-reference sensitivity

A: predeclared five-genus primary M−U by region and both weightings; neither slot met the joint Holm/dual-interval criterion. B: same 46 tropical islands, eight genera, pooled five donors versus ranks two to five. C: corresponding absolute donor-side rare and common changes; D: direct regional matched-frame contrast at eight genera. All effects in percentage points and reported conditional intervals. B–D are post-result diagnostics, not independent replication or rescue of A. 

## Figure S2. Documented native genus frame and regional differences

A–B: absolute rare neighborhood-only coverage, island minus donor, across the four ordered status frames (B, E, G, N), species rarity, 82 northern and 36 tropical n15 native-eligible floras. C: direct regional N contrast at n10 and n15 under both rarity definitions. D: direct n15 tropical-minus-northern opportunity decomposition, O−E and G−O under both rarity definitions; O preserves numbers of G genera in four E carrier-count strata. All intervals shown use block-equal conditional resampling; first-source contrasts remain in the source reports. G−O is not evidence of causal lineage filtering. The actual ≥50% native-resolution tropical gate is unmet. 



## Figure S3. Exact sensitivity to disputed native membership and island selection

A–B: regional rare neighborhood-only differences in N and paired N−B; C–D: exact-profile counterparts (different horizontal scale). Tropical 35 fixed-eligible islands; 94 disputed island–species records, 3,348 island-local configurations, 21,682 group-qualified 30–35-island subsets retaining 15 actually resolution-qualified islands. Northern comparison held fixed at the 68 originally ≥50% resolved floras. Lines are deterministic minima and maxima, not confidence intervals; each endpoint may attain its extrema under different memberships. Both regional neighbor-only contrasts remain negative throughout; paired exact contrasts do not. Actual post-withholding tropical support remains 15/8/9, below the 30/10/10 inferential gate. 


## Figure S4. Joint-profile information at matched margins

A: species-direct evidence colour–symmetry Brier and log-loss improvements for common stratified within-genus OR versus matched independence and the additional genus-specific joint versus common OR model. The same observed genus counts, predicted margins and unseen-genus fallback are supplied. Stacked segments represent successive loss reductions, not causal shares. B: genus-equal Brier increment of joint over stratified common OR; negative in three regions. All values transcribed from source A Table S11b (archived full prediction table); no uncertainty intervals displayed because the table reports points, and no new resampling. Original 13/19 composition and 9/19 slope counts use the initial comparator, not the later matched-fallback variant (10/19 slopes). See Supporting Information, section 5.
