# Supporting Information

Companion to *Island floral disharmony extends beyond rare trait combinations to their neighbourhoods*. Notes S1–S15 and Tables S1–S24 retain the original reported values; Notes S16–S19 and Tables S25–S26 document retrospective analyses. No new fits were made for this version.

## Reading guide and conventions

Main Figures 1–2 present geometry and prospective same-genus comparison; Figures 3–4 present the retrospective thinning and completion analyses; Figure 5 and Note S14 document matched-marginal prediction. Supplementary Figures S16–S17 present the documented-native frame and disputed-membership analyses formerly numbered main Figures 3–4. Supplementary Notes S1–S10 provide definitions and 20 supporting tables; Note S11 retains additional archived diagnostics and adverse outcomes. Note S12 documents trait-state concordance, two visitor-based diagnostics and DoPI source-method feasibility; Note S13 contains the exploratory reproductive/floral common-carrier checks. Note S15 reports the bounded head-coding sensitivity and Tables S23–S24, whose entries are rounded to three decimal places in percentage points; the source aggregate retains six decimal places. Intervals in the source reports are conditional cluster-resampling intervals; they are not simultaneous bounds unless explicitly identified as deterministic membership envelopes. Different cohorts, endpoint units and rarity definitions cannot be pooled. Source groups and geographic blocks are alternative weighting/grouping schemes, not independent biological replicates. The original same-five-genus family failed both planned slots. The actual ≥50% tropical resolved-status gate remains unmet (17/8/9 on the original frame; 15/8/9 after withholding disputes). The 30/10/10 rule is an analysis eligibility criterion, not a test of biological nativeness.

## Note S1. Original carrier and source eligibility

The main reference is restricted to 2,234 species with three single-state Direct floral axes (colour, form, symmetry) and 100 recorded profiles. The nominal-diversity cohort requires 30 characterized species on both island and comparison side; the 928 island-eligible and 926 source-comparable counts must not be interchanged. Later equal-genus, focal-name-excluded designs use their own frozen eligibility masks. Table S1 reproduces the reported regional nominal-diversity denominator audit. The original concentration statistic and older two-axis analyses have separate definitions; they are preserved in the detailed evidence appendix, not treated as synonyms for the three-axis coverage measure.

[Source report](../evidence/COHORT_AND_CONCENTRATION_AUDIT_20261202.md) (pinned parent `9adfa81`).

**Table S1.** Original carrier and source eligibility; source table 1 in the linked report (original headings and precision).

| Region | Island eligible | Source comparable | Regional spatial-block count in report |
|---|---:|---:|---:|
| Northern midlatitude | 743 | 743 | 53 |
| Northern high latitude | 53 | 53 | 7 |
| Tropical | 106 | 106 | 42 |
| Southern extratropical | 26 | 24 | 13 |
| Total | 928 | 926 | Not additive as an independent-sample claim |

## Note S2. Rare-profile coverage and geometry

For a reference profile r, define Hamming distance as the number of differing axes. A radius-zero hit is an exact combination; radius one includes both exact and one-axis-different combinations. Write P_d for the expected probability of at least one hit at radius d. The neighborhood-only increment P_1 − P_0 is the probability of a radius-one hit without any exact hit; it is not a count of neighboring profiles or ecological functional redundancy.

For G eligible genera, let h_g(r,d) be the fraction of characterized species in genus g matching within radius d and q_g = 1 − h_g. A uniformly selected n-subset of genera, with one independently sampled species per genus, yields P_d = 1 − e_n(q_1,…,q_G)/C(G,n). The elementary symmetric polynomial can be computed by D[0] = 1, D[k>0] = 0; for each q_g update D[k] ← D[k] + q_g D[k−1] in descending k, then divide D[n] by C(G,n). Averaging over the 29 species-defined rare or 37 genus-defined rare profiles gives the corresponding rare coverage. Common bins are 25 and 11 profiles, respectively (counts ≥26); rare bins use counts ≤2. The realized-k adjustment uses a uniform k-profile-centre reference, with two 1,000-draw seeds in the refined calculation. Absolute rare-only and adjusted rare-minus-common endpoints are distinct.

The following full reported-precision tables preserve both rarity conventions, both radii, genus counts, origins and cluster weightings. Effect units are percentage points. The older support convention and the later stricter 30/10/10 gate remain distinct; † marks failure of the stricter gate. NA means not estimable, not zero.

[Source report](../evidence/RARITY_GEOMETRY_RESULT_20261202.md) (pinned parent `9adfa81`).

**Table S2.** Rare-profile coverage and geometry; source table 1 in the linked report (original headings and precision).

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

**Table S3.** Rare-profile coverage and geometry; source table 2 in the linked report (original headings and precision).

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

## Note S3. Prospective same-genus-identity comparison

For the same cohort, U samples n genus identities independently from each full roster, while M samples n identities from their intersection and then samples species independently on the two sides. Both arms preserve n, realized-k adjusted score and the 40-draw/399-reference-null specification. At five genera, the planned primary uses a two-region Holm family and requires positive block-equal and first-source-equal intervals. Both primary slots failed. Eight-genus, native and alternative-reference comparisons are sensitivities, not substitutes or independent replications. The following table retains every reported primary and sensitivity slot, in the original fractional coverage units.

[Source report](../evidence/SAME_K_GENUS_IDENTITY_20261202.md) (pinned parent `9adfa81`).

**Table S4.** Prospective same-genus-identity comparison; source table 1 in the linked report (original headings and precision).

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

## Note S4. Alternative mainland references

Reusing the same eligible islands for each paired comparison distinguishes donor-definition effects from a change in cohort. The nearest-only reference frequently lacks adequate shared-genus support in the tropics. Tables reproduce the reported paired and joint-region results, including NA, and the donor-side component accounting. All effects in the source tables are percentage points; intervals are the conditional cluster-bootstrap intervals, not equivalence tests.

[Source report](../evidence/ALTERNATIVE_DONOR_RESULT_20261202.md) (pinned parent `9adfa81`).

**Table S5.** Alternative mainland references; source table 1 in the linked report (original headings and precision).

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

**Table S6.** Alternative mainland references; source table 2 in the linked report (original headings and precision).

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

**Table S7.** Alternative mainland references; source table 3 in the linked report (original headings and precision).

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

## Note S5. Documented-native frames and carrier opportunity

B denotes all recorded species; E removes documented introduced species; G retains E species only in genera documented as native on the focal island; N retains documented native species. On a fixed island and donor, N−B = (E−B)+(G−E)+(N−G). These are ordered roster comparisons, not counterfactual removal effects. All frames use equal genus sampling; G and N have the same genus identities. Native-eligible n15 support is 36 tropical and 82 northern midlatitude islands; the actual ≥50% resolved restriction retains 17 tropical islands (8 blocks, 9 first sources) and fails the later minimum gate. Tables below reproduce the full reported native-status contrasts. Units are percentage points; block and first-source weights are retained separately.

[Source report](../evidence/NATIVE_STATUS_FRAME_RESULT_20261202.md) (pinned parent `9adfa81`).

**Table S8.** Documented-native frames and carrier opportunity; source table 1 in the linked report (original headings and precision).

| n / region / rarity | B | E | G | N |
|---|---|---|---|---|
| 15 North species | −1.035 [−2.827,.761] / −.486 [−1.818,.813] | −.622 [−2.465,1.206] / −.203 [−1.565,1.120] | +.524 [−1.580,2.663] / +.616 [−1.360,2.428] | +.759 [−1.495,3.126] / +.882 [−1.175,2.858] |
| 15 North genera | −1.471 [−3.493,.477] / −.364 [−1.944,1.076] | −1.127 [−3.115,.762] / −.154 [−1.624,1.247] | −.434 [−2.375,1.579] / +.314 [−1.528,1.937] | −.166 [−2.215,2.028] / +.573 [−1.339,2.295] |
| 15 Tropics species | −1.574 [−4.311,1.174] / −1.687 [−4.138,.796] | −1.731 [−4.325,.999] / −1.893 [−4.205,.703] | −3.344 [−5.978,−.783] / −3.598 [−5.768,−1.422] | −3.257 [−5.927,−.620] / −3.593 [−5.751,−1.447] |
| 15 Tropics genera | −2.418 [−4.951,.103] / −2.421 [−4.743,−.091] | −2.422 [−4.938,.106] / −2.419 [−4.684,.050] | −4.452 [−7.317,−1.823] / −4.423 [−6.751,−2.038] | −4.248 [−7.222,−1.485] / −4.322 [−6.680,−1.892] |
| 10 North species | −1.824 [−3.923,.004] / −1.014 [−2.891,.546] | −1.464 [−3.593,.405] / −.823 [−2.705,.739] | +.114 [−2.877,2.571] / +.156 [−2.297,2.096] | +.449 [−2.652,3.099] / +.402 [−2.116,2.446] |
| 10 North genera | −2.106 [−4.453,−.010] / −.828 [−2.925,1.022] | −1.811 [−4.199,.274] / −.693 [−2.794,1.113] | −.572 [−3.081,1.589] / +.037 [−2.099,1.849] | −.238 [−2.802,2.062] / +.289 [−1.857,2.142] |
| 10 Tropics species | −2.275 [−4.297,−.321] / −2.133 [−3.937,−.321] | −2.037 [−3.901,−.240] / −2.056 [−3.657,−.417] | −4.040 [−6.534,−1.674] / −3.992 [−6.299,−1.686] | −4.160 [−6.866,−1.663] / −4.088 [−6.473,−1.761] |
| 10 Tropics genera | −3.158 [−5.216,−1.285] / −3.001 [−4.823,−1.131] | −2.943 [−4.816,−1.166] / −2.895 [−4.571,−1.216] | −5.433 [−7.806,−3.155] / −5.348 [−7.732,−3.020] | −5.509 [−8.113,−3.018] / −5.390 [−7.903,−2.995] |

**Table S9.** Documented-native frames and carrier opportunity; source table 2 in the linked report (original headings and precision).

| n / region / rarity | E−B | G−E | N−G | N−B |
|---|---|---|---|---|
| 15 North species | +.414 [−.007,.976] / +.284 [−.005,.706] | +1.145 [−.123,2.537] / +.819 [−.154,1.816] | +.235 [.001,.558] / +.267 [.072,.530] | +1.794 [.223,3.488] / +1.369 [.172,2.722] |
| 15 North genera | +.344 [−.040,.864] / +.210 [−.015,.533] | +.693 [−.557,1.965] / +.468 [−.269,1.276] | +.268 [.067,.523] / +.258 [.099,.472] | +1.306 [−.235,2.948] / +.936 [−.077,2.109] |
| 15 Tropics species | −.157 [−.510,.083] / −.207 [−.782,.256] | −1.613 [−3.005,−.279] / −1.705 [−3.335,−.227] | +.087 [−.229,.395] / +.005 [−.373,.355] | −1.683 [−3.153,−.296] / −1.906 [−3.477,−.422] |
| 15 Tropics genera | −.004 [−.202,.148] / +.002 [−.451,.474] | −2.030 [−3.548,−.603] / −2.004 [−4.028,−.385] | +.204 [−.159,.568] / +.101 [−.300,.518] | −1.830 [−3.382,−.368] / −1.901 [−3.787,−.311] |
| 10 North species | +.360 [.035,.780] / +.191 [−.005,.475] | +1.578 [.224,3.015] / +.979 [.059,1.902] | +.335 [.117,.607] / +.246 [.112,.407] | +2.273 [.624,3.975] / +1.416 [.352,2.545] |
| 10 North genera | +.296 [.018,.676] / +.135 [−.031,.361] | +1.239 [.140,2.504] / +.730 [.106,1.535] | +.334 [.153,.553] / +.252 [.150,.380] | +1.868 [.510,3.374] / +1.117 [.297,2.061] |
| 10 Tropics species | +.238 [−.158,.755] / +.077 [−.445,.615] | −2.003 [−3.525,−.300] / −1.936 [−3.553,−.156] | −.120 [−.472,.124] / −.096 [−.317,.115] | −1.885 [−3.636,.112] / −1.955 [−3.782,.073] |
| 10 Tropics genera | +.214 [−.075,.580] / +.106 [−.277,.498] | −2.490 [−3.822,−1.093] / −2.453 [−4.151,−.833] | −.075 [−.494,.227] / −.042 [−.306,.231] | −2.351 [−3.869,−.712] / −2.389 [−4.159,−.615] |

**Table S10.** Documented-native frames and carrier opportunity; source table 3 in the linked report (original headings and precision).

| n / rarity | B | N | N−B | G−E |
|---|---|---|---|---|
| 15 species | −.538 [−4.053,2.682] / −1.200 [−4.052,1.686] | −4.016 [−7.727,−.494] / −4.476 [−7.224,−1.678] | −3.477 [−5.890,−1.223] / −3.275 [−5.451,−1.328] | −2.758 [−4.817,−.710] / −2.523 [−4.426,−.757] |
| 15 genera | −.947 [−4.311,2.179] / −2.058 [−4.950,.784] | −4.082 [−7.908,−.463] / −4.894 [−7.735,−2.037] | −3.136 [−5.531,−.898] / −2.837 [−5.053,−.843] | −2.723 [−4.712,−.692] / −2.472 [−4.704,−.618] |
| 10 species | −.451 [−3.169,2.464] / −1.119 [−3.607,1.464] | −4.609 [−8.403,−.713] / −4.490 [−7.685,−1.133] | −4.158 [−6.747,−1.509] / −3.371 [−5.576,−.902] | −3.581 [−5.856,−1.429] / −2.915 [−4.907,−.842] |
| 10 genera | −1.051 [−4.022,1.831] / −2.173 [−4.927,.552] | −5.270 [−8.819,−1.756] / −5.679 [−8.735,−2.633] | −4.219 [−6.391,−2.095] / −3.506 [−5.597,−1.529] | −3.728 [−5.546,−1.949] / −3.183 [−5.087,−1.399] |

**Table S11.** Documented-native frames and carrier opportunity; source table 4 in the linked report (original headings and precision).

| n | Scope restriction | North islands/blocks/sources | Tropical islands/blocks/sources |
|---|---|---|---|
| 15 | new native-genus floor | 82/18/23 | 36/14/13 |
| 15 | historical ≥30 carriers | 67/16/23 | 17/10/9 |
| 15 | ≥50% recorded status resolved | 68/14/20 | 17/8/9 |
| 15 | ≥75% resolved | 15/4/5 | 1/1/1 |
| 10 | new native-genus floor | 88/21/24 | 42/17/16 |
| 10 | historical ≥30 carriers | 67/16/23 | 17/10/9 |
| 10 | ≥50% resolved | 68/14/20 | 17/8/9 |
| 10 | ≥75% resolved | 15/4/5 | 1/1/1 |

## Note S6. Fixed genus-carrier opportunity null

Within each island, stratify E genera by characterized carrier count (1, 2, 3–5, ≥6). Let O be expected coverage after randomly selecting the observed number of G genera from each stratum and then applying the same n-genus/one-species sampling. For stratum s with M_s available genera and m_s selected genera, the polynomial coefficient at k is C(m_s,k) times the average product of nonhit probabilities over uniform k-subsets of M_s. Convolution across strata and division by C(Σm_s,n) gives exact expected noncoverage. G−E=(O−E)+(G−O). The residual measures deviation from the specified carrier-count opportunity null; it does not remove identity-dependent ascertainment. Both rarity definitions, n10/n15 and both weights are retained. These are post-result conditional intervals, not a new multiplicity-controlled primary family.

[Source report](../evidence/STATUS_OPPORTUNITY_RESULT_20261202.md) (pinned parent `9adfa81`).

**Table S12.** Fixed genus-carrier opportunity null; source table 1 in the linked report (original headings and precision).

| n / region / rarity | G−E observed | O−E opportunity | G−O residual |
|---|---|---|---|
| 15 north species | +1.145 [−.095,2.657] / +.819 [−.169,1.765] | −.055 [−.194,.087] / −.008 [−.142,.146] | +1.200 [−.057,2.685] / +.827 [−.179,1.740] |
| 15 north genera | +.693 [−.540,2.024] / +.468 [−.305,1.226] | −.119 [−.250,.017] / −.111 [−.251,.027] | +.812 [−.485,2.178] / +.579 [−.257,1.385] |
| 15 tropical species | −1.613 [−2.942,−.132] / −1.705 [−3.303,−.162] | −.146 [−.447,.122] / −.136 [−.495,.157] | −1.466 [−2.736,−.090] / −1.569 [−3.134,−.050] |
| 15 tropical genera | −2.030 [−3.459,−.526] / −2.004 [−3.982,−.304] | −.127 [−.367,.095] / −.136 [−.438,.122] | −1.903 [−3.290,−.486] / −1.868 [−3.836,−.203] |
| 10 north species | +1.578 [.185,2.969] / +.979 [.052,1.904] | +.203 [−.055,.567] / +.075 [−.064,.246] | +1.375 [.065,2.647] / +.904 [.052,1.695] |
| 10 north genera | +1.239 [.191,2.516] / +.730 [.096,1.491] | +.031 [−.170,.313] / −.059 [−.170,.071] | +1.208 [.145,2.527] / +.789 [.160,1.557] |
| 10 tropical species | −2.003 [−3.543,−.390] / −1.936 [−3.726,−.061] | −.073 [−.518,.327] / +.055 [−.352,.462] | −1.929 [−3.434,−.429] / −1.991 [−3.812,−.087] |
| 10 tropical genera | −2.490 [−3.840,−1.160] / −2.453 [−4.253,−.799] | −.047 [−.427,.303] / +.051 [−.292,.409] | −2.443 [−3.711,−1.191] / −2.503 [−4.352,−.843] |

**Table S13.** Fixed genus-carrier opportunity null; source table 2 in the linked report (original headings and precision).

| n / rarity | G−E | O−E | G−O |
|---|---|---|---|
| 15 species | −2.758 [−4.860,−.746] / −2.523 [−4.374,−.575] | −.091 [−.446,.222] / −.128 [−.527,.216] | −2.667 [−4.751,−.682] / −2.396 [−4.219,−.514] |
| 15 genera | −2.723 [−4.708,−.708] / −2.472 [−4.680,−.396] | −.008 [−.287,.257] / −.025 [−.389,.272] | −2.715 [−4.653,−.725] / −2.447 [−4.690,−.386] |
| 10 species | −3.581 [−5.714,−1.399] / −2.915 [−4.838,−.851] | −.276 [−.880,.221] / −.021 [−.458,.383] | −3.305 [−5.381,−1.263] / −2.894 [−4.824,−.900] |
| 10 genera | −3.728 [−5.603,−1.855] / −3.183 [−5.068,−1.381] | −.077 [−.563,.335] / +.109 [−.259,.480] | −3.651 [−5.558,−1.827] / −3.292 [−5.191,−1.473] |

## Note S7. Conditional source-assisted resolution

The source-assisted panels are mathematical eligibility and conditional selection diagnostics. Candidate records are not new accepted labels. In the original documented-native frame the broad union can conditionally qualify 31 n15 tropical islands; withholding all disputed old-native labels yields only 27 under the same candidate-assisted rule, below the 30/10/10 gate. No biological estimate is generated for below-gate panels. The tables retain original labels, candidate qualification and the disputed-membership exclusion boundary separately.

[Source report](../evidence/SOURCE_ASSISTED_RESOLUTION_SENSITIVITY_RESULT_20261203.md) (pinned parent `9adfa81`).

**Table S14.** Conditional source-assisted resolution; source table 1 in the linked report (original headings and precision).

| n | Source scope | Original documented native roster, candidate-qualified islands/blocks/sources | Disputed-known removal boundary, candidate-qualified islands/blocks/sources |
|---:|---|---|---|
| 10 | Original labels only | 17/8/9 | 15/8/9 |
| 10 | Catalogue introduced | 27/10/10 | 24/10/10 |
| 10 | Broad union | 32/14/14 | 28/14/14 |
| 10 | Strong geometry + strict lists | 29/12/12 | 25/11/11 |
| 10 | Strong+strict+corrected source name exact | 28/11/11 | 25/11/11 |
| 10 | Source agreement only | 18/8/9 | 16/8/9 |
| 15 | Original labels only | 17/8/9 | 15/8/9 |
| 15 | Catalogue introduced | 27/10/10 | 24/10/10 |
| 15 | Broad union | 31/13/13 | 27/13/13 |
| 15 | Strong geometry + strict lists | 29/12/12 | 25/11/11 |
| 15 | Strong+strict+corrected source name exact | 28/11/11 | 25/11/11 |
| 15 | Source agreement only | 18/8/9 | 16/8/9 |

**Table S15.** Conditional source-assisted resolution; source table 2 in the linked report (original headings and precision).

| n / rarity / endpoint | Tropical block estimate [interval] | Tropical source estimate [interval] | Tropical minus north original resolved50, block | Tropical minus north original resolved50, source |
|---|---|---|---|---|
| 15 species N | −3.834 [−6.497,−1.136] | −3.711 [−5.870,−1.453] | −5.497 [−9.606,−1.836] | −5.333 [−8.230,−2.321] |
| 15 genera N | −4.666 [−7.615,−1.755] | −4.373 [−6.727,−1.820] | −5.748 [−9.923,−2.164] | −5.826 [−8.863,−2.726] |
| 15 species N−B | −1.704 [−3.212,−0.117] | −1.897 [−3.400,−0.304] | −3.408 [−5.786,−1.510] | −3.313 [−5.262,−1.369] |
| 15 genera N−B | −1.831 [−3.496,−0.208] | −1.886 [−3.656,−0.124] | −3.346 [−5.675,−1.420] | −3.176 [−5.260,−1.217] |
| 10 species N | −3.336 [−5.807,−0.820] | −3.262 [−5.135,−1.371] | −4.728 [−7.947,−1.711] | −4.848 [−7.318,−2.300] |
| 10 genera N | −4.332 [−6.917,−1.972] | −4.178 [−6.140,−2.168] | −5.139 [−8.303,−2.091] | −5.618 [−8.160,−3.010] |
| 10 species N−B | −1.037 [−2.894,+0.859] | −1.177 [−3.070,+0.848] | −2.383 [−4.568,−0.122] | −2.312 [−4.425,−0.227] |
| 10 genera N−B | −1.463 [−3.236,+0.099] | −1.533 [−3.371,+0.155] | −2.512 [−4.506,−0.519] | −2.481 [−4.551,−0.675] |

## Note S8. Exact audited-membership and cohort envelopes

The fixed n15 tropical universe contains 35 islands still genus-eligible after withholding all audited disputed old-native records. It includes 94 of the 100 audited disputes. For each island enumerate every subset of disputed membership while holding all other documented natives, the donor, the rare reference and the all-recorded roster fixed. The 3,348 island-local membership configurations are summed over islands, not independent biological replicates or a count of global joint assignments. The endpoint-specific extrema are attainable under the specified independently variable memberships. Positive group-equal weights permit exact aggregation of extrema across each mathematically admissible cohort. Of 21,700 cohorts containing 30–35 islands and retaining the original 15 post-withholding resolved-qualified islands, 21,682 satisfy the geographical-block and first-source requirements. No outer bound approximation was needed. Each endpoint may attain its extrema at different assignments; northern memberships remain fixed. The full envelope table reports deterministic minima and maxima, not confidence intervals. The actual ≥50% post-withholding support remains 15/8/9, and the failed original primary is unchanged.

[Source report](../evidence/NATIVE_DISPUTED_MEMBERSHIP_ENVELOPE_RESULT_20261204.md) (pinned parent `9adfa81`).

**Table S16.** Exact audited-membership and cohort envelopes; source table 1 in the linked report (original headings and precision).

| Rarity and endpoint | Tropical only, block | Tropical only, source | Tropical−north resolved50, block | Tropical−north resolved50, source | Tropical−north all eligible, block | Tropical−north all eligible, source |
|---|---:|---:|---:|---:|---:|---:|
| Species N exact | −0.8677 to −0.0177 | −0.5798 to +0.0384 | −1.1649 to −0.3150 | −0.9507 to −0.3325 | −1.3664 to −0.5164 | −0.8730 to −0.2548 |
| Species N neighbor | −5.6350 to −0.8017 | −5.8769 to −1.9836 | −7.2983 to −2.4651 | −7.4983 to −3.6050 | −6.3936 to −1.5603 | −6.7594 to −2.8661 |
| Species N−B exact | −0.1300 to +0.4898 | +0.0249 to +0.5606 | −0.1380 to +0.4818 | +0.0181 to +0.5538 | −0.3664 to +0.2534 | −0.0024 to +0.5333 |
| Species N−B neighbor | −3.0317 to +0.2089 | −3.2067 to −0.2908 | −4.7359 to −1.4952 | −4.6229 to −1.7070 | −4.8257 to −1.5850 | −4.5756 to −1.6597 |
| Genus N exact | −0.5641 to +0.1890 | −0.3135 to +0.1999 | −0.9335 to −0.1803 | −0.7820 to −0.2686 | −1.1384 to −0.3853 | −0.6603 to −0.1469 |
| Genus N neighbor | −6.7045 to −1.5407 | −6.7111 to −2.6108 | −7.7872 to −2.6234 | −8.1646 to −4.0642 | −6.5386 to −1.3748 | −7.2836 to −3.1833 |
| Genus N−B exact | −0.4116 to +0.3283 | −0.3002 to +0.2809 | −0.3117 to +0.4282 | −0.2935 to +0.2876 | −0.5462 to +0.1936 | −0.2742 to +0.3069 |
| Genus N−B neighbor | −3.1131 to +0.1364 | −3.1851 to −0.3723 | −4.6282 to −1.3787 | −4.4755 to −1.6627 | −4.4187 to −1.1692 | −4.1213 to −1.3084 |

## Note S9. Origin evidence and review capacity (documentary diagnostics)

Origin adjudication remains pending. The 100 disputed native pairs, 413 nonconflicting introduced-source leads, and 13 nonconflicting catalogue-native leads are review opportunities. The conditional n15/50% plan allowing review of all disputes can mathematically reach 30 islands without external candidate determinations after 165 successful determinations (12–45 disputed records over all equally optimal plans). It is not a new native roster and does not demonstrate ecological effects or actual achieved resolution. The detailed capacity tables retain the two n values and both status thresholds. These are documentary support, not another biological hypothesis.

[Source report](../evidence/CONFLICT_RESOLUTION_CAPACITY_RESULT_20261204.md) (pinned parent `9adfa81`).

**Table S17.** Origin evidence and review capacity (documentary diagnostics); source table 1 in the linked report (original headings and precision).

| Candidate frame | n10/50% | n15/50% | n10/75% | n15/75% |
|---|---:|---:|---:|---:|
| 413 introduced leads only | 155+2=157 | 151+9=160 | 287+317=604 | 319+377=696 |
| +18 catalogue disputes | 154+2=156 | 161+4=165 | 274+301=575 | 337+359=696 |
| +48 strongest disputes | 161+0=161 | 164+1=165 | 285+290=575 | 360+336=696 |
| +100 disputes | 118+0=118 | 165+0=165 | 321+263=584 | 394+302=696 |
| +13 catalogue-native leads, no disputes | 155+2=157 | 151+9=160 | 298+306=604 | 330+366=696 |
| +100 disputes and 13 native leads | 118+0=118 | 165+0=165 | 329+255=584 | 405+291=696 |

**Table S18.** Origin evidence and review capacity (documentary diagnostics); source table 2 in the linked report (original headings and precision).

| Candidate frame | n10/50% islands / blocks / first sources | n15/50% islands / blocks / first sources | n10/75% and n15/75% |
|---|---|---|---|
| Introduced only | 28/14/14 | 27/13/13 | 1/1/1 |
| +18 disputes | 28/14/14 | 27/13/13 | 1/1/1 |
| +48 disputes | 30/14/14 | 29/13/13 | 2/2/2 |
| +100 disputes | 32/14/14 | 30/13/13 | 3/3/3 |
| +13 native leads | 28/14/14 | 27/13/13 | 1/1/1 |
| +100 disputes and 13 native leads | 32/14/14 | 30/13/13 | 3/3/3 |

**Table S19.** Origin evidence and review capacity (documentary diagnostics); source table 3 in the linked report (original headings and precision).

| Frame | n10/50% dispute slots | n15/50% dispute slots | n15/50% previously unresolved determinations (including external) |
|---|---:|---:|---:|
| +18 disputes | 4–10 | 8–14 | 151–157 |
| +48 disputes | 7–31 | 11–35 | 130–154 |
| +100 disputes | 13–43 | 12–45 | 120–153 |
| +100 disputes and 13 native leads | 13–43 | 12–45 | 120–153 |

## Note S10. Bibliographic linkage and trait-coverage limitations

The independently authenticated catalogue-only index includes 649 bibliography entries. All 34 opposed-panel and 58 unresolved-panel distinct parsed reference numbers link to nonempty entries; 171/172 treatments have complete parsed reference lists. One needs manual review. Exact historical GIFT citation identity remains unresolved because its reference table did not meet the byte-equality gate. Linkage is not adjudication; no new native or introduced assignments were adopted.

[Source report](../evidence/CATALOGUE_ONLY_LINKAGE_RESULT_20261204.md) (pinned parent `9adfa81`).

**Table S20.** Bibliographic linkage and trait-coverage limitations; source table 1 in the linked report (original headings and precision).

| Review scope | Pairs | Complete reference-list grammar | Distinct reference numbers matched to nonempty bibliography entries | Occurrences |
|---|---:|---:|---:|---:|
| Disputed old-native | 18 | 18 | 34/34 | 243 |
| Previously unresolved catalogue-exotic | 154 | 153 | 58/58 | 1694 |

## Note S11. Additional archived diagnostics and adverse outcomes

The [full detailed evidence appendix](DETAILED_RESULTS_EVIDENCE_APPENDIX.md) preserves the earlier Results and extended methods verbatim. Additional analyses remain secondary boundaries to the focused claims, not independent replication: the within-genus marginal-product diagnostic, overlap-aware axis attribution, shared/one-sided-genus Shapley accounting, nominal diversity and profile recurrence, mismatch and hierarchical-diversity sensitivities, prediction and trait-carrier completeness, and WCVP-compatible status. The following reports support these limits:

- [Axis allocation](../evidence/AXIS_NEIGHBORHOOD_RESULT_20261202.md) and [fixed marginals](../evidence/AXIS_FIXED_MARGINAL_RESULT_20261202.md): dependence residuals and axis/rarity specificity; no universal causal trait filtering.
- [Earlier fixed-roster selection envelope](../evidence/NATIVE_N15_SELECTION_ENVELOPE_RESULT_20261203.md): 43,658 admissible subsets with unchanged native membership. This is distinct from Note S8.
- [Hawaii carrier audit](../evidence/NATIVE_CARRIER_AND_DCSR_PILOT_RESULT_20261202.md): native-present complete carriers 36/2,401 versus naturalized 330/4,051. Fewer than ten characterized native-present genera per island even under the broader archipelago-compatible tier; this acquisition pilot is not a global bias estimate.
- [WCVP regional-compatible reconstruction](../evidence/WCVP_V16_RECONSTRUCTION_RESULT_20261202.md): regional range compatibility is not literal focal-island nativeness; old restricted resolved ledger not recovered.
- [Historical source excerpt](../evidence/PRSB_SOURCE_EXCERPT_S10_S12_2.md): older mismatch, diversity, prediction and four-axis analyses, including the failed families. The separate Article A and FD publication boundaries remain as specified in [allocation](../docs/PUBLICATION_BOUNDARY_20261202.md).

### Distinct rare-only Shapley accounting

The historical 30-species-per-side rare-only partition (not the rare-minus-common or same-k bridge endpoint) gave total/shared/one-sided contrasts of −0.02970 [−0.04803,−0.00990], +0.00945 [−0.00907,0.02756], and −0.03914 [−0.06488,−0.01214] in the tropical cohort. In northern midlatitude (736 islands), the corresponding values were −0.02715 [−0.04837,−0.00614], +0.09867 [0.07500,0.12387], and −0.12582 [−0.14713,−0.10391]. These are original fractional coverage units and block intervals; source-equal estimates retain the reported component signs. Shared genera offset part of the one-sided deficit in the observed partition; the tropical shared contribution is uncertain. The values reproduce the earlier [detailed results](DETAILED_RESULTS_EVIDENCE_APPENDIX.md), [historical Figure 3](../figures/author_review/figure_3.svg) and [source allocation ledger](../docs/CLAIM_ALLOCATION_AND_FIGURES.md). This partition cannot rescue the prospective same-five-genus test or identify the causal loss of genera.

## Note S12. Trait-state concordance and visitor-based calibration

### Trait-state concordance

The concordance sensitivity retained the original 100-profile reference, rarity thresholds, donor exclusions and origin labels, while restricting both focal and donor carriers to 2,029 of the original 2,234 species whose three recorded states agreed exactly with a later direct atomic ledger and had nonempty candidate source lineages. This is agreement between recorded states, not verification of the original supporting observations. Old and restricted-roster estimates were compared on identical eligible island cohorts. Broad rare-neighborhood deficits persisted across both rarity definitions, n10/n15 and both group weights. The n15 tropical-minus-northern documented-native contrast attenuated, with block-weighted intervals including zero while source-weighted intervals remained negative. This sensitivity changes trait-carrier membership and is distinct from the fixed-trait disputed-native envelope in Note S8. The complete common-support estimates and paired changes are retained in the [concordance result](../evidence/ATOMIC_CONCORDANCE_SENSITIVITY_RESULT_20261206.md).

### Two diagnostics using recorded European visitors

The pairwise diagnostic used EuPPollNet v1.3.0 to compare intergeneric plant candidates within the same study/site/year, anchor identity and exact candidate recorded visitor richness. The primary contrast was one categorical mismatch versus two or three; exact versus one mismatch was secondary. Provenance components combined connected DOI and contributor identifiers. The original-roster broad-protocol primary failed its fixed web/component minima: 27 webs and nine components rather than at least 30 and ten. All rare-anchor panels also failed support. Eight broader bee-inclusive sensitivity panels were estimable, and all eight component-bootstrap intervals included zero; the other 40 panels remained nonestimable. These outcomes neither demonstrate equivalence nor calibrate the categorical distance as a functional distance. See the [protocol](../evidence/FLOWER_VISITOR_OVERLAP_PROTOCOL_20261206.md) and [complete 48-panel results](../evidence/FLOWER_VISITOR_OVERLAP_RESULT_20261206.md).

The plant-level diagnostic compared each focal plant with recorded plants in other genera in the local web, including background plants without project trait data. Outcomes were nearest other-genus visitor dissimilarity and the fraction of focal visitors not recorded on other-genus plants. Exact web and recorded-degree matching did not supply adequate support for any rare-versus-nonrare or within-genus panel. Of the 64 panels overall, only 12 graded-rarity panels were estimable, and all 24 endpoint intervals included zero; the other 52 panels remained nonestimable. The rare-specific relationship therefore remains unestimated. The two diagnostics use the same publisher networks and project trait reference and are dependent supporting checks. Recorded visitor sharing does not establish pollination effectiveness or replacement capacity. See the [complete plant-level results](../evidence/FLOWER_RARITY_VISITOR_NICHE_RESULT_20261206.md).

### DoPI source-method feasibility

A subsequent DoPI v2 intake produced a fixed candidate set of 37 reference-key × coordinate × event-year groups associated with 20 reference keys. These groups had not been validated as independent, complete or contemporaneous field networks. The direct-observation plus declared all/all metadata screen contained 23 groups and nine rare-profile carriers, below the unchanged minima of 30 and ten. This observed metadata-screen count is separate from the original-method upper bound described below.

Original-source review inspected Methods in the full text of 15 papers, one official monitoring protocol and one database-wide methods article; three target articles remained available only at abstract level. The database review did not verify every underlying unpublished study. Seven distinct selected source keys restricted visitor sampling, and one further key constructed pollen-derived links. Each selected key contributes at least one fixed group, and group sets belonging to different reference keys are disjoint. Thus at least eight of the original groups fail a necessary condition for broad-community direct visitation, giving `potentially eligible groups ≤ 37 − 8 = 29 < 30`, even if every other uncertain group is counted favorably. The three abstract-only sources are not required to resolve this bound.

Twenty-nine is an upper bound, not an observed retained count. The exact eligible-group count, independent-study count and complete floral backgrounds remain unresolved. This fixed-cohort feasibility branch was closed without estimating a DoPI ecological effect. It does not establish a null functional relationship or imply that all DoPI data are unsuitable for other, separately specified questions. The [original-source result](../evidence/DOPI_ORIGINAL_SOURCE_REVIEW_RESULT_20261206.md), [anonymous receipt](../evidence/DOPI_ORIGINAL_SOURCE_REVIEW_AGGREGATE_20261206.json) and [earlier metadata screen](../evidence/DOPI_CANDIDATE_SOURCE_REVIEW_RESULT_20261206.md) retain the evidence, limits and source pins.

## Note S13. Cross-study reproductive/floral carrier diagnostic (exploratory)

The [A–B common-carrier bridge](../evidence/ARTICLE_A_B_SAME_CARRIER_BRIDGE_RESULT_20261205.md) and [SC genus accounting](../evidence/ARTICLE_A_B_SC_GENUS_DECOMPOSITION_RESULT_20261205.md) are supporting checks of whether A's compatibility associations account for B's repertoire endpoints; neither primary is replaced. Among 2,234 three-axis reference species, 759 have known direct SC/SI, 418 have unambiguous mating states, and 132 have unambiguous autonomous-selfing states; these sets need not be nested. No isolation→SC→neighborhood path is supported on the common carriers. In 731 northern broad n15 islands, the negative species-rare exact SC coefficient conditional on measured carriers is mainly associated with expected genus composition (70.7% block, 80.9% source of the coefficient), while within-genus contributions span zero. None of 48 coherent within-genus exchange tests across the 12 supported panels passes Holm within panel; direct comparison of 47 mixed-state genera (220 species) also lacks nonzero support. Only eight of 29 species-defined rare centers have any measured compatibility carrier. This is a conditional gap accounting, not evidence of within-lineage trait evolution or of true reproductive mediation. The paired restriction change relative to the original all-floral roster is not supported under both weights; donor-side and documentation selection remain relevant. All tropical documented-native common-carrier panels fail support. See the linked reports for all sensitivities and adverse results; no duplicate result allocation to Article A. The 20 original numbered SI tables remain unchanged.

### Focal versus donor coverage and measured-genus restriction

The [completed side accounting](../evidence/ARTICLE_A_B_SC_SIDE_ACCOUNTING_RESULT_20261205.md) replays all 288 prior common-carrier SC coefficients exactly and preserves all 32 support panels. On the identical 731 northern broad n15 islands, the original absolute focal rare exact SC slopes were +0.02685 [−0.17563,+0.19441] and +0.02521 [−0.11083,+0.15619] percentage points per SD (block/source). Retaining all floral species in genera with known SC/SI carriers gave −0.10704 [−0.18466,−0.01215] and −0.15532 [−0.23278,−0.05175]; restricting further to individually measured species gave −0.12074 [−0.19822,−0.02748] and −0.17502 [−0.27087,−0.06738]. Original donor slopes were uncertain. All four northern broad n/reference variants retained negative restricted focal slopes under both weights, but the paired genus restriction changes and within-genus restriction changes did not meet that dual-weight sign rule. The eight species-defined rare centers with globally measured compatibility carriers account for most of the net measured-gap coefficient; the 21 other centers have zero focal exact hit by construction and uncertain donor-only contribution. No additional dual-weight sign-supported effect was detected for the genus-defined exact or either rare neighborhood-only endpoint. These are dependent conditional checks, not evidence of causal mediation or within-lineage evolution. We retain the main A/B claims and stop further subdivisions of this common-carrier roster until genuinely improved evidence is available. All 20 original numbered tables are unchanged.

### Bounded atomic compatibility-source recovery

A subsequent [source-recovery audit](../evidence/ATOMIC_SC_SOURCE_RECOVERY_RESULT_20261206.md) screened four historical source packets and the authenticated complete 2025 orchid workbook for missing atomic SC/SI states rather than missingness of the entire reproductive axis. The union retained 23 single-state review leads without a nonblank old atomic state, but none was adopted. Even if all validate, the measured reference would increase from 759 to 782 species, from eight to nine of 29 species-defined rare centers, and from ten to eleven of 37 genus-defined rare centers. The tropical documented-native focal n15 support could increase from 11/7/8 to 15/8/8 islands/blocks/first-source groups, still below 30/10/10; no new panel becomes estimable. Thus the targeted recovery does not remove the substantive evidence limitation. This is intake/support accounting, not additional biological analysis; the common-carrier diagnostic remains closed. The original numbered supporting tables are unchanged.

## Note S14. Matched-marginal joint-profile prediction (retrospective, transferred editorial allocation)

Source text and reported tables are transcribed from [island PR382 Appendix S11.2–S11.5](https://github.com/zuizui0223/island/blob/298b9e597f556d7e8fe36dea467543f637d2ec29/submission/prsb_current/article_a_pollinator_reassembly/SUPPLEMENTARY_INFORMATION_AUTHOR_REVIEW.md) at exact source blob `3342ed719ad91a0e51dbe7a8b2e7a8452e023a56`. [Original prediction](https://github.com/zuizui0223/island/pull/366), [pooled OR](https://github.com/zuizui0223/island/pull/367) and [stratified OR](https://github.com/zuizui0223/island/pull/368) reuse the original panel family. [Verified original 62-file package](https://github.com/zuizui0223/island/actions/runs/47634366155/artifacts/15980324772) retains the 120+30 aggregate panel slots and former prediction figure; the aggregate semantic readback is [run 47636659186](https://github.com/zuizui0223/island/actions/runs/47636659186). The previously documented internal source definitions are intact; complete nested external-publisher semantics remain unverified. Only reported anonymous summaries are included here, not an assertion that panel artifacts, raw inputs or source rights were copied or cleared. The exact A-to-B publication allocation supersedes the earlier narrative split for this candidate only.

### Prediction with identical marginal probabilities

Use all six floral pairs across four regions and five evidence/support scopes (120 slots). Hold out geographic blocks and embargo all pair-carrier species recorded anywhere in the target block, including ineligible islands. Train on unique other-block species with at least 100 donors and ten donor blocks, smoothing genus-specific four-cell frequencies with five pseudo-observations toward the donor-only prior (0.5 per cell). Supply the observed target genus counts and pair-carrier availability; compare within-genus independence and joint profiles averaged by carrier counts. Both models predict identical marginal probabilities. Require at least 50 target islands, ten blocks and complete scoring of all eligible targets per region. Report paired block-equal squared profile-error gains (equivalent to Brier gains), log-loss gains, species/genus-equal sensitivities and association-slope absolute error. Fixed-fold resampling ranges (499 draws) describe sensitivity, not calibrated confidence intervals.

Under exact atomic Direct evidence, 19/24 panels were estimable; joint profiles improved both proper scores in 13/19, with both lower resampling ranges positive in 10/19. Association-slope error improved in 9/19. Colour–symmetry improved both scores in every region; the High-only northern-high-latitude Brier gain reversed. Literal-native support was restricted to ten estimable panels.

### Common and genus-specific coupling

A pooled donor common odds ratio (OR) model imposes the smoothed donor-wide four-cell OR on each genus's unchanged marginals. It includes between-genus structure. For colour–symmetry it recovered 78.7–97.6% of the original squared-error gain across the four exact atomic Direct regions; this is predictive accounting, not a biological causal contribution.

A stricter benchmark computes Mantel–Haenszel cross-products within donor genera, adding 0.5 to the summed numerator and denominator, and imposes that OR on the same smoothed genus marginals. All three new matched comparisons (independence, stratified common OR, genus joint) use the same joint prior for unseen genera. Original panel fields and pooled-OR results were replayed at absolute tolerance 10⁻¹⁰. Zero informative strata imply a regularized fallback, not measured independence.

### Table S21. Matched unknown-genus fallback, all evidence scopes

Positive counts require both proper-score gains; parentheses give counts with both fixed-fold lower ranges positive. Last column: association-slope absolute error improves for genus joint versus matched independence.

| Scope | Fit | Common vs independence | Genus joint vs common | Genus joint vs independence | Slope improved |
|---|---:|---:|---:|---:|---:|
| Exact atomic Direct | 19/24 | 10 (8) | 16 (13) | 13 (10) | 10 |
| Axis-level Direct | 19/24 | 10 (8) | 16 (12) | 11 (9) | 9 |
| High only | 18/24 | 7 (7) | 11 (7) | 10 (8) | 11 |
| Literal native | 10/24 | 6 (4) | 6 (3) | 6 (3) | 5 |
| Exact atomic Direct, ≥30 | 17/24 | 10 (9) | 14 (11) | 11 (9) | 9 |

### Table S22. Colour–symmetry, exact atomic Direct

Positive differences favor the added model. First two gains use squared profile error (Brier); next two use log loss. Final column: genus-equal Brier gain for joint versus stratified common OR.

| Region | Islands | Common Brier | Joint increment Brier | Common log loss | Joint increment log loss | Genus-equal joint increment |
|---|---:|---:|---:|---:|---:|---:|
| Northern midlatitude | 1440 | 0.00243 | 0.00142 | 0.00835 | 0.00703 | -0.00058 |
| Northern high latitude | 161 | 0.00259 | 0.00051 | 0.00911 | 0.00737 | -0.00024 |
| Tropical | 610 | 0.00523 | 0.00292 | 0.01329 | 0.00843 | -0.00021 |
| Southern extratropical | 135 | 0.00391 | 0.00259 | 0.01105 | 0.00802 | 0.00136 |

Genus joint improved both scores over the stratified common OR in 16/19 strict panels (13 with both lower ranges positive), but in only 11/19 under genus-equal weighting. The stratified common OR improved both scores over pooled OR in only 4/19. For colour–symmetry only 10–18 genera per donor fold supplied informative cross-products; some other pairs had zero to two informative genera. The additional genus-specific gains therefore do not identify heterogeneous ecological mechanisms. Against matched independence, genus joint improved association-slope error in ten of nineteen panels; for colour–symmetry it retained the wrong slope sign in three of four regions.

### Separately published flora and trait sources

A complementary publisher-only diagnostic uses official GIFT native checklists (288 fixed target entities, 363/363 lists retrieved including mainland comparators), NHM flower traits and Wang et al.'s publisher-coded floral symmetry (exact source citations and dataset-version caveat below). Donors are other target-checklist blocks, not the mainland comparator lists. Use the same predicted margins, known target genera and an exact-name embargo across available loose-native target-block lists. Restrict to comparable lexical colours and shapes; conservative primary symmetry excludes annotated records and four disputed families. Unannotated is not direct-measurement certification. The primary native scope permits missing question flags. Only one of six primary panels met support: northern colour–symmetry (71 entities/35 blocks), squared-error and log-loss gains +0.00663 and +0.01910. At five carriers, northern (106 entities) and tropical (56 entities) comparisons both favored joint profiles. Northern primary genus-equal Brier gain was negative (−0.00154); southern, shape–symmetry and strict-native comparisons lacked required support. These separately published sources can share botanical descriptions; GIFT entities may include groups of islands. No comparable coastline-isolation gradient was tested.

### Claim boundary

Conditional composition skill and environmental-gradient transport are distinct prediction tasks. These overlapping post-result panels and fixed-fold ranges do not establish independent replication, general biological convergence, colonization, or a causal floral syndrome. The retrospective prediction result is a main Article B comparison, not a new preregistered claim. Original Table S11d (120 internal slots) and S11e (30 external slots) are retained in the pinned Article A archive, including all unsupported and adverse results; the 60 matched-carrier S11c slots remain Article A evidence. No protected input or cohort key is transferred. Nested aggregate fields are encoded as JSON within CSV cells; blank fields denote unavailable results. These tables include the original and both subsequent OR comparisons without counting their reused panels as independent studies. The reviewer-access route remains pending.



Source bibliography as recorded in A: Araujo AC, Hartley B, Brummit N (2026), *Angiosperm functional traits extracted from botanical descriptions* (NHM, doi:10.5519/p3dm31kc); Wang et al. (2023), *Global distribution and evolutionary transitions of floral symmetry in angiosperms*, Science Advances 9 eadg2555 (doi:10.1126/sciadv.adg2555). The dataset citation is Wang et al. (2023), Dryad, doi:10.5061/dryad.ghx3ffbrh (27 June 2023 version). The [accessed Zenodo mirror](https://zenodo.org/records/6547106) displays the same DOI and the file AngSplist_Symmetry20230625_Updated.rdata (MD5 548c12e053d348696f4481d7d2c7104f), matching the archived input receipt; the [Dryad catalogue](https://datadryad.org/dataset/doi%3A10.5061%2Fdryad.ghx3ffbrh) lists the same dated version and filename. This catalogue-level reconciliation, checked on 8 December 2026, does not constitute a new download or independent dataset. The NHM catalogue confirms the cited author spelling and dataset DOI. Other source-specific attribution and rights gates remain open; see the [submission close-out](../docs/SUBMISSION_CLOSEOUT_20261208.md). The external diagnostic is a supporting comparison, not a new FD result, new replication or a new external-only acquisition.

## Note S15. Sensitivity to the observation unit of floral form (post-result)

The [source-statement and coding audit](../docs/B_COLOUR_FORM_GAP_REVIEW_20261209.md) identified 67 of the 132 form cells lacking a qualifying historical locator or later exact-state pointer that have a later atomic composite_head alternative: 51 originally other_described, 16 tubular. Selected public botanical descriptions demonstrate why a tubular floret and a head can both describe the same taxon at different observation units. The 67 alternatives are not adjudicated corrections or a random error sample. No original value was changed. A temporary reference copy retained the same 2,234 species and exactly the same 100 occupied profile types. Under the unchanged <=2/ >=26 thresholds, re-estimation moved species-count rare/common profile counts from 29/25 to 28/27 and genus-count counts from 37/11 to 36/11; 18 species changed genus-count rarity bin. See the [reference-only result](../docs/B_HEAD_REFERENCE_SENSITIVITY_20261209.md).

We repeated the broad all-recorded 15-genus island-minus-donor comparison only, with identical rosters, five original donors, focal-name exclusion, expected coverage arithmetic and geometry correction. Both fixed original bins and re-estimated bins were evaluated for each rarity definition and radius. The two 1,000-draw seeds (20261206, 20261207) used common genus/species indices within each pair of scenarios; paired differences used 1,999 common cluster resamples within each weighting scheme. All 927 matched pairs were retained: tropical 106 islands/42 blocks/36 first-source groups; northern midlatitude 742/52/65; southern extratropical 26/13/11; northern high latitude 53/7/3. The last remains nonestimable under the original minimum of five source signatures, not a zero effect.

All five frozen input hashes, the private queue hash and the archived baseline geometry ZIP and JSON hashes were verified. The 72 raw estimate/interval sets reproduced exactly; the other 72 adjusted sets had maximum absolute difference 7.5464 × 10^-7 in proportion units (0.000075464 percentage points), and maximum point-estimate difference 2.2852 × 10^-7 in proportion units. The initial strict 10^-10 full replay criterion did not pass. The separate verifier applied a post-diagnosis raw tolerance of 10^-10 and adjusted tolerance of 10^-6 in proportion units; both passed this limited numerical-equivalence check. The present Python/NumPy/pandas environment differs from the archived recipe; the exact source of the difference was not isolated. This was not a preregistered tolerance, bit-identical full replay or independent biological replication.

**Table S23.** Adjusted rare-minus-common island-minus-donor score, by rarity definition, radius, and cluster weighting, for the three coding/bin scenarios. Values are percentage points [conditional 95% cluster bootstrap interval]. Radius zero is exact and radius one includes at most one categorical mismatch. Block and source indicate the alternative block-equal and first-source-equal summaries. The northern high-latitude slot is nonestimable as described above. Source: [rounded aggregate](../evidence/B_HEAD_ISLAND_SENSITIVITY_AGGREGATE_20261209.json).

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

**Table S24.** Paired change in the adjusted genus-count radius-one score between each head-coding scenario and the frozen scenario. Values are percentage points [conditional 95% interval]; a positive difference weakens a negative deficit. These intervals are computed from paired cluster resampling, not subtraction of the limits in Table S23.

| Region | Cluster | Fixed bins − frozen | Re-estimated bins − frozen |
| --- | --- | --- | --- |
| Tropical | Block | 0.172 [0.002, 0.347] | 0.026 [-0.163, 0.206] |
| Tropical | Source | 0.198 [0.012, 0.379] | 0.052 [-0.149, 0.244] |
| Northern midlatitude | Block | 0.153 [-0.104, 0.420] | 0.054 [-0.199, 0.315] |
| Northern midlatitude | Source | -0.061 [-0.281, 0.187] | -0.201 [-0.418, 0.035] |
| Southern extratropical | Block | 0.619 [0.351, 0.955] | 0.462 [0.213, 0.740] |
| Southern extratropical | Source | 0.603 [0.309, 0.948] | 0.389 [0.137, 0.668] |

The negative adjusted neighborhood result persists in the tropical and northern midlatitude broad recorded floras for both bin conditions, both rarity definitions and both weights. Fixed-bin tropical changes are small but positive, and the southern extratropical effect attenuates without becoming determinate. Exact-match contrasts are sensitive to coding and bin choice (Table S23). These are bounded coding sensitivities, not validated changes in floral phenotypes, estimates of functional equivalence, or proof of robustness to all trait uncertainty. The native-status, prospective matching, visitor and prediction endpoints were not recomputed. Original figures and primary estimates remain unchanged. The [complete diagnostic and replay report](../docs/B_HEAD_ISLAND_SENSITIVITY_20261209.md) documents the executed code, the full local aggregate digest, numerical tolerances and source boundary. Underlying private rows and queue remain under source custody.

## Figure and reproducibility index

| Main figure | Support | Reproducibility |
|---|---|---|
| 1 | Note S2 | [Focused aggregate inputs](../figures/focused_review/inputs.json) |
| 2 | Notes S3–S4 | Same-k / alternative-donor source reports; all original failures retained |
| S16 | Notes S5–S6 | Native status-frame and opportunity reports |
| S17 | Note S8 | [Exact envelope inputs](../figures/author_review/disputed_membership_envelope_inputs.json) |
| 3 | Note S16, Tables S25–S26 | [Thinning aggregates](../figures/repertoire_v37/THINNING_AGGREGATES_V37.csv) |
| 4 | Notes S16–S17 | [Origin aggregates](../figures/repertoire_v37/ORIGIN_AGGREGATES_V37.csv) |
| 5 | Note S14, Table S22 | [Reported four-region score inputs](../figures/joint_repertoire_review/figure_5.csv) |

Reproduce the focused SVGs with `node scripts/render_focused_review_figures.mjs --check`. The [five-figure captions](FIGURE_CAPTIONS_JOINT_REPERTOIRE_20261207.md) define the figure estimands. Figure 5 can be replayed with `node scripts/render_joint_repertoire_figure5_20261207.mjs --check`. [Historical figures and captions](FIGURE_CAPTIONS.md) remain available for author review; those files are not yet the final journal supplementary figure numbering. Source code, aggregate artifact digests and protected replay receipts are linked in the source reports. This document is an editorial extraction of previously reported aggregates, not an independent rerun of protected input data. The original records must remain in the authorized source environment until their specific release permissions are established.


## Editorial table verification (5 December 2026)

All 20 numbered table blocks (157 body rows) were fetched back from the committed supplement and compared character-for-character with the corresponding tables at the fixed source commit. All 20 matched, including uncertainty limits, unsupported panels and original headings. The separate four-row figure index is not a numerical source table. See [table provenance](../provenance/FOCUSED_SI_TABLE_MAP_20261205.json). The Shapley paragraph above is a separately checked transcription of the archived detailed results, not a 21st table or new fit.

## Data source and release boundary

See the [source and accessibility register](../docs/B_DATA_ACCESSIBILITY_GATE_20261205.md) and [publisher metadata ledger](../provenance/B_REFERENCE_METADATA_20261205.json). The 20 numbered source tables remain unchanged. GIFT's database and package references do not replace the required primary checklist references; historical mainland donor list/reference identities, the declared version and same-version bibliography linkage have been recovered. Historical citation-text identity, island-origin source provenance, original atomic trait evidence, GBIF attribution and selected trait-source rights remain unresolved; the same-version linkage does not establish original observation identity or permissions.


## Note S16. Random thinning and recorded completion (v9)

[Full aggregate source table](../figures/repertoire_v37/THINNING_AGGREGATES_V37.csv) and [direct regional contrasts](../figures/repertoire_v37/REGIONAL_CONTRASTS_V37.csv). Source owner archive Island_B_redundancy_v9.zip, SHA256 443f11e46ef0c04c251e0ec857f3b686847a00cb3208e6010f45c8ac66b499c7; original analysis README and scripts retained in the owner archive. The provenance-sensitive output has only regional aggregates. The v9 cohort is 848, not the full 928. For each profile with mainland one-mismatch support, the probability of zero supporting species among n sampled from N, of which K support the profile, is C(N−K,n)/C(N,n). Under strata the product of probabilities is used. Marginally rare combinations can still be covered at their exact centre; the exactly-one-mismatch score does not count such hits. Model labels main/noSalix/ten/climate reflect original frozen rarity and alternate donors. The regional mean and covariate-adjusted distance slopes are distinct endpoints. Intervals are approximate as specified in Methods. Genus conditioning is not a causal intervention.

**Table S25.** Mean rare-minus-common empty-neighbourhood gap, percentage points (approximate 95% interval).

| Benchmark | Northern midlatitudes | Tropics |
|---|---:|---:|
| Observed shared species | 18.97 [15.46, 22.49] | 29.15 [23.98, 34.33] |
| Random subset | 18.99 [17.05, 20.93] | 24.73 [21.04, 28.43] |
| Residual, uniform | −0.01 [−1.95, 1.93] | 4.42 [1.99, 6.85] |
| Residual, regional frequency | 0.28 [−1.35, 1.91] | 4.57 [2.27, 6.87] |
| Residual, genus counts | 0.27 [−0.34, 0.88] | −0.14 [−0.56, 0.28] |
| All recorded | 15.22 [12.17, 18.27] | 15.99 [13.04, 18.93] |
| Gap reduction | 3.76 [1.64, 5.88] | 13.17 [7.09, 19.25] |

**Table S26.** Sensitivity of key tropical contrasts (mean and interval, pp).

| Candidate specification | Islands | Uniform residual | Genus-conditioned residual | Gap reduction |
|---|---:|---:|---:|---:|
| Five nearest | 106 | 4.42 [1.99,6.85] | −0.14 [−0.56,0.28] | 13.17 [7.09,19.25] |
| Exclude Salix | 106 | 4.41 [1.97,6.84] | −0.14 [−0.56,0.28] | 13.14 [7.08,19.20] |
| Ten nearest | 106 | 4.11 [1.92,6.31] | 0.09 [−0.33,0.51] | 11.73 [6.10,17.37] |
| Climate-selected 10 of 50 | 105 | 3.62 [1.92,5.32] | 0.28 [−0.21,0.77] | 10.63 [6.79,14.47] |

The separate 15-genus sequential support calculation is in the same aggregate table (std_total_diff, std_genus_diff, std_within_diff); ordered contributions are not percentages causally explained. Do not conflate these with the exact-one-mismatch empty gap.

## Note S17. Origin accounting and B3 progression (v13–34)

[Origin allocation](../figures/repertoire_v37/ORIGIN_AGGREGATES_V37.csv), [deletion sensitivity](../figures/repertoire_v37/ORIGIN_DELETION_V37.csv), original GloNAF source audit [Actions 50446193622](https://github.com/zuizui0223/island-B/actions/runs/50446193622). Owner archive Island_B_GloNAF_v13.zip, SHA256 b0a70ad5738d933652c1b9242a11554c51667586d7a648090024f5456ada978f. GloNAF 2.02 https://doi.org/10.5281/zenodo.17105725. Four mutually exclusive allocation categories (16.60 pp total) are previously documented introduced 3.397, native 1.081, unresolved with strict GloNAF match 0.984, and remaining unresolved 11.138 pp. No conflict relabelled. Documented introduced plus unresolved geographic matches provide 26.4% by allocation, not majority and not a causal share. Strict explicit naturalization sensitivity 0.811 pp added; broad regional matching 3.122 added. Removing known introduced from the full tropical comparison loses 1.256 pp; including strict candidates in deletion loses 1.722 pp. Without Hawaii, total rare-only completion 12.977 pp; strict expanded deletion loses 1.009 pp. Origin allocation and deletion differ because other species can cover the same target.

B3 follows the explicit chronology below; selections, source-list changes and multiple tree panels are dependent. Maintain null and fragile cases instead of treating each reevaluation as replication.
- v19: initial distance comparisons and alternate phylogenies, sensitivity to the regional source and source-sharing; [conservatism analysis branch](https://github.com/zuizui0223/island-B/tree/analysis/b3-conservatism-20261219).
- v22: regional origin modifier and rare magnoliid screening; result depends on provisional cases and source overlap; [magnoliid branch](https://github.com/zuizui0223/island-B/tree/analysis/b3-magnoliids-20261220).
- v26 and v28: coverage matching and targeted island floras. The basic 11-island panel predicted 7.85/11 after matched coverage versus 9/11 always-introduced. Strict coverage limited support; provisional Ambon/Mindanao labels not training confirmation. [Coverage](https://github.com/zuizui0223/island-B/tree/analysis/b3-coverage-20261220), [v28](https://github.com/zuizui0223/island-B/tree/analysis/b3-flora-v28).
- v29–31: island-level source and structural refinements, name-matched and regional status variants. Bali's non-Solanum native-farther comparison depended on the candidate mainland pool; disappears with stricter floral-structure matching. See [v29](https://github.com/zuizui0223/island-B/tree/analysis/b3-nonhawaii-v29), [v30](https://github.com/zuizui0223/island-B/tree/analysis/b3-bali-v30), [v31](https://github.com/zuizui0223/island-B/tree/analysis/b3-floral-structure-v31).
- v32: [six-axis reconstruction](../analysis/b3_rebuild_v32/README.md), 2,214 species, 258 profiles and 149 rare; provisional petal/corolla assignment from 30 reviews and 2,184 taxonomic proxies, 724 defaulted unresolved displays. Regional origin 36 cells/18 islands, eight wins each and two ties; mean introduced-minus-native distance +3.265/+2.290, component-sign two-sided p=.750/.875 for the correlated ALLMB/ALLOTB trees. Unknown/uncertain display and structure restriction reverses mean sign. No primary Bali match.
- v33: [relative richness and PD](../analysis/b3_predict_v33/README.md): both 6/16 correct after all-realized filler exclusions, regional status panel (four dependence groups), training-majority baseline 5/16; explicit-only 1/4 versus baseline 3/4. No supported predictive gain.
- v34: [regional candidate distances](../analysis/b3_regional_distance_v34/README.md), all-gap focal exclusion, ALLMB 3/9 distance, 6/9 richness, 5/9 PD; ALLOTB 3/9,6/9,6/9. Strict disjoint capacity one for this panel; no independent comparative prediction. Candidate regional WCVP status is not island-local naturalization.

## Note S18. Observed visitation and virtual loss (v35–36)

[Source and protocol v35](../analysis/b_functional_redundancy_v35/README.md), [aggregate moments](../analysis/b_functional_redundancy_v35/moments.json), [verified aggregate replay](https://github.com/zuizui0223/island-B/actions/runs/50598811341). EuPPollNet v1.3.0: 623,476 original interactions, exact-name species and confident identification filters; no pollen delivery measurement. Main three-axis Jaccard slopes are −0.0231 (23 sources, p=.012), noncongeneric −0.0157 (22, p=.0023), phylo −0.0110 (21, p=.0344), phylo plus degree-fixed expectation −0.0104 (21, p=.0756), six-axis phylo + degree-fixed −0.0047 (21, p=.291). Broad-four-order subset with phylogeny plus degree correction has three-axis −0.0033 (8, p=.766), six-axis +0.0067 (8,p=.333). These are exploratory source-level estimates; repeated plant identities and spatial dependence can persist. The corrected null does not preserve visitor marginal prevalence.

[v36 protocol](../analysis/b_pollinator_removal_v36/README.md), [aggregate moments](../analysis/b_pollinator_removal_v36/moments.json), [verified aggregate replay](https://github.com/zuizui0223/island-B/actions/runs/50599413882): full recorded communities, at least two trait-matched plants and five visitors per network. In the six-axis panel rare plants represent 26 rows/8 species/5 source components/5 islands versus 187 rows/24 species/15 source components on mainland. Rare-plant conditional complete-partner-loss probabilities (island vs mainland) for 50% random removal .278/.241, low observed plant-degree first .025/.040, high observed interaction weight first .594/.531. Equal-source averages, not observed extinctions. Island-by-rarity disjoint source contrasts (4 island vs 14 mainland for random, with separate paired source) yield +.112 [−.251,.475], p=.430; high-weight excess −.128 [−.668,.411], p=.520. Order-excess difference −.048 [−.136,.041], p=.230 (4 vs 12 sources). The broad-four-order sensitivity has a nominal negative order-excess interaction (−.120, p=.039), not the predicted higher island loss and not robust across panels. Exact degree matching makes random loss identical by construction and reduces island independent support; no inference of biological equivalence. Original EMLN60 (969 links, 39 plant taxa) and 71 (1,953 links, 82 plant taxa) have one and zero exact matched species and zero matched rare taxa; corrected Israeli single-visit deposition source has 2/23 matched plant names, neither rare. One six-axis rare plant in repeated annual site comparisons; no comparable rare mainland plant. No verified pollen-function mechanism.

## Note S19. Claim placement and reproducibility

Main-text scope: measured three-axis geometry, v9 regional accounting, v13 documented completion, held-out joint probability scores. Provenance and native-status bounds remain in frozen SI and original Figures 3/4 (S16/S17). Six-axis B3, visit similarity and hypothetical visitor loss remain secondary. No biological refit in v37. The GitHub workflow builds two new figures from regional aggregate tables, checks retained original figure assets and links, and tests the principal accounting identities. It does not assert source rights or complete raw-data reproducibility.

## Supplementary figure legends

### Figure S16. Documented native genus frame and regional differences

A–B: absolute rare neighborhood-only coverage, island minus donor, across the four ordered status frames (B, E, G, N), species rarity, 82 northern and 36 tropical n15 native-eligible floras. C: direct regional N contrast at n10 and n15 under both rarity definitions. A–C retain the numerical estimates and intervals of historical Figure S2 in the revised layout. D: direct n15 tropical-minus-northern opportunity decomposition, O−E and G−O under both rarity definitions; O preserves numbers of G genera in four E carrier-count strata. All intervals shown use block-equal conditional resampling; first-source contrasts remain in the source reports. G−O is not evidence of causal lineage filtering. The actual ≥50% native-resolution tropical gate is unmet. See [native frame](../evidence/NATIVE_STATUS_FRAME_RESULT_20261202.md) and [opportunity null](../evidence/STATUS_OPPORTUNITY_RESULT_20261202.md).

### Figure S17. Exact sensitivity to disputed native membership and island selection

Numerical envelopes from historical Figure S3, reflowed into the revised single-column layout. A–B: regional rare neighborhood-only differences in N and paired N−B; C–D: exact-profile counterparts (different horizontal scale). Tropical 35 fixed-eligible islands; 94 disputed island–species records, 3,348 island-local configurations, 21,682 group-qualified 30–35-island subsets retaining 15 actually resolution-qualified islands. Northern comparison held fixed at the 68 originally ≥50% resolved floras. Lines are deterministic minima and maxima, not confidence intervals; each endpoint may attain its extrema under different memberships. Both regional neighbor-only contrasts remain negative throughout; paired exact contrasts do not. Actual post-withholding tropical support remains 15/8/9, below the 30/10/10 inferential gate. See [exact envelope](../evidence/NATIVE_DISPUTED_MEMBERSHIP_ENVELOPE_RESULT_20261204.md).
