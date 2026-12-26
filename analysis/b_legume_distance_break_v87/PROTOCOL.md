# v87: does legume function fade or break with distance from a continent? (written before any break model was fitted)
Already known: legume share falls about linearly on log distance when all regions are pooled (v59); no within-island trait gaps widen (v86). No threshold has been looked at.
- P1: legume share (%) of regionally native species; all islands with >=50 native species, region fixed effects.
- P2: functional reach of island legumes, northern midlatitudes, v86 island gate. For every native legume of the WGSRPD level-2 pool, distance in (height, seed mass) space to the nearest legume on the island; reach = % of pool species within 0.5 SD. Pool fixed effects.
- Controls: log area, log native richness, four climate axes. x = log10(distance to continent + 1).
- Gradual model: linear in x. Break models: linear plus a step at tau, or linear plus a change of slope at tau. tau on 30 quantiles of x between 10% and 90%, with >=10 spatial blocks on each side.
- Statistic: largest squared block-clustered t over all tau and both forms. P from 1,999 wild block bootstraps under the gradual model, so the search over tau is paid for. Break supported if P < .025 for that outcome. Location: 90% range from 500 block resamples.
- If no break is supported, report the linear slope and its 95% interval: "no break detected", not "gradual proven".
- Secondary, uncorrected: P1 within northern midlatitudes and within tropics; P1 and P2 without richness control; P2 at 0.25 and 1 SD; P1 on islands >10 km; the same test for shares of the other largest families, to see whether any break belongs to legumes.
Limits fixed now: regional native status; distance is to the continent, not to the nearest island; records are incomplete; cross-sectional.
