# WCVP v16 regional-compatible reconstruction — completed 2 December 2026

## Authenticated run and scope

[Run 46836566144](https://github.com/zuizui0223/island/actions/runs/46836566144), source commit bc89e152610d5f241fb49cb37f0089f15246225a; both literal and regional_v16 jobs SUCCESS. Regional artifact [15582916184](https://github.com/zuizui0223/island/actions/runs/46836566144/artifacts/15582916184), ZIP SHA256 77766acdaaa22a0aae6e2e33e452420b9b5191d68ed283a449f5442909b9613c, CRC passed. Inner anonymous_native_opportunity.json SHA256 7ddf2aa6fe993ab09a171cfa57920c9dd2173b1b70a68c515c2adee6ca2a13e1; anonymous_wcvp_reconstruction_receipt.json SHA256 36ef0360413f7444ce90c909afac223bd3c77a7b7d26e567d3e86646669f1fb9. 2,880 historical raw endpoints replayed; original parent and primary gate unchanged.

- [Official WCVP v16 (4 June 2026)](https://doi.org/10.34885/egs6-cp24) bulk SHA256 d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa matches historical pinned bulk. GSHHG 2.3.7 high resolution, TDWG commit 52da7828aba9d461dd133c27b3bd7a4407161f54.
- All original 928 island IDs matched; 8,265 mapping rows, 3,451 accepted. Mapping SHA256 e28351c297ab1ca7416b50b55a99fafd2c5d4ab6c8b984761fe987e0a57953b3 is identical to the old mapping.
- 2,155/2,234 Direct reference species matched exact accepted names (96.46%); zero ambiguous names excluded. New range SHA256 7a26239bbd1b0edabe9dd2868030f046e5371cc5eef45a157ce62f66adc59295. 25,590 unresolved island-species records now admitted solely under regional compatibility. No documented introduced records promoted. The old restricted-species resolved ledger is not recovered. New full-Direct v16 scope differs from the archived WCVP snapshot.
- Original archive remains in verified owner-only storage. No protected bytes, source identifiers or Drive identifiers released.

## Support

New minimum n eligible genera versus old minimum 30 carriers, using the same new v16 scope. Numbers are islands/blocks/first sources. Regional inference minimum 30/10/10 unchanged.

| Region | n | Old carrier floor | New genus floor |
|---|---:|---|---|
| North midlatitude | 10 | 291/35/44 | 358/49/61 |
| North midlatitude | 15 | 291/35/44 | 340/45/56 |
| Tropical | 10 | 41/22/20 | 85/35/31 |
| Tropical | 15 | 41/22/20 | 78/30/29 |
| Southern extratropical | 10 | 6/5/5 | 17/8/9 |
| Southern extratropical | 15 | 6/5/5 | 11/7/8 |
| North high latitude | 10 | 31/4/2 | 35/6/3 |
| North high latitude | 15 | 31/4/2 | 35/6/3 |

## Rare neighbor-only coverage (percentage points)

Block-equal [95% interval] / source-equal [95% interval]. Same island cohort for scope comparisons; paired deltas calculated per island.

| Region/n/rarity | Regional-compatible minus donor | Regional-compatible minus broad (paired) |
|---|---|---|
| North 10 species | −1.375 [−3.002,.124] / −1.524 [−2.888,−.168] | +1.212 [.422,1.937] / +.869 [.153,1.539] |
| North 10 genera | −1.300 [−2.944,.262] / −1.355 [−2.784,.009] | +1.186 [.270,1.946] / +.843 [.038,1.562] |
| North 15 species | −1.209 [−3.276,.834] / −1.272 [−2.976,.324] | +2.105 [1.305,2.976] / +1.663 [.984,2.361] |
| North 15 genera | −1.287 [−3.101,.529] / −.927 [−2.437,.533] | +1.818 [1.058,2.613] / +1.571 [.973,2.222] |
| Tropical 10 species | −.601 [−2.187,1.037] / −.788 [−2.340,.791] | +1.012 [−.009,2.189] / +.781 [−.084,1.749] |
| Tropical 10 genera | −1.879 [−3.313,−.478] / −1.705 [−2.964,−.407] | +.632 [−.312,1.663] / +.703 [−.034,1.558] |
| Tropical 15 species | −1.745 [−3.790,.451] / −1.785 [−3.531,.162] | +.379 [−.532,1.227] / +.362 [−.338,1.062] |
| Tropical 15 genera | −2.984 [−4.992,−1.002] / −2.554 [−4.176,−.886] | +.217 [−.632,1.017] / +.558 [−.167,1.316] |

Under the old 30-carrier floor on the new v16 scope, tropical genus-rarity n15 remains negative (−1.684 [−3.434,−.193] / −2.075 [−3.760,−.568]), as at n10; tropical species rarity is not supported under both weightings. Northern n15 deficits remain uncertain. All panels/endpoints are preserved in the anonymous JSON.

## Decision

Tropical literal-source-native neighborhood deficits are robust across two rarity definitions and n10/n15 in the larger eligible cohort; new regional-compatible tropical deficits retain only the genus-rarity result. Northern negative broad signals weaken after status restriction. Neither expanded scope establishes completeness, a formal native regional interaction, loss of exact rare combinations, evolutionary adaptation, or causal pollinator filtering. The median tropical literal-native resolved fraction on n15 islands is only 0.490. Regional range compatibility is not proof of island-native origin, especially for poorly resolved rosters. The previous failed primary is not rescued. The old ledger is missing; recovered geographic mapping and successful new reconstruction resolve practical access for the new analysis, not byte recovery of that historical ledger. Private-source replay is available beyond the old artifact expiration; future public CI access still requires an approved private runner/credential design. Final redistribution rights and author review are open.
