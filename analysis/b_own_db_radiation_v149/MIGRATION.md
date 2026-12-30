# Article B radiation research repository migration — 2026-12-29

**Active home:** `zuizui0223/island-B`, branch `analysis/b-own-db-radiation-v149`.
**Article A and canonical own-database custody:** `zuizui0223/island`. No future B development or reruns on its historical analysis branches.
**Original source snapshot:** island branch `analysis/b-own-db-radiation-v149`, commit `70c11d67799406f3e98f1be920adcb01e3657b26`. Original v148.2 commit `96d862e72012c0d6dd6a761f3e42a5a2407a2763`.

This migration preserves v144–v149 code, protocols, anonymous outputs, and original workflow recipes; it does not change the existing B manuscript or refit the models. Earlier workflow recipes are preserved under `legacy_workflows/` and deliberately not automatically activated. Earlier artifacts stay at their original source run IDs; retention still applies. The migrated v149 workflow checks aggregate integrity, support and model-contrast identities, not confidential linkage or coordinate recovery. Cross-repo artifact authentication requires a token with read access to island Actions; the previously authenticated SHA256 remains in the receipt. A future full rerun must obtain A-source inputs by read-only, hash-verified access and preserve existing local confidentiality gates. Do not re-upload original coordinate records, species status rows, protected traits, the decryption key, or confidential intermediate outputs.

| Stage | Original island Actions run |
|---|---:|
| v146.1 raster geography | 52455864858 |
| v146.2 model replay | 52456417052 |
| v147 archives and niche estimates | 52458000535 |
| v148.1 compact niches | 52459877250 |
| v148.2 all 103 archives, encrypted derived centroids | 52517767112 |
| v149 53 common-species aggregate panels | 52535703796 |

Original A source input Git blob hashes: collection manifest `efa918fef76f47255d28ebb53737eff37769b90e`; roster `d311557334579a7efbef838cc01f927339d16f77`; geography `04fb3a8e8a1f7fb44b37231cee85b1989a366844`; effort `8abb8203dd60293eb3595a6a8daa0943cc373137`. Use exact hashes in the historical workflows rather than a moving default branch. Never copy the private inputs folder into either repository.

The term "radiation" identifies a research question, not a demonstrated mechanism. The B v149 README documents the original results and limits.
