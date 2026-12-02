# First actual Hawaii form acquisition and DCSR filtered-export pilot — 2 December 2026

Protocol c738b94558e4b9bf0e8e225258b7093b0b41af35, source implementation b694b7b1c75bd5549401b9662a67f1283f89dc17; [run 46880375714](https://github.com/zuizui0223/island/actions/runs/46880375714) completed successfully at the workflow level. Both artifacts were downloaded and their whole-ZIP SHA256 and CRC checked.

| Receipt | Artifact | ZIP SHA256 | Inner JSON SHA256 |
|---|---|---|---|
| Hawaii form acquisition | 15601404461 | 65b38081732b0e331e001936f8ef56077e1e6fd79dcdd96917aadb12a8e77d44 | 7311841aafb9ff8ada3d995a381b7bb678b3194907d5d37d32121ca1adf115ae |
| DCSR filtered export | 15601079978 | a2cf7c0d06c997193b8618c7c401d048e34cd6aafc75507bb261ebc0c372687a | b2be6ed8ceeec69355198420e5f1bea1ec8d8b388d71c6f75caa61045a42d996 |

## Hawaii

Original protected input hashes, 928 parent islands, 2,234 complete Direct species, exact six Hawaiian island polygons and all 76 missing-one cells reproduced before acquisition. The fixed form target has 49 taxa. The official Smithsonian [accepted-name list](https://naturalhistory2.si.edu/botany/hawaiianflora/allthelist2.htm), dated 2010, returned HTTP success (SHA256 157f0b3088ef6fddbb505ee3f661bfd41856d5d576a5718e385547df78572e1a). Exact matches for 41 of 49, all 41 publicly indexed detail links accessed; all 41 failed the species page identity gate. Eight had no exact index match. No species-level explicit morphology candidate passed. The 41 identity failures do not distinguish changed HTML layout from error/interstitial pages or missing record identity; do not infer that the source lacks floral data. Neither scraping success nor workflow success means acquired evidence. Zero traits promoted, zero roster changes, zero origin labels added. No review packet with actual evidence was produced; the empty packet hash is 4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945.

## DCSR

[Official data access](https://www.dutchcaribbeanspecies.org/content/access-data) explicitly allows filtered exports up to 5,000 results and states that the tab-separated export has scientific name, preferred English name and a taxon page URL. [Presence definitions](https://www.dutchcaribbeanspecies.org/content/presence-and-distribution-information) distinguish island-level codes but include vagrants/incidental arrivals or escapes. Therefore occurrence/establishment needs qualification; neither code proves a self-sustaining island population in every case.

The actual public search page returned HTTP 200 in all four frozen slots, but the Playwright pilot timed out before verifying the selection of the public native select. Aruba 227/228 and Bonaire 230/231 each failed; no official filter-bound CSV was acquired or accepted. The original HTML audit exposed the select but this test did not establish that it is visible in the browser or correctly bound to the applied filter. Do not force hidden controls or guess URL parameters. No status assignments.

## Repair

A separate public-only source layout diagnostic was launched at source commit de127f04910d6ba5e5dd6e9752a28ed5e75c9dda, [run 46881101601](https://github.com/zuizui0223/island/actions/runs/46881101601). It inspects two independently chosen public Smithsonian example records and the actual DCSR/Bishop Museum HTML and browser frame/control structure without protected inputs, to distinguish page-layout failures from missing content or hidden/custom controls. Do not repeat bulk target-page calls before diagnosis. Bishop Museum [Plants of Hawai'i](https://www.plantsofhawaii.org/about-us) supplies taxon descriptions and is a newer alternative. University of Hawai'i [Native Hawai'i Plants](https://nativeplants.hawaii.edu/plants/) provides a public browse index and is an additional lead (cultivation context must not be treated as wild species evidence). Public flora links and source evidence rights need review. No new scientific finding or primary promotion.
