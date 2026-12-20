# B3 v31 | Floral structure and distant replacement

No replicated origin advantage survives the strict match. This is a post hoc refinement of the v29 filler comparison. The 37 rare targets, one-mismatch rule, original colour, form and symmetry, mainland gaps, and 117-island screen are held fixed. The 38 species entering mixed-origin comparisons were coded. Rebuilding the whole trait space would require codes for the rest of the 2,214-species pool.

## Estimand and attrition

Match fillers within island, target, original profile and added structural states. Average distances to the same mapped missing mainland neighbours, then compare introduced minus native means and weight retained cells equally per island. Positive D indicates a greater introduced distance. Absolute D up to 0.001 counts as a tie. No match is NA. Regional fills missing island status with WCVP ranges. Explicit uses the archived island labels only. Neither enforces independent establishment evidence.

| Regional ALLMB | Cells | Islands | Native farther | Introduced farther | Tie |
|---|---:|---:|---:|---:|---:|
| Original |63|17|8|9|0|
| Petal state |60|16|7|9|0|
| Petal state and corolla |32|8|4|3|1|
| Plus display architecture |1|1|0|1|0|
| Plus organ specializations |0|0|0|0|0|

The two tree panels share data. They agree on these counts. Selection and shared fillers preclude treating island signs as independent trials.

## Coding decisions

The owner sheet gives a reference per species. Codes are working morphological interpretations, including genus-level information. Petals are present, absent or undifferentiated perianth. A tepal tube or hypanthium is distinct from a corolla tube. Corolla codes are free (no common tube), short basal union, tube (developed or described tubular), na (no differentiated petals), and uncertain (excluded when required). Head displays separate staminal brushes from capitula. The strict rule also separates spikes, solitary flowers, ordinary solitary or few-flowered arrangements and clusters. These are structural proxies. Actual visitor perception is unmeasured. The individual sensitivity collapses uncondensed displays. The display-only sensitivity ignores tube status. Detail separates anther cones and coronas. Brush_equal assumes matching Acacia tubes. Individual_color removes a suspected Kalanchoe colour mismatch. Complete requires all missing mainland neighbours mapped. No_Solanum removes island fillers in that genus.

## Geographic interpretation

Bali loses the [apetalous Mallotus](https://www.iplant.cn/foc/pdf/Mallotus.pdf) versus [Plantago with a corolla tube](https://biotanz.landcareresearch.co.nz/scientific-names/4a30bffb-34bc-4820-bd52-a74c63081706) comparison. [Leea](https://www.iplant.cn/foc/pdf/Leeaceae.pdf) has basal union and attachment to staminodial tissue. The staminodial tube alone cannot demonstrate a comparable short corolla tube. Treating it as short recovers one repeated pair across Bali, Lombok and Flores. Bali D is −155.67 and −170.28 on ALLMB and ALLOTB. With 10 or 20 nearest mainland regions or 10 climate-selected regions that comparison disappears. Treating Leea as functionally free and relaxing ordinary display architecture yields a Bali tie.

Cebu changes from −4.91 to +9.59 on ALLMB after removing the free-petalled native from the match. [Cynanchum](https://apps.lucidcentral.org/rainforest/text/entities/cynanchum_ovalifolium.htm) and [Solanum](https://powo.science.kew.org/taxon/urn%3Alsid%3Aipni.org%3Anames%3A821287-1/general-information) share a short fused base and clustered display. The difference survives each mapped donor omission (+6.29 to +13.07) and removing congeners (+9.77). Only 46 of 50 donors map. The [native listing](https://www.philippineplants.org/Families/Apocynaceae.html) explicitly includes Cebu. The [naturalized listing](https://www.philippineplants.org/Families/Solanaceae.html) describes Philippine occurrence broadly and does not list Cebu specifically. This remains provisional. Strict explicit and strict complete yield no pairs.

## Reproduction

In the owner workspace run python v31/run.py then python v31/audit.py from the parent with B3_flora_v31.csv, v29/events.csv, v29/trees.pkl and v30/cells.csv. The owner archive contains the coding sheet, matched rows, cell and island outputs and donor audit. GitHub Actions scores aggregate.json and checks attrition and direction. The export stores cell count, island count, native wins, introduced wins and sum of island D. Raw floras and island records stay outside GitHub.
