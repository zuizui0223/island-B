# v114: is the loss of endemism in bilateral flowers tied to missing large bees? (written after the bee lists and their status were seen; no endemism-by-bee result seen)
Seen: v113 P3 (bilateral flowers lose endemic share on far, small islands; distance and size not separable; weaker without orchids).
- Bees: country and island checklist derived from Discover Life, archived in github.com/jbdorey/BeeBDC at commit c6d7204 (2023). Large bees: genera as v66. Units mapped by hand in `run.py`; a list for several units is given to each of them and they form one cluster.
- **Introduced bees removed**: French Polynesia, all Apidae (Groom et al. 2017, 10.1111/ens.12230); Amegilla pulchra in Fiji; Xylocopa sonorina and Centris mocsaryi in the Marianas; all Bombus in New Zealand; Iceland all but B. jonellus; Faroes all. Mauritius X. fenestrata is doubtful: removed in the main run, kept in a check.
- Added because absent from the list: Galapagos, one native bee, Xylocopa darwini; Hawaii, no native large bee (native bees are Hylaeus; other-bee number set to 60).
- Units with fewer than 3 listed bees are dropped as unsurveyed. Plants, endemic, symmetry and covariates as v113, units >50 km.
- Model: v113 binomial with unit effects; bilateral x log2(native large bees + 1), with bilateral x log2(other bees + 1), x log distance, x log area, x absolute latitude held. Errors: the larger of clustering by bee list and by family; t with (bee lists - 1) df.
**P1** all bilateral genera; **P2** without orchids, most of which do not depend on these bees. Predicted positive. Holm, .05.
**Can it be judged?** If large bees and distance, area, latitude and other bees leave less than 20% of the variation in large bees free (VIF >5), or fewer than 8 lists on either side of presence, a null is "cannot be judged".
**Placebo**: animal-dispersed against other genera x large bees should show nothing.
Secondary, uncorrected: no controls; presence only; other bees; X. fenestrata kept; introduced bees kept (they came too late to shape species, so they should add nothing); legumes; far units only, raw table.
Limits: checklists are uneven, a missing record is not absence; bee genus is not measured size; bees and plants share geography; correlation, not cause.
