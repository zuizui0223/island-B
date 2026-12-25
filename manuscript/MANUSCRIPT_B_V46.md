# Rare floral neighbourhoods on islands: random thinning and a tropical genus-associated excess

**Article type:** Research Article  
**Authors and affiliations:** [Confirm author list, order, affiliations and corresponding author.]  
**Running title:** Floral neighbourhoods on islands

## Abstract

Island floras can retain unusual floral trait combinations even when similar combinations are poorly represented. Using a reference of 2,234 angiosperm species and 928 recorded island floras, we distinguished rare combinations of colour, form and symmetry from their categorical neighbourhoods. At equal genus richness, adjusted rare-minus-common neighbourhood coverage was lower on islands than in candidate mainland pools in northern midlatitudes (−3.67 percentage points) and the tropics (−3.59), while absolute exact rare coverage was not consistently lower. Among species shared with mainland candidate pools across 848 islands, random subsampling reproduced the northern excess of empty rare over common neighbourhoods (observed minus expected −0.01 points). In the tropics, the excess was 4.42 points (95% interval 1.99–6.85), remained positive with alternative mainland pools, and was no longer evident when observed genus counts were preserved. Adding recorded island species outside the chosen mainland pools reduced the relative gap more in the tropics; documented introductions contributed, but their predominance was not established. Thus unequal neighbourhood representation can arise through random thinning alone; a further regional departure is associated with genus representation in the tropical comparison. Distinguishing these components extends source-pool comparisons to the arrangement of joint floral traits, without implying selective historical loss or reduced pollination function.

**Keywords:** functional rarity; floral traits; island biogeography; community assembly; source pools

## Introduction

Island communities are assembled from regional species pools through dispersal, establishment and persistence, but the traits represented by island floras need not be a random sample of the source repertoire. König et al. (2021) quantified representational disharmony as departures of family composition from mainland-source expectations; subsequent trait-based frameworks distinguish multiple routes to functional disharmony (Schrader et al., 2021, 2024). On Tenerife, Barajas Barbosa et al. (2023) showed that functional richness and concentration of species in trait space can coexist. Island floral research has also linked flower size, openness and colourfulness to island characteristics and climate (Trethowan et al., 2024), and documented associations between breeding system, lifespan, floral symmetry and colonisation opportunity (Zell et al., 2025). These studies motivate a different question: can the rare combinations themselves remain represented even when the combinations most similar to them are disproportionately absent?

The distinction between a rare phenotype and its surroundings has a precedent in functional rarity research. Mouillot et al. (2013) quantified trait distinctiveness and potential functional vulnerability using distances to other species, and subsequent work grouped species into functional entities and formalised dimensions of functional rarity (Mouillot et al., 2014; Violle et al., 2017). Floral morphospace is also known to be unevenly occupied (López-Martínez et al., 2024), and floral trait covariation is related to pollinator interactions (Lanuza et al., 2023). Here we ask about the *representation* of a fixed reference of rare trait combinations and their categorical neighbourhoods on islands relative to specified candidate mainland pools. A neighbourhood is the set of combinations differing on one recorded axis. It measures local variety in the categorical repertoire, not abundance-weighted distinctiveness, ecological interchangeability or realised pollination. Separating exact centres from neighbourhoods allows a test that a shift in average traits, total diversity or outer trait-space extent cannot provide on its own: whether island assembly is associated with disproportionately sparse surroundings even where rare centres remain represented.

Two processes could generate a neighbourhood deficit. First, because relatively few species in the candidate source pool may support an uncommon combination's neighbourhood, random thinning alone can generate empty neighbourhoods. Second, uneven representation of genera can alter the availability of nearby combinations even beyond that random expectation. Island species not included in the selected mainland comparison may also contribute to filling neighbourhoods; this need not imply that they are introduced, since native or endemic species may be outside the candidate lists. Introduced plants can enlarge island trait hypervolumes (Hanz et al., 2022), but filling a predefined, mainland-supported neighbourhood is a different endpoint from extending the outer trait space. The origin of such recorded completion must be assessed rather than inferred from source-list absence.

We ask three questions (Figure 1): (1) can exact rare profiles remain represented while neighbouring profiles are less well represented at equal genus richness? (2) does the empty-neighbourhood gap among island–mainland shared species exceed a random-subset benchmark, and does it persist when observed genus counts are preserved? (3) how does adding island records outside the candidate pool change the gap? The first comparison is the original geometry analysis; the second and third are retrospective analyses motivated by it. Supplementary prediction, origin and visitation diagnostics delimit the interpretation rather than serve as independent confirmation.

## Materials and methods

### Recorded floras, categorical profiles and rare-neighbourhood coverage

The GBIF island roster is traceable to 103 dated occurrence downloads; 81,635 island–species pairs occur in the 928 focal recorded island floras. The fixed reference combines direct high- or medium-quality evidence for single-state flower colour, floral form and symmetry in 2,234 species and 100 profiles. At least 30 characterized species were required on an island; 926 islands also met this criterion in the original mainland comparison. Candidate source pools comprise the five geographically nearest native mainland floras from the original GIFT extraction (Weigelt et al., 2020; Denelle et al., 2023). These are comparison pools, not proven ancestral reservoirs. The original nominal-diversity comparison rarefied each side to 30 species; marginal diversity averaged 1−Σp² across axes and joint diversity used profiles as categories.

Hamming distance is the number of categorical axes differing between two profiles. Exact coverage means an identical profile is represented; inclusive radius-one coverage permits zero or one mismatch. We distinguish the neighbourhood-only increment (inclusive minus exact) and, in the thinning analysis below, the presence of any profile at *exactly* one mismatch whether or not the centre is represented. Rarity is defined once in the fixed reference, using at most two species (29 rare profiles) or genera (37); common profiles have at least 26 species (25) or genera (11). Rarity refers to the reference, not individual abundance or extinction risk.

We estimate the probability of a profile hit when drawing n distinct genera uniformly and then one species per genus. For a profile r at radius d, let h_g be the fraction of genus g matching r and q_g=1−h_g. Coverage equals one minus the nth elementary symmetric polynomial of q_1,…,q_G divided by C(G,n). We compare rare and common means and apply the original adjustment for the number of realized distinct profiles using the uniform-k reference. This estimate is neither the count of neighbours nor the empty-neighbourhood probability in the later shared-species analysis. At n=15 the broad comparisons use 742 northern midlatitude and 106 tropical floras. We retain the 10-genus, alternative rarity definitions, conditional geographical-block and first-source weighting, 1,999-cluster-draw intervals and the 67-species sensitivity to whether composite flower heads or individual flowers define floral form of the fixed analysis. The original exact same-five-genus prospective comparison retained the same cohort in independent versus matched genus draws; both weighting intervals and the two-slot Holm criterion were required. Eight-genus and donor-reference analyses are sensitivities, not replacements for the prospective test. Full specifications and original estimates are in Supporting Information, sections 1–2.

### Random thinning and taxonomic composition

In a retrospective comparison on the same 848 northern-midlatitude and tropical island floras, we ask whether profiles with exactly-one-mismatch support in the candidate mainland pool retain any such support among its species recorded on the island. Let N denote characterized mainland candidates, n the subset shared with the focal island, and K the mainland species differing from the focal profile on exactly one axis. Only profiles with K>0 enter; the presence of an exact match neither adds support nor removes a target. Under uniform sampling of n species without replacement, the probability of no such neighbour is C(N−K,n)/C(N,n), defined as zero when n>N−K. We compare the rare-minus-common mean empty-neighbourhood probability under the null with the observed difference, then average islands equally. The null conditions on observed overlap, not the colonisation probability of an individual species.

Two alternative nulls preserve counts of shared species by mainland-recorded regional frequency or by genus, respectively, multiplying stratum-specific zero-hit probabilities. Genus conditioning retains the observed identities and counts of genera and fixes single-species strata completely. Thus residual reduction under this null is a descriptive accounting result, not proof of selective loss. We report approximate 95% intervals using the larger of the geographic-block and first-source cluster standard errors and the smaller degrees of freedom; direct regional contrasts account for shared clusters. These post-result comparisons are exploratory, not multiplicity-adjusted. Supporting Information, section 3, preserves alternatives using ten nearest mainland regions, climate-selected regions and excluding Salix.

### Completion by species outside the chosen mainland pool

Within each profile and island we recalculate the empty-neighbourhood score after adding all characterized island records outside the candidate pool to the shared species. The difference quantifies *recorded completion* of the neighbourhood, not historical rescue or colonisation. The rare-minus-common gap reduction is distinct from absolute rare-only completion.

To characterize the identity of contributing species we use the existing tropical 106-island origin audit, comprising 3,932 candidate-external island–species records. GloNAF 2.02 (Davis et al., 2025a,b) was matched by exact accepted species name and geographically corroborated list units (each polygon ≥90% overlap and intersection-over-union ≥0.80, excluding multi-island ambiguous units); the stricter sensitivity requires explicitly naturalized source lists. Regional overlaps are a broader sensitivity. Status conflicts remain unresolved, and absence from GloNAF does not identify a native. Contributions to rare-only completion are allocated equally across supporting genera and within genera; individual deletion is a separate counterfactual because other species may provide the same categorical support. We retain both estimands and do not interpret candidate-external species as immigrants.

The prior documented-native frame (B all records, E excluding recorded introduced, G restricting E to genera represented by recorded natives, N recorded natives) provides an additional conditional comparison. We retain the carrier-richness-stratified opportunity null and exact audited membership envelope; these do not establish completeness of native inventories. The minimum well-resolved tropical gate (30 islands, ten geographic blocks, ten donor groups) remains unmet. See Supporting Information, section 4 and Figures S2–S3.

Additional held-out composition predictions, phylogenetic comparisons of species contributing to neighbourhood coverage, and visitor-network diagnostics are described in Supporting Information, section 5. They are not tests of realised pollination or independent confirmation of the main comparison.

## Results

### 1. Rare centres and neighbourhoods differ in representation

Northern midlatitude floras had lower marginal and joint nominal diversity than mainland candidates (−0.02571 and −0.01420, respectively, with conditional intervals excluding zero; 743 islands); tropical intervals included zero, and southern estimates were positive on limited support. This contrasts with the shared negative radius-one adjusted rare-minus-common result in tropical and northern midlatitude floras at 15 genera: −3.59 percentage points (95% interval −4.99 to −2.24) and −3.67 (−5.22 to −2.18), respectively (Figure 2). Absolute exact rare-profile coverage was not consistently lower: genus-rarity exact contrasts were +0.46 points in northern midlatitudes and +0.04 in the tropics, whereas radius-one contrasts were −3.04 and −3.93. Both alternative rarity definitions and both weights supported negative adjusted broad radius-one contrasts. The temporary 67-species alternative coding of composite flower heads retained negative genus-rarity contrasts (re-estimated bins: −3.57 and −3.61 points for tropics and north, respectively). Thus repertoire configuration differs even in a region where overall nominal diversity need not decline.

The predeclared five-genus matched-minus-unrestricted test was not supported in either region (Figure S1). The positive tropical eight-genus sensitivity was dominated by a change in the candidate mainland side and does not show recovery of rare coverage. This failed prospective criterion is distinct from the subsequent retrospective genus-conditioned null.

### 2. Shared species reveal regional differences in the random-thinning benchmark

Among mainland-supported rare profiles, the mainland candidate pool contained fewer supporting species on average than for common profiles (31.06 versus 85.85 in northern midlatitudes; 12.16 versus 40.68 in the tropics). When only shared species were retained, the rare-minus-common empty-neighbourhood difference was 18.97 points in northern midlatitudes and 29.15 in the tropics (Figure 3A). The random thinning expectation was 18.99 and 24.73, respectively. The residual contrast was −0.01 points (−1.95 to 1.93) in northern midlatitudes and +4.42 (1.99 to 6.85) in the tropics; the direct tropical-minus-north residual was +4.43 (1.56 to 7.30, first-source clustering).

The tropical uniform residual remained positive using ten nearest mainland regions (+4.11 points, 1.92 to 6.31) or climate-selected regions (+3.62, 1.92 to 5.32; Supporting Information, Table S11). Conditioning on the number of shared species by mainland regional frequency left a positive tropical residual (+4.57 points, 2.27 to 6.87). Conditioning on genus counts instead yielded −0.14 (−0.56 to 0.28) in the tropics and +0.27 (−0.34 to 0.88) in northern midlatitudes (Figure 3B). Accordingly, the extra tropical gap is associated with the observed genus representation beyond the uniform sample-size expectation. This does not show that a process selectively removed genera, because the genus-conditioned null incorporates the observed taxonomic identity.

### 3. Completion outside the chosen mainland pool is greater in tropical floras

Adding the characterized island species absent from the chosen donor lists reduced the rare-minus-common gap from 29.15 to 15.99 points in the tropics, and from 18.97 to 15.22 in northern midlatitudes. The added species therefore reduced the gap by 13.17 (7.09 to 19.25) and 3.76 (1.64 to 5.88) points, respectively; the regional difference in reduction was +9.41 points (3.43 to 15.39, first-source clustering; Figure 4A). The remaining whole-island regional gap difference was uncertain (+0.77 points, −3.38 to 4.91). Candidate overlap was lower in the tropics (49.1% versus 81.2% of characterized island records), so the stronger recorded completion cannot be attributed exclusively to immigration or ecological replacement.

In absolute rare-only completion, the tropical mean reduction was 16.60 points. Documented introduced records accounted for 3.40 points (20.5%) under the allocation rule. Strict geographically matched GloNAF records added 0.98 points among previously unresolved statuses; the source-list-strict estimate was 0.81. Removing documented introduced records from the fixed island assemblages reduced rare-only completion by 1.26 points, and additionally removing the strict GloNAF candidates reduced it by 1.72 in total (Figure 4B). Allocation and deletion are not equivalent because contributing plants can overlap in profiles. GloNAF and previous sources are not necessarily independent; the majority of completion remains unassigned, not demonstrably native or introduced.

The documented-native frame in the earlier analysis showed a tropical-minus-north neighbourhood-only difference of −4.08 points under genus rarity (−7.91 to −0.46; 36 tropical and 82 northern islands at n15). The major ordered change occurred at the restriction to documented-native genera, not at the within-genus status restriction. Negative regional bounds persisted across 21,682 admissible cohorts in the audited membership envelope, but trait-state concordance attenuated the native contrast and the actual well-resolved tropical support is only 15 islands/8 blocks/9 sources. This conditional analysis does not establish a fully inventoried native flora; details are in Supporting Information, section 4.

## Discussion

### Unequal neighbourhood representation is not necessarily disharmony

The central finding is a distinction between exact rare centres and the representation of nearby categorical combinations. At equal genus richness, rare-centre coverage was not consistently lower in island floras, while the adjusted rare-minus-common neighbourhood contrast was negative in both focal regions. Sources with relatively few species supporting a rare neighbourhood provide fewer opportunities to retain it in a subset. The northern shared-species gap is consequently consistent with random species thinning of the chosen mainland pool. It is not evidence of a departure from random assembly. This distinction adds a configuration-based comparison to the source-pool approach of König et al. (2021) and trait-filtering frameworks (Schrader et al., 2021, 2024). It also complements research on functional rarity and uneven occupation of trait space (Mouillot et al., 2013; Violle et al., 2017; Barajas Barbosa et al., 2023): a rare centre and its surroundings need not have the same representation.

### The additional tropical gap is associated with genus composition

In the tropical shared-species comparison, the observed gap exceeded the random-subset expectation by approximately four percentage points, including when the candidate mainland pools were changed. The excess was no longer distinguishable from zero when the observed counts of genera were preserved. This observation associates the regional excess with genus representation beyond species richness, but does not establish selective loss, a dispersal mechanism or a causal fraction explained by genera. The earlier prospective same-genus comparison failed its criterion; it is not rescued by the retrospective null. Likewise, consistency with random thinning in the north does not demonstrate that historical colonisation was random.

Island records outside the chosen mainland pools reduced the relative tropical gap more than the northern gap. The lower tropical overlap makes source-list incompleteness or geographic mismatch an important alternative explanation. Introduced plants can expand island trait space (Hanz et al., 2022); our accounting shows they can also contribute to predefined neighbourhoods, but the unresolved origin records prevent attributing most completion to either native or introduced species. No historical replacement or adaptive change is inferred.

### Ecological meaning and limits

Our neighbourhood measures describe categorical floral configurations, not the abundance of potential pollinators or equivalent pollen transfer. Joint-trait predictions conditional on known taxonomy provide complementary evidence that dependence among traits matters, but neither predict colonisation nor strengthen the thinning result. Exploratory visitor overlap and virtual-removal comparisons do not establish an island-specific loss of pollination redundancy (Supporting Information, section 5). These limits are especially important for rare profiles, which are rare in the reference rather than necessarily locally scarce. Uncertain trait coding, occurrence recording, mainland pool selection and incomplete origin evidence restrict inference to the specified comparisons. Direct interaction and reproductive measurements are needed to test ecological consequences.

## Conclusion

Unequal representation of rare floral neighbourhoods can arise from random thinning alone, as in the northern shared-species comparison. Tropical island floras show a further excess relative to uniform thinning that is associated with observed genus composition and is reduced when other recorded island species are included. These results distinguish a predictable consequence of sparse source support from a region-specific departure from it, extending source-pool comparisons to the internal arrangement of floral trait combinations without claiming historical selective loss or reduced pollination function.

## Acknowledgments

[Author confirmation required: funding, acknowledgments and contributor permissions.]

## Conflict of interest statement

[Author confirmation required: declarations from all authors.]

## Data availability statement

The analyses use recorded occurrence data from GBIF, candidate mainland floras from GIFT and a species-level floral-trait compilation. The exact analysed input data are not currently available as an unrestricted public archive. [Before submission: confirm dataset-specific citations and permissions, the permanent repository identifier for releasable code and aggregates, and an approved mechanism for reviewer access to restricted inputs. No unrestricted redistribution is asserted.]

## Author contributions

[Author confirmation required: contribution roles and corresponding-author details.]

## References

- Barajas Barbosa, M. P., Craven, D., Weigelt, P., Denelle, P., Otto, R., Díaz, S., Price, J., Fernández-Palacios, J. M., & Kreft, H. (2023). Assembly of functional diversity in an oceanic island flora. *Nature*, 619, 545–550. https://doi.org/10.1038/s41586-023-06305-z

- Davis, A. J. S., Dawson, W., Essl, F., Kreft, H., Pergl, J., Pyšek, P., Weigelt, P., Winter, M., & van Kleunen, M. (2025a). Global Naturalized Alien Flora (GloNAF). Open access data to support research on understanding global plant invasions. *Zenodo*, version 2.02, dataset v3. https://doi.org/10.5281/zenodo.17105725

- Davis, A. J. S., Dawson, W., Essl, F., Kreft, H., Lenzner, B., Pergl, J., Pyšek, P., Weigelt, P., Winter, M., & van Kleunen, M. (2025b). The updated Global Naturalized Alien Flora (GloNAF 2.0) database. *Ecology*, 106, e70245. https://doi.org/10.1002/ecy.70245

- Denelle, P., Weigelt, P., & Kreft, H. (2023). GIFT—An R package to access the Global Inventory of Floras and Traits. *Methods in Ecology and Evolution*, 14, 2738–2748. https://doi.org/10.1111/2041-210x.14213

- Hanz, D. M., Cutts, V., Barajas-Barbosa, M. P., Algar, A. C., Beierkuhnlein, C., Fernández-Palacios, J.-M., Field, R., Kreft, H., Steinbauer, M. J., Weigelt, P., & Irl, S. D. H. (2022). Climatic and biogeographical drivers of functional diversity in the flora of the Canary Islands. *Global Ecology and Biogeography*, 31, 1313–1331. https://doi.org/10.1111/geb.13507

- König, C., Weigelt, P., Taylor, A., Stein, A., Dawson, W., Essl, F., Pergl, J., Pyšek, P., van Kleunen, M., Winter, M., Chatelain, C., Wieringa, J. J., Krestov, P., & Kreft, H. (2021). Source pools and disharmony of the world's island floras. *Ecography*, 44, 44–55. https://doi.org/10.1111/ecog.05174

- Lanuza, J. B., Rader, R., Stavert, J., Kendall, L. K., Saunders, M. E., & Bartomeus, I. (2023). Covariation among reproductive traits in flowering plants shapes their interactions with pollinators. *Functional Ecology*, 37, 2072–2084. https://doi.org/10.1111/1365-2435.14340

- López-Martínez, A. M., Magallón, S., von Balthazar, M., Schönenberger, J., Sauquet, H., & Chartier, M. (2024). Angiosperm flowers reached their highest morphological diversity early in their evolutionary history. *New Phytologist*, 241, 1348–1360. https://doi.org/10.1111/nph.19389

- Mouillot, D., Bellwood, D. R., Baraloto, C., Chave, J., Galzin, R., Harmelin-Vivien, M., Kulbicki, M., Lavergne, S., Lavorel, S., Mouquet, N., Paine, C. E. T., Renaud, J., & Thuiller, W. (2013). Rare species support vulnerable functions in high-diversity ecosystems. *PLOS Biology*, 11, e1001569. https://doi.org/10.1371/journal.pbio.1001569

- Mouillot, D., Villéger, S., Parravicini, V., Kulbicki, M., Arias-González, J. E., Bender, M., Chabanet, P., Floeter, S. R., Friedlander, A., Vigliola, L., & Bellwood, D. R. (2014). Functional over-redundancy and high functional vulnerability in global fish faunas on tropical reefs. *Proceedings of the National Academy of Sciences of the United States of America*, 111, 13757–13762. https://doi.org/10.1073/pnas.1317625111

- Schrader, J., Wright, I. J., Kreft, H., & Westoby, M. (2021). A roadmap to plant functional island biogeography. *Biological Reviews*, 96, 2851–2870. https://doi.org/10.1111/brv.12782

- Schrader, J., Wright, I. J., Kreft, H., Dixon, K., Gallagher, R. V., Andrew, S. C., Weigelt, P., & Westoby, M. (2024). Trait filtering in island floras: A conceptual framework. *Journal of Biogeography*, 51, 1596–1606. https://doi.org/10.1111/jbi.14703

- Schrader, J., Coleman, D., Zelený, D., Kreft, H., & Westoby, M. (2025). Resurveyed island vegetation reveals that species colonisation and extinction probabilities are linked to traits. *Ecology Letters*, 28, e70223. https://doi.org/10.1111/ele.70223

- Schrader, J. (2026). Trait-based island biogeography as a tool for studying future ecological communities. *New Phytologist*, 249, 751–757. https://doi.org/10.1111/nph.70551

- Trethowan, L. A., Jennings, L., Bramley, G., Briggs, M., Clark, R., Dawson, S., Fontaine, M., Heatubun, C., Lewis, G., Lucas, E., Moore, A., Pearce, L., Puglisi, C., Utteridge, T. M. A., Wanma, J., & Rustiami, H. (2024). Island area, isolation and climate effects upon flower traits in a megadiverse archipelago. *Journal of Biogeography*, 51, 1659–1669. https://doi.org/10.1111/jbi.14751

- Violle, C., Thuiller, W., Mouquet, N., Munoz, F., Kraft, N. J. B., Cadotte, M. W., Livingstone, S. W., & Mouillot, D. (2017). Functional rarity: The ecology of outliers. *Trends in Ecology & Evolution*, 32, 356–367. https://doi.org/10.1016/j.tree.2017.02.002

- Weigelt, P., König, C., & Kreft, H. (2020). GIFT – A Global Inventory of Floras and Traits for macroecology and biogeography. *Journal of Biogeography*, 47, 16–43. https://doi.org/10.1111/jbi.13623

- Zell, A. N., Miranda, C. H., Grady, E. L., Grossenbacher, D. L., & Igić, B. (2025). Island colonization in flowering plants is determined by the interplay of breeding system, lifespan, floral symmetry, and arrival opportunity. *New Phytologist*, 245, 420–432. https://doi.org/10.1111/nph.20234


## Figure legends

### Figure 1. Conceptual distinction between centre representation, neighbourhood representation and thinning expectation

Illustrative categorical profiles, not observed data. The orange diamond is a rare centre; blue circles differ from it on exactly one trait axis. An island subset can retain the centre without retaining any neighbouring profile. A rare neighbourhood with few supporting species has a higher probability of being empty under random sampling than a common neighbourhood with many supporting species. Observed minus expected differences isolate departures from the specified benchmark, not historical processes. The main analyses separately quantify inclusive radius-one coverage and exactly-one-mismatch empty neighbourhoods.

### Figure 2. Rare-profile geometry, not uniform trait loss

A–B: raw rare-profile coverage at exact radius zero and inclusive radius one, using fixed species-count and genus-count rarity, respectively. C–D: corresponding profile-count-adjusted rare-minus-common scores. Each contrast is island minus candidate donor, percentage points; block-equal point estimates and reported conditional 95% cluster intervals. All four panels use 15 distinct genera and one species per genus, 742 northern midlatitude and 106 tropical broad-recorded floras. Radius one includes exact hits; these are not paired increment intervals. The paired increment and source-equal estimates are reported in Supporting Information. The negative tropical genus-rarity adjusted exact gap in D coexists with uncertain absolute rare exact coverage in B; it is predominantly associated with elevated common coverage. The two estimands are distinct.

### Figure 3. Regional neighbourhood gaps compared with random thinning
Panel A compares the rare-minus-common percentage-point difference in empty exact-one-mismatch neighbourhoods among shared island–mainland species with the analytical random subset expectation for the same number of shared species. Panel B shows the observed minus expected contrast under progressively different null constraints: uniform species count, counts by mainland regional occurrence frequency, or counts by genus. Only mainland-supported profiles enter; exact matches are not counted as neighbourhood support. Island-equal means, 742 northern midlatitude and 106 tropical island floras; intervals are approximate 95% based on the larger of the two cluster SEs and smaller degrees of freedom. This is a descriptive thinning benchmark, not a test of historical loss.

### Figure 4. Recorded completion of neighbourhoods by island species absent from candidate mainland pools
A: shared-species and all-recorded rare-minus-common empty-neighbourhood differences and their paired reduction, on the same 848 island floras and weighting as Figure 3. B: absolute rare-only completion in 106 tropical floras, not the rare-minus-common endpoint in A. The top bar allocates all completion among documented introduced, documented native, unresolved with strict geographical GloNAF match and remaining unresolved records; the lower bar shows lost completion after deleting documented introduced records, and the additional loss when strict GloNAF-matched unresolved candidates are also deleted. The latter is a fixed-roster counterfactual, not the same estimand as allocation. Stacked portions are accounting categories, not inferred causal shares. No intervals for B; descriptive totals. Absence from candidate donor lists does not establish introduction.
