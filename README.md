# Island-B — Island plant endemism coexists with shared pollination niches

**One paper, one repository.** Article B v239 is the current author-review candidate for Nature Ecology & Evolution (Article). Article A v09 remains separate in island.

## Current manuscript — v239 (2 January 2027)

One story: oceanic islands accumulate geographically distinct endemic plants while sharing pollination niches. The five comparisons trace geographic subdivision and climatic differentiation, interaction concentration, functional sharing across islands, the two roles of partner diversity, and reproductive assurance. The narrative and literature positioning are revised from v238; numerical evidence and sample definitions are unchanged.

- [Complete v239 package](manuscript/B_v239/README.md)
- [Article (PDF)](manuscript/B_v239/documents/B_v239_Manuscript.pdf) · [five figures](manuscript/B_v239/documents/B_v239_Figures.pdf) · [Supporting Information](manuscript/B_v239/documents/B_v239_Supporting_Information.pdf) · [cover letter](manuscript/B_v239/documents/B_v239_Cover_Letter.pdf)
- [Literature positioning (DOI-linked)](manuscript/B_v239/audit/literature_positioning_v239.md) · [v238-to-v239 evidence map](manuscript/B_v239/audit/v239_edit_map.md)
- [v238 preserved](manuscript/B_v238/README.md) · [Evidence audit (Japanese)](manuscript/B_v238/audit/v238_evidence_audit_JA.md) · [version allocations, v149–237](manuscript/B_v238/audit/version_coverage_v149_v237.csv)
- [Source-based verification script](manuscript/B_v239/source/verify_package.py)

The 425-island core and 440-island extension are distinct inventories; matched model supports are provided in the manuscript and SI. Observed visitor associations, structural alternatives and experimental reproductive capacity are distinct. No new biological model was fitted, and no journal submission was performed.

---

## Historical research direction — 30 December 2026 (v149–v161 baseline)

**Working question:** Do island isolation, topographic fragmentation, environmental heterogeneity and biotic interaction structure have different associations with the accumulation of endemic species and the evolution of climatic and functional niches?

The own-database radiation work (v144–v161) was the initial integrated scientific baseline. It integrates the original island flora, documented origin/endemicity, GBIF occurrence coordinates, measured geographical and climatic structure, species-level traits, dated plant phylogenies and positive empirical interaction records on matched species sets.

| Evidence | Current finding | Entry point |
|---|---|---|
| Endemic accumulation | Climate heterogeneity is more strongly related to endemic than total native congeners; not a speciation rate | [v155](analysis/b_own_db_radiation_v155/README.md) |
| Realized climate versus function | Heterogeneity relates more consistently to absolute climatic differentiation than structural trait divergence; availability-relative results differ | [v159 / v159.1](analysis/b_own_db_radiation_v159/README.md) |
| Dated-tree contrasts | Across 107 islands, heterogeneity predicts absolute climate BM and fixed-OU diffusion scores but not sampled splitting density; tree sensitivity supports the differential association | [v160 / v160.1](analysis/b_own_db_radiation_v160/README.md) |
| Interaction structure | Globally documented potential partner guild diversity is positively associated with endemic counts, not rate scores; actual local network and measured morphology support remains limited | [v161](analysis/b_own_db_radiation_v161/README.md) |

[Literature positioning and explicit novelty boundaries](docs/B_LITERATURE_POSITIONING_20261230.md) compares the closest studies and defines the claim and next discriminating tests. [Scientific synthesis and manuscript roadmap](docs/B_RESEARCH_DIRECTION_20261230.md) documents the earlier interpretation and research roadmap. [Migration and v149 baseline](analysis/b_own_db_radiation_v149/README.md) records the provenance of the new research line. Earlier results and scripts remain available in versioned analysis folders; later versions supersede only explicitly corresponding estimates.

### Scope of inference

Species accumulation, sampled lineage splitting, and realized niche differentiation are separate estimands. Sampled splitting density is not in-situ speciation or net diversification. BM/OU contrast scores from extant species and modern distributions are not proof of adaptation; fixed OU scores do not identify selection. Actual island interactions must be distinguished from globally documented potential partner portfolios, and guild diversity from directly measured functional diversity. The effects of drift, gene flow, founder events, and local interaction simplification remain hypotheses, not demonstrated mechanisms. Geographic associations do not identify causation.

### Repository roles and reproduction

- **island** remains Article A (reproduction and floral-trait responses to isolation), and canonical custodian of existing owner data. This repository **island-B** owns the B research line; no modification to island is needed for this integration.
- Public-source acquisition workflows and private owner-local scientific joins are distinct. Original protected records, private keys and exact taxon/site rows are not transferred by this merge. Aggregate verification does not rerun all raw biological fits.
- [Integrated aggregate verification](.github/workflows/b-radiation-integrated-verify.yml) checks the migrated and later B evidence against their respective archived outputs, on pull requests and main updates. Source acquisition remains separate.

## Retained author-review manuscript and editorial history

The 7–10 December repertoire-focused manuscript, *Joint trait structure and the representation of floral repertoires in island floras*, remains intact as the previously prepared author-review candidate. Its 928-island evidence on joint floral trait structure informs the ecological context, but is not automatically combined with the newer rate analysis.

- [Prior manuscript](manuscript/MANUSCRIPT_JOINT_REPERTOIRE_20261207.md)
- [Prior SI](manuscript/SUPPLEMENTARY_INFORMATION_JOINT_REPERTOIRE_20261207.md)
- [Prior figure captions](manuscript/FIGURE_CAPTIONS_JOINT_REPERTOIRE_20261207.md)
- [Complete historical README and submission preparation records](README_REPERTOIRE_ARCHIVE.md)

The previous editorial target and EOI preparation remain documented for the previous manuscript; this merge neither submits an EOI nor changes a journal/author decision. The v238 author-review manuscript is now prepared; author approval and submission remain outstanding.
