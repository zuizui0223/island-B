# Island-B — island diversification and ecological niche evolution

**One paper, one repository.** Article B now develops the question of why taxonomic accumulation, lineage splitting and ecological differentiation need not respond to the same island conditions. It is an active research workspace, not a submitted manuscript.

## Current author-review manuscript — 2 January 2027 (v234)

**Terrain and the dual role of biotic interactions in island plant differentiation.**

The v234 integrated draft distinguishes geographic endemic accumulation from climatic and interaction-niche differentiation. It links topographic fragmentation and environmental opportunity to the two roles of biotic interactions: structural reproductive backup and opportunities for ecological differentiation. It consolidates 52 tracked result entries (43 v233 entries and nine additional entries, not independent discoveries), including matched terrain/climate comparisons, observed visitor portfolios, measured visitor morphology, within-guild partitioning and autonomous fertility.

- [Version overview and scope](manuscript/v234/README.md)
- [Manuscript (PDF)](manuscript/v234/documents/B_v234_Manuscript.pdf) · [Word](manuscript/v234/documents/B_v234_Manuscript.docx) · [Markdown](manuscript/v234/manuscript.md)
- [Supporting Information (PDF)](manuscript/v234/documents/B_v234_Supporting_Information.pdf) · [Word](manuscript/v234/documents/B_v234_Supporting_Information.docx) · [Markdown](manuscript/v234/SI.md)
- [Five main figures and Fig. S1](manuscript/v234/documents/B_v234_Figures.pdf) · [Figure data](manuscript/v234/figure_data.csv) · [Evidence audit](manuscript/v234/audit/v233_evidence_audit_JA.md)

Author-review draft; no new model fit, journal submission or author approval. The direct endemic autonomous fertility × measured pollen mobility × terrain test remains unresolved. Existing analysis files and previous manuscript versions are preserved.

## Earlier integrated research baseline — 30 December 2026

**Working question:** Do island isolation, topographic fragmentation, environmental heterogeneity and biotic interaction structure have different associations with the accumulation of endemic species and the evolution of climatic and functional niches?

The own-database radiation work (v144–v161) is the active scientific line. It integrates the original island flora, documented origin/endemicity, GBIF occurrence coordinates, measured geographical and climatic structure, species-level traits, dated plant phylogenies and positive empirical interaction records on matched species sets.

| Evidence | Current finding | Entry point |
|---|---|---|
| Endemic accumulation | Climate heterogeneity is more strongly related to endemic than total native congeners; not a speciation rate | [v155](analysis/b_own_db_radiation_v155/README.md) |
| Realized climate versus function | Heterogeneity relates more consistently to absolute climatic differentiation than structural trait divergence; availability-relative results differ | [v159 / v159.1](analysis/b_own_db_radiation_v159/README.md) |
| Dated-tree contrasts | Across 107 islands, heterogeneity predicts absolute climate BM and fixed-OU diffusion scores but not sampled splitting density; tree sensitivity supports the differential association | [v160 / v160.1](analysis/b_own_db_radiation_v160/README.md) |
| Interaction structure | Globally documented potential partner guild diversity is positively associated with endemic counts, not rate scores; actual local network and measured morphology support remains limited | [v161](analysis/b_own_db_radiation_v161/README.md) |

[Literature positioning and explicit novelty boundaries](docs/B_LITERATURE_POSITIONING_20261230.md) compares the closest studies and defines the claim and next discriminating tests. [Scientific synthesis and manuscript roadmap](docs/B_RESEARCH_DIRECTION_20261230.md) is the current entry point for interpretation and next tests. [Migration and v149 baseline](analysis/b_own_db_radiation_v149/README.md) records the provenance of the new research line. Earlier results and scripts remain available in versioned analysis folders; later versions supersede only explicitly corresponding estimates.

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

The previous editorial target and EOI preparation remain documented for the previous manuscript; this merge neither submits an EOI nor changes a journal/author decision. The v234 manuscript above is the new author-review draft; it has not been approved or sent.
