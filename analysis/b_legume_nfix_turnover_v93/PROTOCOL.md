# v93: at what distance do introduced nitrogen-fixing legumes outnumber native ones? (written before any share or crossing point was computed)
Seen beforehand: v90 to v92 (in the tropics native nodulating legumes fall and introduced ones rise with isolation; raw counts by distance band for all legumes).
- Nodulating legumes: genus classes of v92, unsure genera dropped. Introduced = WCVP introduced and listed by GloNAF 2.02 as naturalized or invasive in a region holding the island (v90 rule). Islands without a GloNAF list dropped.
- Outcome: introduced share of nodulating legume species, islands with >=5 such species.
- Model: binomial GLM on log distance with v87 controls, block-clustered.
- **P1 (tropics)**: slope above zero, 95% interval.
- **P2 (tropics), crossing distance**: natural-cubic-spline (3 df) version of the model, predictions averaged over the observed controls; first distance at which the introduced share passes 50%. 500 block resamples. Reported as located only if >=90% of resamples cross inside the observed distances; otherwise "not located".
- **P3 (tropics), abrupt or gradual**: v87 break test on the share (%), P < .05.
- Support: >=60 islands, >=20 blocks.
- Secondary: all WCVP-introduced records; without the Pacific (level-1 region 6); northern midlatitudes; all regions; non-nodulating legumes; **all other plant families on the same islands** (WCVP introduced), to see whether the change belongs to legumes.
Limits: species numbers, not cover, biomass or nitrogen; origin is regional; introductions follow people; cross-sectional, so replacement in time is not observed.
