# v109 result: the general break near 1,000 km is not confirmed in GIFT; a rise in sea-dispersed plants beyond 1,000 km is found in both data sets
Rules pushed before either result (2d4d796). GIFT: Actions run 52088307098, 401 islands (152 in 45 cells beyond 1,000 km).
## A. Break in the link to the mainland: **fails in GIFT**
Step at 1,000 km -0.9 [-6.1, 4.3] points; the first data set had +6.8 [3.8, 9.8]. The GIFT interval excludes the first estimate, so this is a disagreement, not only low power. Searched break P = .36. By the rule, the v108 break stays a pattern of one data set and is not a main result of B.
## B. Dispersal
- First data set, B2 passes narrowly: departure shrinks by 3.3 points [0.04, 6.5], explained share 58%. In GIFT there is no break to explain, so its "explained share" has no meaning.
- **B1, sea dispersal rises beyond 1,000 km in both**: first +2.3 points [0.8, 3.7], Holm .008; GIFT +3.6 [1.4, 5.7], Holm .007. Island share minus mainland share, adjusted: about 2-3 points nearer, 4-8 beyond.
- GIFT only: animal +11.1 [1.6, 20.7], Holm .046; self -10.4 [-16.8, -4.0], Holm .007. Same directions but unclear in the first data set. Wind: no change in either (the prediction of more wind dispersal is not supported).
## Post hoc (first data set; `posthoc.py`)
Sea dispersal without legumes +1.9 [0.5, 3.2]; cut at 500 km -0.04 (none), 1,500 km +3.7; without the Pacific +1.5 [0.2, 2.8]; tropics alone +1.5 [-0.5, 3.6], unclear.
Limits: GIFT shares islands with the first data set; only 98 and 86 far islands have enough known modes; most modes come from species or genera sampled elsewhere; sea-dispersed plants are few (single-digit percent of a flora).
