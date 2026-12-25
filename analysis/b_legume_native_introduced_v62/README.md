# v62 result: the native-against-introduced contrast is not supported

Protocol frozen before the run (commit ed1348d). After that commit, and before any estimate, *Amherstia* and *Acrocarpus* (introduced-only, non-nodulating groups) were added to the class list as the protocol provided.

**Decision: neither A nor B met.**

| Contrast (log-odds per SD of isolation, 97.5% interval) | Native slope | Introduced slope | Native minus introduced |
|---|---:|---:|---:|
| A. Hydrochorous share, 153 islands | +0.49 [0.24, 0.75] | +0.49 [-0.15, 1.13] | 0.00 [-0.76, 0.77] |
| B. Non-nodulating share, 204 islands | -0.19 [-0.36, -0.03] | -0.05 [-0.22, 0.12] | -0.14 [-0.31, 0.03] |

- Native legumes again show more sea dispersal on remote islands (21% to 53%).
- Introduced legumes contain few hydrochorous species (1% to 7%), so their slope is very imprecise. A difference is neither shown nor excluded.
- Introductions show no sign of partner limitation along isolation. Records include cultivated plants, which may not depend on establishing.
- Descriptive only: non-nodulating species are a larger share of introduced than of native legumes at both ends of the gradient (about 26% against 14%). *Senna* accounts for much of this.

# Audit of v59

- Exact replay: identical output.
- Nodulation classes: seven non-nodulating genera had been left as nodulating. Correcting them changes almost nothing (-0.087 [-0.235, 0.062]).
- Leaving out any one spatial block: -0.117 to -0.057. Any one of the 25 commonest non-nodulating genera: -0.161 to -0.024.
- **Islands beyond 100 km: +0.071 [-0.059, 0.202].** The sign turns to the one the rhizobia hypothesis predicts, but the interval includes zero.

v59 stands as "not supported", but not as evidence against a role for rhizobia.
