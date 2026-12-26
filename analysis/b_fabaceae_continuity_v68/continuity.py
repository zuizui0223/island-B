"""Pure visitor-size continuity diagnostics; no protected data or empirical fit."""
import math
from statistics import mean
def continuity(sizes, threshold=0.25):
    """Species-weighted size distribution; equal size values may repeat."""
    z=sorted(float(x) for x in sizes)
    if not all(math.isfinite(x) for x in z) or threshold <= 0:
        raise ValueError("finite sizes and positive threshold required")
    n=len(z)
    if not n:
        return dict(n=0, span=None, dispersion=None, max_gap=None, normalized_gap=None, components=0, giant_fraction=None)
    gaps=[b-a for a,b in zip(z,z[1:])]
    span=z[-1]-z[0]
    groups=[1]
    for gap in gaps:
        if gap>threshold: groups.append(1)
        else: groups[-1]+=1
    avg=mean(z)
    return dict(n=n, span=span, dispersion=mean((x-avg)**2 for x in z)**.5,
                max_gap=max(gaps) if gaps else None,
                normalized_gap=max(gaps)/span if gaps and span>0 else None,
                components=len(groups), giant_fraction=max(groups)/n)
def coverage(original, survivors, threshold=.25):
    """Fraction of the original size roster within threshold of any survivor."""
    original=list(original); survivors=list(survivors)
    if not original or threshold<=0 or not all(math.isfinite(x) for x in original+survivors):
        raise ValueError("finite nonempty original roster and positive threshold required")
    if not survivors: return dict(coverage=0., complete_loss=True)
    return dict(coverage=sum(min(abs(x-y) for y in survivors)<=threshold for x in original)/len(original),complete_loss=False)
