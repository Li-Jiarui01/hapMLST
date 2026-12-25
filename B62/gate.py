"""Adaptive read-linkage policy. Inputs are measured counts and per-molecule observations only."""
import numpy as np
from coverage_qc import coordinates

CUT=40.0
MIN_DEPTH=5.
BREADTH=.90
MIN_MULTI=20
MIN_FRACTION=.10

def screen(sp,n):
    first,_,loc=coordinates(sp)
    v=n[first]
    covered=v>0
    breadth=float(covered.mean())
    depth=float(np.median(v[covered])) if covered.any() else 0.
    reason='evaluate_linkage'
    if not covered.any():reason='no_coverage'
    elif depth>=CUT:reason='high_depth'
    elif depth<MIN_DEPTH:reason='sparse_depth'
    elif len(np.unique(loc[covered]))<len(np.unique(loc)):reason='missing_locus'
    elif breadth<BREADTH:reason='low_breadth'
    return dict(gate_median_depth=depth,gate_breadth=breadth,gate_discriminating='NA',
        gate_fraction='NA',gate_reason=reason,ranking_mode='none' if not covered.any() else 'fixed')

def decide(info,m,h):
    if info['gate_reason']!='evaluate_linkage':return info
    valid=(h>=2)&(np.ptp(m,axis=1)>0)
    k=int(valid.sum())
    rate=k/max(len(h),1)
    ok=k>=MIN_MULTI and rate>=MIN_FRACTION
    return dict(info,gate_discriminating=k,gate_fraction=rate,
        gate_reason='supported' if ok else 'weak_linkage',ranking_mode='linked' if ok else 'fixed')
