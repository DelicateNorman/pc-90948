# Work log

All entries refer to 26 December 2026 UTC. The [action log](trace/actions.jsonl) records selected operations with their original timestamps.

## Baseline and new bounds

The official problem page listed PC-90948 as open. Proposal #8471 was accepted. A repository search for the problem number did not turn up another solution. We read the model and compared our normalization with Sections 2–4 of den Hollander and Pétrélis, arXiv:2612.32509v1. Their Theorem 4.3 gives lower and upper scales $e^{-2\alpha}$ and $e^{-\alpha/2}$. Remark 5.1 explains the large-pattern difficulty.

For the lower bound, allowing a different height at each interior endpoint makes a unit height change cost at most two sites across two planes. Correlating heights between planes captures entropy at scale $e^{-\alpha}$. After comparing several finite trial distributions with exact rational arithmetic, we used weights proportional to the squares of $(1,3,6,6,3,1)$. The two orientations require simultaneous reversal on alternate edges. We used common end heights and pooled lengths before applying the thermodynamic limit.

The independent-column count in Section 7.2 of the reference can cost order $e^{-\alpha/2}$ per column. In the new count a height mismatch can persist at no further cost, but only inside a run of equal intervals. A defect pair therefore has to be counted together. We used inverse square roots of run lengths and a separate treatment of any final unclosed mismatch. The provisional one-run estimate needed a correction when removing a singleton between long runs of the same letter. We included the adjacent runs and checked an explicit counterexample to the shorter estimate. A Gram representation allows arbitrary starting heights after splitting a path into blocks. Unequal numbers of columns produce an exact tensor factor in the extra stretches.

## Independent checks

* Exhausted all 1,155 alphabet equality types through seven letters, including simultaneous changes to fresh letters. Integer upper rounding was used for ratios of square roots.
* Counted nearest-neighbor contacts directly in the lattice, independently of the energy-deficit and symmetric-difference formulas. Checked 131,769 ordered pairs, including unequal column counts. All 66,429 pairs with equal column counts passed the defect grouping tests.
* Tested 125 three-run merger configurations and 227 terminal mismatch configurations. Tested column multiplicities for 410 combinations of incoming height and interval. These checks do not assume that matching a column makes the heights equal.
* Used cut probabilities and, separately, a triple-height sum of contacts to get $B=6201/4232$. Recomputed the full entropy and log-weight rate by 80-digit decimal arithmetic at four test values of $s$, down to $10^{-25}$. The analytic lower bound uses the rational coefficient $184/159$.
* Negative controls reject a single-run bound omitting neighbors, a bound charging every mismatched height, omission of the reversal and the incorrect inequality $(39/23)/B\ge7/6$.
* Reviewed the sign of the convexity inequality. The bound applies at $0\le\beta\le ce^{-\alpha}$ for every fixed $0<c<184/159$ and sufficiently large $\alpha$. It does not reach the critical point, and neither order of transition is inferred.
