---
title: "The strong-coupling scale of collapse for a three-dimensional partially directed polymer"
author: "Xinglang Zhang and Zhiqing Cui"
date: "26 December 2026"
geometry: margin=26mm
fontsize: 11pt
---

# Result and scope

For the 3D interacting partially directed self-avoiding walk of den Hollander and Pétrélis [1], let $F(\alpha,\beta)$ be the free energy in excess of $\alpha+\beta$ and $\beta_c(\alpha)$ the boundary of its zero set at fixed interplane coupling $\alpha$. We prove
$$
 \frac{184}{159}\le
 \liminf_{\alpha\to\infty} e^\alpha\beta_c(\alpha)
 \le \limsup_{\alpha\to\infty} e^\alpha\beta_c(\alpha)
 \le 2^{25}.                                                        \tag{1}
$$
In particular $\log\beta_c(\alpha)/\alpha\to-1$. The upper constant is deliberately loose. The bounds in [1, Theorem 4.3] have different exponential scales, with respective leading terms $e^{-2\alpha}/2$ and $2e^{-\alpha/2}$. We also get $F(\alpha,0)=\Theta(e^{-\alpha})$ and a uniformly negative bound on the slope in $\beta$ on part of the extended side.

This is a partial answer to PC-90948. It concerns large patterns in the strong-coupling regime singled out in [1, Remark 5.1]. The slope estimate below stops short of criticality. We do not determine the order of the transition.

## Notation

A planar pattern $x$ of $N\ge1$ columns has integer heights $h_0=0,h_1,\ldots,h_N$ and stretches $\ell_i=h_i-h_{i-1}$. Its column word has letters $I_i(x)$, the unordered closed integer intervals with endpoints $h_{i-1},h_i$. Write
$$
 t(x)=\sum_{i=1}^N(1+|\ell_i|),\quad
 b(x)=t(x)-H(x)=N+\tfrac12\sum_{i=0}^{N}|\ell_i+\ell_{i+1}|,
 \qquad \ell_0=\ell_{N+1}=0,
$$
where $H$ counts intraplane contacts. The involution $R$ reverses and negates the stretches and preserves both $t$ and $b$. Write $d(x,y)=\sum_i|I_i(x)\triangle I_i(y)|$, padding the shorter word with empty sets. The contact count across consecutive planes is $(t(x)+t(y)-d(Rx,y))/2-1$.

Put $s=e^{-\alpha}$ and $q=\sqrt{s}$. For a stack of $r$ patterns $x_1,\ldots,x_r$, total length $L=\sum_jt(x_j)$, its contribution to the partition sum multiplied by $e^{-(\alpha+\beta)L}$ is exactly
$$
 s^{r-1} q^{t(x_1)+t(x_r)}
 \prod_{j=1}^r e^{-\beta b(x_j)}
 \prod_{j=1}^{r-1} q^{d(Rx_j,x_{j+1})}.                              \tag{2}
$$
We use existence of the limiting normalized log partition sum $F$ and its nonnegativity, convexity, monotonicity and unit Lipschitz bound in $\beta$ from [1]. All operator norms below are on counting-measure $\ell^2$.

# Lower bound from correlated stacks

Suppose $0<s<1/3$. Use heights in $\{0,1,\ldots,5\}$, with $h_0=h_N=0$. Choose a stationary Markov chain along the stack independently for each interior height $h_i$, $1\le i<N$. With $v=(1,3,6,6,3,1)$ and $\pi_a=v_a^2/92$, use transitions
$$
 P_{ab}=s v_b/v_a\quad (|a-b|=1),\qquad
 P_{aa}=1-s r_a,\qquad r_a=\sum_{b:\,|a-b|=1}v_b/v_a
$$
and zero otherwise. These are stochastic since $r_a\le3$, with detailed balance for $\pi$. Call these auxiliary patterns $y_j$. Take $x_j=y_j$ on odd planes and $x_j=Ry_j$ on even planes. The construction is injective on arrays of heights.

For two such patterns, simultaneous reversal is the same permutation of columns because the end heights are zero. Thus in (2) we can use $d(y_j,y_{j+1})$ on every edge. Changing one integer endpoint of a column by a unit changes exactly one site, including when the interval becomes a singleton. The triangle inequality gives
$$
 d(y_j,y_{j+1})\le 2\sum_{i=1}^{N-1}|h_i^j-h_i^{j+1}|.
$$
Each interior height therefore pays at worst a factor $s$ on each step at which it moves. The entropy per step, minus this mean log cost, is
$$
 A(s)=-\sum_{a,b:P_{ab}>0}\pi_aP_{ab}
 \log\frac{P_{ab}}{s^{|a-b|}}
 =-\sum_a\pi_a(1-sr_a)\log(1-sr_a)
 \ge s(1-3s)\frac{39}{23}.                                          \tag{3}
$$
The off-diagonal terms cancel by reversibility, and $\sum_a\pi_ar_a=2\sum_{a=0}^4v_av_{a+1}/92=39/23$.

In a plane the interior heights are independent with law $\pi$. Since $\ell_i+\ell_{i+1}=h_{i+1}-h_{i-1}$ for $1\le i<N$, only bounded endpoint terms are exceptional. Hence
$$
 \mathbb E b(x_j)=B N+O(1),\qquad
 B=1+\tfrac12\sum_{a,b}\pi_a\pi_b|a-b|=6201/4232.
$$
Let $r=N\to\infty$ at fixed couplings. Sum the normalized weights over these stacks, pooling the lengths $N^2\le L\le6N^2$. By Jensen applied to the weight divided by the array probability, the log of this sum is at least the expected log weight plus the entropy of the array. Initial entropy is nonnegative, the outer factors in (2) cost $O_\alpha(N)$, and the transition contribution including its entropy is at least $(N-1)^2 A(s)$. The resulting lower bound is $N^2[A(s)-\beta B]+O_{\alpha,\beta}(N)$. There are at most $6N^2$ distinct lengths. If the bracket is positive, taking a maximizing length and using existence of the limit gives
$$
 F(\alpha,\beta)\ge \frac{[A(s)-\beta B]_+}{6}.                     \tag{4}
$$
When the bracket is nonpositive this follows from nonnegativity. This proves $\beta_c\ge A(s)/B$ and gives the lower bound in (1).

# Upper bound via a weighted count of changes

For two patterns with $n$ columns define the matrix $K_n(x,y)=q^{d(x,y)}$. Our main estimate is
$$
 \|K_n\|\le 2\exp(2^{25} q^2 n)\qquad (0<q\le 1/4096).             \tag{5}
$$
A separate column count loses a power of $q$. The issue is that two paths can disagree in height throughout a long stretch while producing exactly the same column word. We use the lengths of constant runs of letters to control this phenomenon.

## A word estimate

For any word $w$ of length $n$ over any alphabet let
$$
 W(w)=\prod_{D}|D|^{-1/2},
$$
where $D$ ranges over its maximal constant runs. Let $u_i(w)$ be the supremum of the ratio $W(w')/W(w)$ for changing the letter at $i$ to a different letter. Let $u_{ij}(w)$ use two changes, at $i<j$. Enlarging the alphabet is allowed. We claim

* For any run $D$ of length $m$, write $M_D$ for the total length of $D$ and its two neighboring runs, omitting absent neighbors. The sum of $u_i$ on $D$ and the two adjacent positions, when present, is at most $16\sqrt{M_D}$.
* Summed over all $i<j$ such that the open gap $i+1,\ldots,j-1$ is constant (including empty), $u_{ij}$ has sum at most $4096 n$.

To see the first bound, for an interior position splitting the run into lengths $a,b\ge1$ with $a+b=m-1$, the ratio is $\sqrt{m/(ab)}$. On $a\le b$, $b\ge m/3$, so summing both halves costs at most $4\sqrt{3m}$ by $\sum_{a\le m} a^{-1/2}\le2\sqrt m$. At an endpoint of a nonsingleton run the ratio is at most $\sqrt2$. For a singleton the only increase occurs on merging two neighboring runs of lengths $l,r$ into one of length $l+1+r$, with ratio $\sqrt{lr/(l+1+r)}\le\sqrt{\min(l,r)}$. This last possibility explains the use of $M_D$ for a central singleton. At either adjacent position any such merger has $D$ on one side, so the bound there is $\max(\sqrt2,\sqrt m)$. These estimates give the stated constant.

For a nonempty gap, let $D$ be the unique run containing it. First change $i$, inside or next to $D$. In the resulting word the gap is still in a run $D'$ and $j$ lies in or next to $D'$. The total length of $D'$ and its neighbors is at most $S_D$, the total length of the original runs at run-index distance at most three from $D$. Indeed an edit inside $D$ can split it or attach one endpoint to a neighbor. An edit just to its left can merge $D$ across a singleton with the run two places to its left, in which case the new left neighbor can be three places away. No more distant run is reached.

One detail in using the supremum for the first edit is that $D'$ and the second ratio may depend on the replacement letter. For fixed $i$, the gap starts at $i+1$ and the old letters there and to the right are unchanged. There are at most two cases for the run containing $i+1$. If the replacement differs from the gap letter, the run begins at $i+1$. Otherwise it extends left by a fixed amount determined by the old word. For the first case, all possible $j$ lie strictly to the right of $i+1$. The one-edit bounds at these $j$ involve only the run containing $i+1$ and runs to its right, since its first position cannot be $j$. The same holds in the second case. Thus in each case the sum over $j$ of the worst second ratio is at most $16\sqrt{S_D}$. The total for nonempty gaps is at most
$$
 \sum_D 16\sqrt{M_D}\,32\sqrt{S_D}
 \le512\sum_D S_D\le3584n .
$$

For adjacent edits $j=i+1$, use the same order. Without merging across a singleton each ratio is at most $\sqrt2$. If the first edit merges, the letter at $j$ is then in a nonsingleton run, and the first ratio is bounded by the square root of the original run length starting at $j$. If the second edit merges, $j$ must have been a right endpoint in the original word and the second ratio is bounded by the square root of the original run length starting at $j+1$. Summing the baseline $2$ and these two possible extra bounds multiplied by $\sqrt2$ costs at most $(2+2\sqrt2)n$. This proves the pair bound.

## Short words

Fix $x$, and call columns with $I_i(x)\ne I_i(y)$ defects. Given $I_i(x)$, the incoming height of $y$ and a specified column cost $d_i=|I_i(x)\triangle I_i(y)|\ge1$, at most $8d_i$ outgoing heights of $y$ are possible. If the intervals intersect, the sum of absolute endpoint differences in sorted order is $d_i$, giving at most $2(2d_i+1)$ choices for the outgoing height. If disjoint, $|I_i(y)|\le d_i$, giving at most $2d_i-1$ choices. At cost zero the outgoing height is uniquely determined, if possible. These bounds include singleton letters.

Group defects into excursions as follows. Both paths start at height zero. While heights agree, a defect makes them different. While heights differ, a nondefect forces them to exchange the two endpoints of the common interval. In particular, successive nondefects during disagreement have a constant letter. An excursion starts with a defect and closes at the first return to equal heights, necessarily at another defect. There may be a final unclosed excursion.

Process the defects left to right, updating the word of $x$ to that of $y$. For each excursion with at least two defects, take its first two defects as a pair, then each subsequent defect as a single edit anchored at the preceding defect. The only other possibility is a final unclosed excursion consisting of one defect. After it the word is constant, possibly empty. The weight ratios of the successive edits telescope, even though the intermediate words need not represent paths.

For a pair the gap is constant and the summed ratio over positions is at most $4096n$. For an anchored single, the gap from the previous defect is constant. Its position belongs to the run containing the position just after that defect or the next position beyond the run. For the final lone defect its position is in or just before the last run. In either case the summed ratio is at most $16\sqrt n$, using the current word in the one-edit estimate. When restricting to positions still to be edited these bounds only decrease.

For a fixed sequence of operation types and costs, the preceding bounds apply successively. At each candidate position or pair the number of choices for the new letters is bounded by the product of $8d_i$ for those defects, by decoding forward from the known prefix through the intervening zero-cost columns. We may use the worst weight ratio at these positions. The estimates are uniform in all earlier choices, so induction on the remaining operations gives the product bound. There are at most $3^k$ operation lists for $k$ defects, by encoding pairs, anchored singles and final lone defects with three symbols and padding to length $k$. Decoding stops as soon as $k$ defects have been read.

Since $\sum_{d\ge1}8d q^d=8q/(1-q)^2\le10q$, writing $W(x)$ for the word weight gives
$$
 \frac1{W(x)}\sum_y K_n(x,y) W(y)
 \le\sum_{k=0}^n (3\cdot64\sqrt n\cdot10q)^k\le2
 \quad\text{if } n\le m=\left\lfloor(4096q)^{-2}\right\rfloor .
$$
The zero-defect term is exactly one by uniqueness from the initial height. The symmetric Schur test gives $\|K_n\|\le2$ on such lengths, first on every finite compression and then on the countable space.

## Joining blocks and unequal lengths

For suffixes of a fixed number $b$ of columns started at arbitrary heights $u,v$, let $K_b^{u,v}$ be their cross matrix. Then $\|K_b^{u,v}\|\le\|K_b\|$. Indeed $q^{|S\triangle T|}$ on finite sets of lattice sites is a Gram kernel. On any finite collection use tensor products over the union of the sets with two unit vectors of inner product $q$ at each site for absence and presence. Both diagonal Gram blocks have norm at most $\|K_b\|$ by common translation of heights. Cauchy–Schwarz proves the cross bound.

Splitting at column $a$, the block for two given prefixes is $K_a(x,y)$ times the corresponding suffix cross matrix. Bounding each block bilinear form by the norms of its two vector sections yields $\|K_{a+b}\|\le\|K_a\|\,\|K_b\|$. In particular
$$
 \|K_n\|\le2^{\lceil n/m\rceil}\le2\exp(2^{25}q^2 n),
$$
since $m\ge(4096q)^{-2}/2$. This proves (5) without forcing heights to agree at block boundaries.

For $N\le N'$ the rectangular matrix with entries $q^{d(x,y)}$ has norm at most
$$
 \|K_N\|\,\eta^{N'-N},\qquad
 \eta=\left(\sum_{z\in\mathbb Z}q^{2(1+|z|)}\right)^{1/2}
 =q\sqrt{\frac{1+q^2}{1-q^2}} .
$$
Each extra column contributes its entire size to the distance, so the extra stretches are a tensor factor independent of the prefix. Transposition handles $N>N'$.

# The collapse bound and slopes

Define on all patterns the matrix
$$
 M(x,y)=s e^{-\beta b(x)/2} q^{d(Rx,y)}e^{-\beta b(y)/2}.
$$
For $\beta\ge2^{25}s$ its $(N,N')$ block has norm at most $2s\eta^{|N-N'|}$ by (5), since $R$ permutes each row class, $b(x)\ge N$, and $\min(N,N')\le(N+N')/2$. Bounding bilinear forms by the norms of their sections once again, we get
$$
 \|M\|\le 2s\frac{1+\eta}{1-\eta}<1\quad (q\le1/4096).
$$
The endpoint vector $g(x)=q^{t(x)}e^{-\beta b(x)/2}$ has squared norm at most $\sum_{N\ge1}\eta^{2N}<\infty$. Summing (2) over **all** lengths now gives $\sum_{r\ge1}\langle g,M^{r-1}g\rangle<\infty$ by nonnegativity and the norm bound. This forces $F\le0$, hence $F=0$, and proves (1).

Finally $F(\alpha,0)\le\beta_c$ by the Lipschitz bound, and (4) gives the matching scale from below. For each fixed $0<c<184/159$, choose $a_c=(39/23-cB)/12>0$. Then for all sufficiently large $\alpha$ and $0\le\beta\le cs$, equation (4) gives $F(\alpha,\beta)\ge a_cs$. By convexity
$$
 D_\beta^+ F(\alpha,\beta)
 \le -\frac{F(\alpha,\beta)}{\beta_c(\alpha)-\beta}
 \le -a_c/2^{25}.
$$
This inequality controls a window entirely on the extended side. Extending it to the actual critical curve would require an additional argument.

# Reference

[1] F. den Hollander and N. Pétrélis, *Collapse transition for a three-dimensional partially directed polymer*, [arXiv:2612.32509v1](https://arxiv.org/abs/2612.32509v1), 2026. See Sections 2–4, Remark 5.1 and Section 7.2.
