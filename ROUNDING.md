# III. Ordered random selection

## 1. Geometry and process

The vertices of our graph are distinct $k$-sets, in a specified order. Two distinct vertices are adjacent when they touch. A star consists of the sets containing a fixed face. A top consists of the sets contained in a fixed $(k+1)$-set. We keep these cliques indexed by their defining sets even when some coincide after taking a subfamily.

Each adjacent pair lies in exactly one star and one top. Every common neighbour of that pair belongs to their star or their top. Two distinct nonadjacent vertices have at most four common neighbours. Indeed, if they have any then they share $k-2$ points, and each common neighbour chooses one point from each of the two differences. These statements also hold for induced subgraphs.

Give each vertex $i$ a nonnegative target $z_i\le\eta$, where $\eta<1/2$. Impose upper bounds on cumulative probabilities in specified cliques, called caps. The caps may vary between cliques and may increase at a predetermined point in the order. The caps in this part control sums of probabilities along a realized path.

Start with masses $z_i$ on unprocessed vertices. A mass which exceeds $\eta$ is frozen at its first value above that threshold. A frozen vertex will never be selected but its mass stays in our accounts. At step $i$ record the current mass $h_i$. Set $p_i=h_i$ unless the mass is frozen or the sum of the earlier $p$'s in some capped clique containing $i$ exceeds its current cap. In either of those cases set $p_i=0$. Select $i$ with conditional probability $p_i$. If selected, put all later unfrozen neighbours' masses at zero. If unselected, multiply them by $1/(1-p_i)$ and apply the freezing rule. No other updates are made.

The selected vertices form an independent set. Pathwise,
$$
 p_i\le\eta,\qquad p_i\le h_i\le 2\eta,\qquad
 \sum_{i\in C,\ i\le v}p_i\le \delta_C(v)+\eta
 \tag{5}
$$
for a clique with cap $\delta_C(v)$ at step $v$. The sum cannot grow while it exceeds the current cap. The symbols $p_i$ here are distinct from the face marking probability $p$.

**A two-step example.**

Take two touching vertices in that order. Give them targets $1/5$ and $3/10$. For this illustration take $\eta=2/5$ and suppose no clique cap intervenes. If the first vertex is selected, the second is barred. Otherwise the second receives conditional probability
$$
 \frac{3/10}{1-1/5}=\frac38.
$$
It is selected with total probability $(4/5)(3/8)=3/10$, exactly its target. With many earlier neighbours the same adjustment can become too large. The next three sections bound how often the safeguards prevent a selection.

## 2. Suppressing earlier neighbours

Fix $v$ and run only the preceding steps. Under a law $Q_v$ still compute the predictable probabilities and updates as above, but force nonselection at each neighbour of $v$. For $z_v>0$ the original probability of selecting $v$ equals
$$
 z_v\,Q_v(v\text{ is neither frozen nor blocked by a clique at its turn}).
 \tag{6}
$$
A selection requires all these preceding neighbours to have failed. A path with these failures has original probability equal to its new probability times $\prod_{i<v,\,i\sim v}(1-p_i)$. When $v$ is unfrozen its mass is exactly $z_v$ divided by that product. For zero target the selection probability is zero.

Write $I$ for the preceding neighbours of $v$. For $i\in I$, under $Q_v$ cancel each update of the mass of $i$ at a forced step $a$ by multiplying its running value by the additional factor $1-p_a$. Keep the earlier cancellation factors throughout. Do this for the analysis only. The actual algorithm is unchanged. The resulting running value, kept fixed after the recording at $i$, is a martingale. At a forced update it does not change, and at a random update its conditional mean is its current value. Denote the corrected final value by $g_i$.

Thus $\mathbb E_{Q_v}g_i=z_i$ and $0\le g_i\le h_i\le2\eta$. To compare the recorded mass to the corrected mass, use
$$
 h_i\le g_i \exp\left(2\sum_{a\in I,\,a\sim i}p_a\right),
 \tag{7}
$$
because $-\log(1-p_a)\le2p_a$. All summands are from common neighbours of $i$ and $v$.

## 3. Products

For distinct indices $i_1,\ldots,i_j\in I$ follow the product of their corrected running values. At an ordinary step $a$ let $l$ be the number of these masses subject to an update. Its conditional mean is multiplied by $(1-p_a)^{-(l-1)_+}$. A zero product stays zero. At a forced step the corrected product is unchanged. These multipliers are predictable. The product divided by all the multipliers so far is therefore a martingale. Since $(l-1)_+\le\binom l2$, we obtain
$$
 \mathbb E_{Q_v}\prod_{i\in J}g_i\le
 \exp\left(2\sum_{\{i,j\}\subseteq J} d_{ij}\right)\prod_{i\in J}z_i,
 \tag{8}
$$
where $J$ is the set of indices and $d_{ij}$ is any deterministic upper bound on the sum of $p_a$ over ordinary steps $a<v$ adjacent to both $i$ and $j$. For nonadjacent pairs we can always use $4\eta$.

If the stars and tops have the same cap $\delta$ at $v$, where $\eta\le\delta=o(1)$, (5) permits $d_{ij}=4\delta$ for adjacent pairs. Equation (7) gives $h_i\le e^{8\delta}g_i$. For a subset $J\subseteq I$ put $Z_J=\sum_{i\in J}z_i$ and $G_J=\sum_{i\in J}g_i$. If every star and top in the prefix through $v$ has target sum at most $\delta$, then
$$
 \operatorname{Var}_{Q_v} G_I\ll
 \eta Z_I+\eta Z_I^2+\delta^2 Z_I .
 \tag{9}
$$

To see this, the diagonal contributes at most $2\eta Z_I$. Nonadjacent pairs cost $O(\eta Z_I^2)$ by (8). For the adjacent pairs, each $i\in I$ has at most $2\delta$ total target on its neighbours in $I$, because these are common neighbours of $i$ and $v$. Their covariance bound from (8) costs $O(\delta)$ times the product of the targets.

## 4. A rounding estimate with two ranges

Use (1). Split the ordered vertices into an initial segment and its complement. Suppose each vertex has numbers $T_v,y_v\ge0$ with $T_v=O(t^2\log k)$ and $y_v=O(t^2)$. In the second range require $y_v\ge c_1 t^{3/2}$ for a fixed $c_1>0$. Suppose, with fixed $C\ge1$,

$$
 z_v\le (C/k)e^{-T_v-y_v},\qquad
 Z_I\le (1-1/(2t))T_v+C+y_v/4 .
 \tag{10}
$$

Assume every star and top has target sum $o(1/t)$ in the initial segment and $O((\log k)/t)$ in the full list, with uniform bounds. Then there exists a random independent set including each vertex with probability at least $(1-o(1/t))z_v$.

**Choice of caps.** Use $\eta=C e^{C+5}/k$. Take a common cap $\delta_1=o(1/t)$ for stars and tops in the initial segment, at least $100$ times the maximum prefix target sum on any such clique and at least $t^{-3/2}$. In the second range use $\delta_2=(\log k)^2/t$. This satisfies the same factor $100$ condition for the full list for sufficiently large $k$. At step $v$ write $\delta$ for the applicable cap.

**Clique blocks.** For a clique $C'$ containing $v$ put $J=I\cap C'$. For an integer $l\ge1$, expand $G_J^l$, using $g_i^a\le (2\eta)^{a-1}g_i$ for repeated indices. By (8) the result satisfies
$$
 \mathbb E_{Q_v} G_J^l\le e^{4l^2\delta}Z_J(Z_J+2l\eta)^{l-1}.
$$
Indeed the first index has total weight $Z_J$, each new index has weight $z_i$, and an old index costs $2\eta$ with at most $l$ choices. This counts ordered tuples. Take $l=\lceil 20\log k\rceil$. Uniformly $l^2\delta=o(1)$ and $2l\eta=o(\delta)$. By (7), a block requires $G_J>\delta/2$. Since $Z_J\le\delta/100$ and $\sum_{C'\ni v} Z_{I\cap C'}=2Z_I$, summing Markov bounds gives probability
$$
 O\big((Z_I/\delta)\,10^{1-l}\big)=o(1/t).
$$
Only cliques containing a preceding neighbour enter this sum.

**Freezing.** Set $B_v=1+T_v/(8t)+y_v/8$. By (9), (10) and Chebyshev's inequality,
$$
 Q_v(G_I>Z_I+B_v)
 \ll \eta t^2+\delta^2\,\frac{Z_I}{B_v^2}=o(1/t).
$$
Here $Z_I/B_v=O(t)$ and $\eta t^2=o(1/t)$. In the initial segment $\delta^2 t=o(1/t)$. In the second range $Z_I/B_v^2=O((\log k)/t)$ by the lower bound on $y_v$, which also suffices.

Outside that event the sum of $-\log(1-p_i)$ for $i\in I$ is bounded above by
$$
 (1+2\eta)e^{8\delta}(Z_I+B_v)\le T_v+y_v+C+3 .
$$
For the last inequality, before multiplication the upper bound is $T_v-3T_v/(8t)+C+1+3y_v/8$. In the initial segment the added error is $o(1+T_v/t+y_v)$. In the second it is $O(t(\log k)^3)=o(y_v)$. The bound for the full sum also holds for every partial sum. Under forced nonselection the growing mass at $v$ cannot reach $\eta$ by (10). This proves the claimed inclusion estimate by (6).
