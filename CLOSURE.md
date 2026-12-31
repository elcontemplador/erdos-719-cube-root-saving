# VI. Concentration and conclusion

## 1. Simultaneous bounds on stars and tops

Continue to condition on the presence of a fixed contact $B$. For $x=\log Y$ or $\log X$, and for each clique in Part V, Section 4, split the summands into groups of mutually independent terms as in Part IV. Use separate groups for $b(E)\le t\log k$ and $b(E)>t\log k$. For the former we need $O(t\log k)$ groups of terms bounded by $a=C_A/k$. For the latter we need $O(k)$ groups of terms bounded by $a=k^{-10}$ by (12), for large $k$.

For a group sum $J$ with mean $\mu_J$, convexity and independence give
$$
 \mathbb E(e^{J/a}-1)\le e^{(e-1)\mu_J/a}-1 .
$$
Consequently
$$
 \Pr(J>2\mu_J+40a\log k)\ll k^{-40}\mu_J/a .
$$
Indeed $e^u-1\le u e^u$ for $u\ge0$, and $e-1<2$. The factor $\mu_J$ permits summation over all cliques containing $B$, including when their number has no uniform bound. By (15) and the sum estimate following it, the probability of any group failure at either level is $O_A(k^{-27})$.

The total additive allowance for one clique is
$$
 O_A(t(\log k)^2/k+k^{-9}\log k)=o(t^2/k).
$$
Hence outside these failures the clique sums, now including $B$ if applicable, are bounded by $C'_A t^2/k$ on the initial segment and $C'_A t^2\log k/k$ on the full list, with a fixed sufficiently large $C'_A$. These meet the two hypotheses of Part III by (1).

## 2. Passing to the packing

Discard each present contact for which (14) or one of its applicable clique estimates fails. Given its presence, each contact is discarded with probability $o(1/t)$ uniformly. The earlier-neighbour upper bounds persist on taking the remaining list. For a star or top meeting its initial segment, any surviving contact in that segment certifies the initial bound. Any surviving contact in the clique certifies the full bound. Empty intersections cause no difficulty.

All hypotheses of the rounding estimate in Part III now hold by (12), (14) and the preceding estimates. Apply it conditionally on the surviving list. Any independent set of present contacts can replace $S$ in the maximum packing, so its size is at most $|S|$. Since the original presence probability of $B$ was $s^{b(B)}$, we obtain
$$
 sm\ge (1-o(1/t))\sum_{B\in\mathcal A}
 s^{b(B)}\frac{(1-1/t)a_B}{k s^{b(B)}}
 \ge (1-o(1/t))(1-1/t)R/k.
$$
It follows that $R\le (ks+ks/t+o(t))m$ since $ks=O(t^2)$. The costs of both initial truncations are $o(tm)$. This proves (3) and completes the proof of the theorem in Part I.

## 3. Scope

All inputs to this asymptotic argument have been proved in the text, apart from standard results such as Hall's theorem and Maclaurin's inequality. No finite computation is an input. In particular the proof places no restriction on the number of $k$-sets containing any given face.

The argument obtains a saving even though the expected number of marked faces per packing member and the cost of the comparison are much larger than their difference. The conditional budget in Part II controls that difference. The order of the purchases and the compensated selection in Part III keep the error smaller than it.

A remaining difficulty in using this approach in small ranks is quantitative. At small $k$ one cannot assume that both the cumulative loads on cliques and the probability of freezing a vertex are small. The proof does not give the integer saving required for those ranks.
