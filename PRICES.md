# V. Prices and conditional loads

## 1. Buying faces

Write $\mathcal A$ for the contacts remaining after Part IV. Set $c_f=p$ on base faces and $c_f=1$ elsewhere. On the current list let $d(f)$ be the sum of weights containing $f$, and compute
$$
 D=\max\big(1,\max_f d(f)/c_f\big).
$$
If $D>1$, buy or reserve a maximizing face, removing all contacts containing it. Assign those contacts price $D_B=D$. Repeat until $D=1$. Give all surviving contacts $D_B=1$ and handle them individually as in Part I. The total cost of this step is exactly
$$
 R=\sum_{B\in\mathcal A} w_B/D_B ,
$$
since a batch bought at $f$ has total weight $D c_f$. The prices never increase. They are at most $X$, as $p\ge k^{-3}$.

We will use
$$
 D'_B=\begin{cases}
 \min(D_B,Y)& b(B)\le H_0,\\
 D_B& b(B)>H_0,
 \end{cases}
 \qquad T_B=\log D'_B,\qquad a_B=w_B/D'_B .
$$
Thus $R\le\sum_B a_B$. For each face $f$ and $0\le x\le\log X$ we have
$$
 \sum_{B\in\mathcal A:\,f\subset B,\ T_B\le x} a_B\le c_f(2+x).
 \tag{11}
$$
Indeed, the sum of weights $w_B$ at $f$ with original price at most $v\ge1$ is at most $vc_f$, by considering the first batch with price at most $v$. Using $1/D_B=e^{-x}+\int_{D_B}^{e^x}u^{-2}\,du$ gives an upper bound $c_f(1+x)$ for the sum with original prices up to $e^x$. Clipping the small contacts adds at most $c_f$, since their total initial weight at $f$ was at most $Y c_f$.

## 2. A new sample of owners

Order the contacts by increasing $T_B$, with arbitrary tie breaking. The initial segment ends at $\log Y$, so every contact in the second range has $b(B)>H_0$. Sample the packing members independently with probability $s$ from (2). Call the sample $S$ and say that $B$ is present if $N(B)\subseteq S$. Give each present contact target
$$
 z_B=\frac{(1-1/t)a_B}{k s^{b(B)}}
 \le (C_A/k)\exp(-T_B-y_B),\qquad y_B=c_0 b(B)^2/t^2 .
 \tag{12}
$$
Absent contacts get zero. In the second range $y_B\ge c_0 t^{3/2}$.

Fix $B$ and condition on its presence. Put $b=b(B)$ and $T=T_B$. Consider the other contacts touching $B$ with $T_E\le x$. We bound the conditional mean of their total target, first distinguishing the common face. All estimates are uniform.

* For a common external face and no common owner, the contribution is bounded by $(1-1/t)(2+x)/k$ per face by (11).
* On a common base face there is always a common owner. With exactly one such owner the probability of presence increases by a factor $1/s$. Thus the bound per base face for these contacts is $(1-1/t)(p/s)(2+x)/k$.
* For a common external face and exactly one common owner there are at most $2kb$ contacts over all faces, by Part IV. Each contributes at most $(2t^2/k)^2/(ks)$ in expectation. Thus the sum is $O(bt^2/k)$.
* At least two common owners occur for at most $4\binom b2$ other contacts. Their total is $O_A(b^2/k)$ by (12).

Since $p/s\le P/(P-At)=1+O_A(1/t)$ and $b\le h=o(k)$, the first two bounds together give at most $(1-7/(8t))(2+x)$ for large $k$. The remaining bounds are $o(1+y_B)$ by $t^3/k=o(1)$ and $bt^2/k=(b/t)(t^3/k)$. In particular the mean of the earlier-neighbour sum is at most
$$
 (1-7/(8t))T+3+y_B/16 .
 \tag{13}
$$

## 3. Variance and the earlier-neighbour condition

For any prescribed sublist of these neighbours, the conditional variance of its total target is $O_A(t/k)$ times its conditional mean. To see it, sum the variances and use $\operatorname{Cov}(Z,Z')\le(\mathbb E Z^2+\mathbb E (Z')^2)/2$ on the potentially dependent pairs from Part IV. The result is at most
$$
 \sum_E(4b(E)+1)\mathbb E z_E^2\ll_A
 (t/k)\sum_E\mathbb E z_E ,
$$
since $(4b(E)+1)e^{-c_0 b(E)^2/t^2}=O(t)$. All expectations here are conditional.

In view of (13), the probability that the earlier-neighbour target exceeds
$$
 (1-1/(2t))T+5+y_B/4
 \tag{14}
$$
is $O_A(t^2/k)=o(1/t)$, by Chebyshev and
$$
 (1+T+y_B)/(1+T/t+y_B)^2=O(t).
$$
This gives the vertex estimate in (10).

## 4. Mean on a clique

Take any star or top $C$ containing $B$, excluding $B$ from its sum. For every $x$ under consideration, the conditional mean $\mu_C(x)$ for neighbours with $T_E\le x$ satisfies
$$
 \mu_C(x)\ll_A (1+x+t^2)/k.
 \tag{15}
$$
For a star the first two cases in Section 2 already have the stated bound. With an external common face and one common owner there are at most $2b$ possibilities there. On a top there are at most $k$ neighbours, so the entire contribution from zero or one common owner is at most $k(2t^2/k)^2/(ks)=O(t^2/k)$. In both types of clique, at most $2b$ contacts share two or more owners by Part IV. This proves (15).

For $x=\log Y$ the right side is $O_A(t^2/k)=o(1/t)$ since $\log Y=o(t^2)$. For $x=\log X$ it is $O_A(t^2\log k/k)=O_A((\log k)/t)$. Also
$$
 \sum_{C\ni B}\mu_C(x)=O_A(t^2\log k)
$$
by Section 2 since every neighbour appears twice. We use this last estimate to allow arbitrarily large ground sets.
