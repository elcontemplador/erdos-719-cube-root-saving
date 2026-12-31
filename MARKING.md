# II. A conditional budget for marking

## 1. Parameters

We use the slots and projective plane construction of C. Davis and contributors, based on the random kernel construction of Pikhurko, Yang and Zhu. We assign a probability budget to each projective direction before the last independent trials. We count repeated colors by their multiplicities at the last slot. This allows exactly $k$ colors.

Let $r=k-1$, and choose a power of two $q$ such that $\mu=r/q\in[t,2t)$. We have $t\le q$ for large $k$. Set
$$
 \lambda=3\mu/4,\qquad P=t\lambda,\qquad h=t\lceil 2\mu\rceil .
$$
We will obtain a common marginal $p$ with $kp\ge P-O(t)$. On each $k$-set at most $h$ faces can be marked. For any $b$ specified faces on it, the probability of marking all of them is at most
$$
 w_b=\frac{(h)_b}{(k)_b}\left(\frac{P}{h}\right)^b,\qquad
 (x)_b=x(x-1)\cdots(x-b+1),\qquad 1\le b\le h.
 \tag{4}
$$

## 2. Directions and slots

Identify the affine plane over $\mathbb F_q$ with $\mathbb F_{q^2}$. Let $D$ be an additive subgroup of order $t$ in $\mathbb F_q$. The points $C=\{x:x^{q+1}\in D\}$ form a Denniston arc of size $1+(q+1)(t-1)$, with no points at infinity. Each projective line has at most $t$ points in $C$. Indeed the norm on an affine line $x+a y$ with $y\ne0$, $a\in\mathbb F_q$ is the norm of $x$ plus $A'a^2+B'a$ with $A'\ne0$. For $B'=0$ the map is bijective. Otherwise the additive part has kernel of size two and image of index two. Its image does not contain the norm of $x$, since a zero norm on the line would make $x/y$ a base field element and $B'=0$. Hence the range meets $D$ in zero or $t/2$ points, each with two preimages. The cardinality formula follows from the norm map on nonzero elements.

Give the ground points independent uniform colors in $[k]$. A set $E$ has a slot $(j,a)$ for each color $j$ and $1\le a\le n_j(E)$, where $n_j$ counts occurrences. Write $S(E)$ for the slot set. Deleting any point of a color removes its last slot. On the vector space with basis all slots up to multiplicity $k$, take independent uniform linear maps
$$
 M_0:\mathbb F_q^{k^2}\longrightarrow\mathbb F_q^{r-1},
 \qquad L:\mathbb F_q^{k^2}\longrightarrow\mathbb F_q^3.
$$
Write $K(S)=\ker M_0\cap\mathbb F_q^S$.

For a vector $c$ on the slots of $E$, use the statistics
$$
 W(E,c)=\sum_{j:n_j>0} n_j \mathrm{1}_{c_{j,n_j}=0},\qquad
 V(E,c)=\sum_{j:n_j>0} n_j^2 \mathrm{1}_{c_{j,n_j}=0}.
$$
Only last slots enter the sums. An $r$-set $E$, with $S=S(E)$, is eligible if the following tests pass.

1. $\max_j n_j(E)\le\sqrt\mu$. The kernel $K(S)$ is one-dimensional, with generator $c$.
2. $3\mu/4\le W(E,c)\le 5\mu/4$ and $V(E,c)\le 5\mu$.
3. $Lc$ is nonzero and represents a point of $C$. For every color $j$, the map $L$ is injective on $K(S\cup\{(j,n_j(E)+1)\})$.

After fixing all these data, mark each eligible face independently with probability $\lambda/(W(E,c)+32)$. Use independent trials even for different faces having identical slot sets.

## 3. The budget on one parent

Fix a $k$-set $U$ with at least one eligible face. Then $K(S(U))$ has dimension two and $L$ is injective on it. Hence there are at most $t$ projective directions of that kernel that could give eligible deletions, by the arc property. Extending an eligible generator by zero in the deleted slot gives its direction.

Fix one such direction with generator $c'$, and put $W=W(U,c')$, $V=V(U,c')$. A deletion in this direction must come from a color with zero last slot. A color of multiplicity $a$ gives $a$ possible deletions. The weight $W_E$ of the resulting face lies in $[W-a,W]$, because its new last slot can contribute at most $a-1$. The same reasoning gives $V\le V_E+a^2$. From any eligible deletion we obtain, for large $k$,
$$
 3\mu/4\le W\le 5\mu/4+\sqrt\mu+1\le 2\mu,\qquad
 V\le 5\mu+(\sqrt\mu+1)^2\le7\mu .
$$
All multiplicities are at most $\sqrt\mu+1$. Thus there are at most $W$ eligible individual deletions here. Their total conditional probability divided by $\lambda$ is at most
$$
 \sum_{j:\, n_j>0,\ c'_{j,n_j}=0} \frac{n_j}{W+32-n_j}
 \le \frac{W}{W+32}+\frac{2V}{(W+32)^2}\le1.
$$
For the middle inequality use $n_j\le(W+32)/2$. For the last use $2V\le 14\mu\le32(W+32)$.

Over all directions there are at most $h$ eligible faces and the sum of their conditional marking probabilities is at most $P$. By Maclaurin's inequality, padding with zeros to $h$, the sum of products over $b$ distinct unordered indices is at most $\binom hb(P/h)^b$. Independence of the last trials identifies this as an upper bound on the conditional expected number of marked $b$-subsets. Symmetry of the unconditional law on the parent proves (4).

## 4. Marginal

For a fixed face the counts $n_j$ are multinomial. Write $S_i=\sum_j n_j^i$. Then
$$
 \mathbb E S_2\le 2r,\qquad \operatorname{Var} S_2=O(k),
 \qquad \mathbb E S_4=O(k).
$$
Indeed $S_2$ equals $r$ plus twice the count of unordered same-color pairs. The pair indicators are pairwise independent. Any fixed moment of a count is bounded since its factorial moments are at most one. Using its twelfth moment and a union bound, $\Pr(\max n_j>\sqrt\mu)=O(k/\mu^6)=O(1/\mu)$ by (1).

Independently of the colors, the restriction of $M_0$ has full row rank with probability $1-O(q^{-2})$, by exposing the rows. Conditional on full rank, a generator chosen with uniform nonzero scaling is uniform among the nonzero vectors. First allow an unconditioned uniform vector, so its last-slot zero indicators are independent with probability $1/q$. Given the colors, $W$ has mean $\mu$ and variance at most $S_2/q$. For $V$ the mean is $S_2/q$ and the variance at most $S_4/q$. Averaging over the colors, the variances of both statistics are $O(\mu)$, and $\mathbb E V\le2\mu$. Conditioning away the zero vector cannot increase the failure estimates by more than a factor $(1-q^{-r})^{-1}$. Thus the first two tests pass with probability $1-O(1/\mu)$ by Chebyshev's inequality. On that event the conditional mean of $W$ is at most $\mu/(1-O(1/\mu))$. Jensen's inequality for $1/(W+32)$ bounds the expected final coin probability, counting those initial failures as zero, below by $(3/4)(1-O(1/\mu))$.

Given these tests, choose in each extended kernel a vector having coordinate one at its extra slot. These $k$ vectors and $c$ are independent in the linear algebra sense. Their images under $L$ are independent uniform vectors. The probability of the last test is at least
$$
 \frac{(q-1)(1+(q+1)(t-1))}{q^3}\,(1-q^{-2})^k
 \ge \frac{t-1}{q}(1-O(1/t)).
$$
The inequality uses $t\le q$ and $k/q^2=O(1/t)$. It follows that $kp\ge (3/4)t\mu-O(t)=P-O(t)$, and $kp\le P$ by the conditional budget.

## 5. Joint bound at a smaller sampling rate

Set $s=(P-At)/k$ for fixed $A>0$. By (4), $w_b\le(P/k)^b$ and
$$
 \log(w_b/s^b)\le b\log(P/(ks))-(1/h-1/k)b(b-1)/2.
$$
The second term follows by integrating the logarithmic derivative of $1-x$ between $j/k$ and $j/h$ for $0\le j<b$. Since $\log(P/(ks))=O_A(1/t)$ and $h=\Theta(t^2)$, completing the square gives (2).
