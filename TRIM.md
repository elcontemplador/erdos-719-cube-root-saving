# IV. Reducing the initial loads

## 1. A small-target consequence of Part III

Consider any ordered subfamily of the contacts with $2\le b\le H$, where $2\le H\le h$. Suppose $z_B\le k^{-5H}$ for every target. Suppose the sum of targets at any base face is at most $1/100$ and at any external face at most $1/(100k)$. There is an independent set of expected size at least $\tfrac12\sum_B z_B$.

Indeed, use the process of Part III with $\eta=k^{-2H}$ and only star caps, $1/10$ at base faces and $1/(10k)$ at external faces. By (5) the cumulative probability at neighbours preceding any $v$ is at most $H/10+1/10+k\eta$. The raw mass stays below $\eta$ even with every update favourable, since
$$
 k^{-5H}\exp(2(H/10+1/10+k\eta))<\eta.
$$

Under $Q_v$ consider the set $J$ of earlier neighbours in one star through $v$. The correction in (7) for $i\in J$ costs at most a factor two, since common neighbours with $v$ belong to that star or a top of at most $k+1$ vertices. For two distinct $i,j\in J$, all earlier members of their common star are forced steps, so $d_{ij}\le(k+1)\eta$ in (8). It follows that
$$
 \operatorname{Var}_{Q_v}G_J\ll \eta Z_J+k\eta Z_J^2.
$$
Write $\Delta$ for the star cap. Then $Z_J\le\Delta/10$ and a block requires $G_J>\Delta/2$, of probability $O(k\eta)$ by Chebyshev. Summing over the $k$ stars gives $o(1)$ uniformly, so (6) proves the assertion.

## 2. Incidences and conditional independence

We recall some intersection facts used both here and in the main estimate. Condition on a given contact $B$ being present, meaning that all its owners are in an independent random sample of packing members.

1. At most $4\binom{b(B)}2$ other contacts have at least two owners in common with $B$. Each pair of owners has at most four common neighbours.
2. On any external face $f$, at most two contacts have a given owner $U$. To touch $U$, an extension of $f$ must add a point of $U\setminus f$, of size two whenever such an extension exists.
3. For an owner $U$ outside $N(B)$, at most four neighbours of $B$ have owner $U$, since $B$ and $U$ are distinct and nonadjacent. Consequently, among the neighbours of $B$, the presence indicator for $E$ depends on independent random bits used by at most $4b(E)$ other neighbours in total. In particular any class of neighbours with $b(E)\le H$ can be split into at most $4H+1$ groups of mutually independent indicators. Greedily color the graph joining those using a common remaining bit.
4. In a star through $B$, all members of $M$ other than the possible holder of that star touch at most two vertices of it. The same holds for a top through $B$, excluding the possible packing member contained in the top. In the top case a packing member outside the top must contain exactly $k-1$ of its $k+1$ points to touch one of its vertices. In either kind of clique the exceptional member, if present, belongs to $N(B)$. Thus at most $2b(B)$ other vertices of that clique can share two or more owners with $B$.

## 3. Truncation

For any collection of contacts with $b\le H$, set $X=k^{20H}$. We can buy and reserve faces for total cost $o(tm)$ so that the sum of remaining weights $w_B$ on every face is at most $X$ on an external face and $k^{-3}X$ on a base face.

Take an inclusion-maximal subcollection $\mathcal B$ subject to these two bounds. Write $W=\sum_{\mathcal B} w_B$. We prove $W/X=O(k^{-3}m)$. Form an auxiliary sample $S$ of the owners with independent inclusion probability $u=k^{-6}$. Give a present contact of $\mathcal B$ target
$$
 z_B=\frac{k^3 u}{1000}\,\frac{w_B}{X u^{b(B)}}\le k^{-5H}.
$$
Absent contacts get zero.

Condition on $B$ being present. At any of its faces, another contact with disjoint owners contributes its unconditioned mean, and a single common owner increases that mean by a factor $1/u$. On a base face the total for single overlaps has conditional expectation at most $1/1000$, by the base load bound. On an external face the disjoint contributions have total mean at most $k^{-3}/1000$. At most $2H$ contacts there can share an owner. Multiple overlaps on either kind of face contribute at most $4\binom H2 k^{-5H}$. Including $B$ itself the mean is therefore less than half the threshold in Section 1 for each star.

The variance of the other contributions is at most $(4H+1)k^{-5H}$ times their mean. Indeed only the dependent pairs in Section 2 can give nonzero covariances. Bound each ordered product by $k^{-5H}$ times its first variable. Chebyshev and a union bound over the $k$ stars show that conditional failure of any load threshold for $B$ has probability $o(1)$.

Discard every present contact on a star failing its threshold. By Section 1 the expected size of an independent set of the remaining contacts is at least
$$
 (1-o(1))\frac{k^3u}{2000}\frac{W}{X}.
$$
Any such independent set can replace $S$ in $M$, so its size is at most $|S|$, of expectation $um$. This proves the claimed estimate for $W$.

Buy or reserve all faces with at least half the allowed load in $\mathcal B$. By maximality this handles every omitted contact, since each single weight is at most one. The cost is at most
$$
 (2k+2pH k^3)\,W/X
 = O((k^{-2}+t^4/k)m)=o(tm)
$$
by (1). The unhandled contacts form a subfamily of $\mathcal B$.

## 4. Two cutoffs

Put $H_0=\lceil t^{7/4}\rceil$, $Y=k^{20H_0}$ and $X=k^{20h}$. Apply Section 3 first to all contacts with $H=h$, then to the surviving ones with $b\le H_0$ using $H=H_0$. After both operations the bounds with $X$ hold throughout and those with $Y$ hold on the small contacts. Total cost remains $o(tm)$.
