# I. A polynomial saving

## 1. Statement

Let $\mathcal F$ be a finite family of distinct $k$-sets. Call a $(k-1)$-set a face. Two members touch if they have a common face. A packing consists of members no two of which touch. A cover is a set of faces meeting each member by containment. Write $\nu$ for the largest packing size and $\tau$ for the least cover size.

**Theorem.** There are absolute constants $c>0$ and $k_0$ such that for every $k\ge k_0$ and every such family,

$$
 \tau\le (k-c k^{1/3})\,\nu.
$$

The size of the ground set is unrestricted. In particular, if $G$ is $r$-uniform, $k=r+1$ and $m$ is the maximum number of simplices with no shared edge, then for all sufficiently large $r$ its edges have a decomposition into single edges and simplices using at most

$$
 \operatorname{ex}_r(n,K_{r+1}^{(r)})-(c k^{1/3}-1)m
$$

pieces. Indeed, apply the theorem to the vertex sets of the simplices. Deleting a cover destroys them all, so $|E(G)|\le \operatorname{ex}_r(n,K_{r+1}^{(r)})+\tau$. Packing $m$ simplices and using single edges for the rest gives exactly $|E(G)|-rm$ pieces.

The cover estimate strengthens the logarithmic saving of Javi Lopez. His large-rank results already establish the Erdős–Sauer inequality in this range. We do not obtain a new finite rank threshold. Neither the question for all ranks in Erdős problem 719 nor the stronger conjecture of Aharoni and Zerbib is settled here.

## 2. Parameters and units of cost

Use natural logarithms. Throughout the proof $k$ tends to infinity and $t$ is a power of two satisfying

$$
 k^{3/10}\le t,\qquad t=o(k^{1/3}).
 \tag{1}
$$

We work along any such sequence. All bounds are independent of $\mathcal F$. Constants in error estimates may depend on fixed parameters explicitly introduced below. We will obtain $\tau\le(k-t)m$ along every such sequence, where $m=\nu>0$. This implies the theorem. Otherwise one could take a sequence of families with $k\to\infty$ and $g=k-\tau/m=o(k^{1/3})$. Here $g\ge0$ because the faces of a maximum packing cover the family. Take $t$ to be the least power of two at least $\max(k^{3/10},2g+1)$ to get a contradiction.

Fix a maximum packing $M$. Its $km$ faces are **base faces**, the other faces are **external**. For $B\in\mathcal F\setminus M$, let $N(B)$ be the set of members of $M$ touching $B$, and put $b(B)=|N(B)|$. Call them the owners of $B$. Each holds a different base face of $B$. Maximality gives $b(B)\ge1$.

Part II constructs a random marking with common probability $p$. Each $k$-set has at most $h=\Theta(t^2)$ marked faces. The probability of marking any $b$ specified faces of one member is at most $w_b$. For any fixed, sufficiently large constant $A$, we will have a sampling rate $s=\Theta(t^2/k)$ such that

$$
 k(p-s)\ge (A-C_0)t,\qquad kp,ks\le 2t^2,\qquad
 w_b/s^b\le C_A e^{-c_0 b^2/t^2}\quad(2\le b\le h).
 \tag{2}
$$

Here $C_0,c_0>0$ are absolute, and $w_b\le (2t^2/k)^b$. The upper bound on $ks$ can be used without any dependence on $A$.

We may reserve a base face against deletion at cost $p$, or buy an external face at cost one. Both actions handle all members containing that face. Call a member outside $M$ with $2\le b\le h$ a **contact**. A third option handles one contact $B$ at cost $w_B=w_{b(B)}$. For this option we add a single face only if all its base faces are marked. The cost is an upper bound on the expected payment.

Parts III–VI show that all contacts can be handled at cost

$$
 \big(ks+(ks)/t+o(t)\big)m .
 \tag{3}
$$

All decisions about what to buy, reserve or handle individually precede the marking. Once this is done, delete all marked base faces except the reserved ones. The packing members and those with $b>h$ keep a face because $k>h$. After accounting for private members below, the expected cover size is at most
$$
 \big(k-kp+ks+(ks)/t+o(t)\big)m .
$$
Choose $A>C_0+4$ fixed throughout. This gives the desired bound for large $k$.

## 3. Private members

Call a member with $b=1$ private to its owner. A face of $U\in M$ is active if it is in a private member of $U$. Let $q_U$ count these faces and put $Q=\sum_U q_U$. If $Q\le(2t+2)m$, reserve them all. The cost is $O(t^3/k)m=o(t)m$.

Otherwise we give a direct cover, using the private-member argument of Lopez with a shortened choice of representatives. Two private members of $U$ must touch, since otherwise together they could replace $U$. If $q_U\ge2$, all private members of $U$ have the same added point. Indeed $U-i+x$ and $U-j+y$ with $i\ne j$ touch only if $x=y$. We use $-i$ and $+x$ for removing and adjoining a point.

Call $U$ rich when $q_U\ge3$. There cannot be a $B$ with $b(B)\ge2$ all of whose base faces are active on rich owners. To see this, index its owners as $U_i=B-i+x_i$. The $x_i$ are distinct outside points, since the owners do not touch. Let $y_i$ be the common addition for private members of $U_i$. Activity gives the private member $B-i+y_i$. Therefore $y_i\notin B$ and $y_i\ne x_j$ for every $j$. For $j\ne i$ equality would make this private member touch $U_j$.

For each $i$ there are at least two choices $d_i$ in $B-i$ with $U_i-d_i$ active. Choose the unordered pairs $\{i,d_i\}$ all different by Hall's theorem. Each index offers at least two pairs and any pair occurs at most twice. Then the private members
$$
 (B\setminus\{i,d_i\})\cup\{x_i,y_i\}
$$
avoid $B$ and avoid one another. Two different omitted pairs leave at most $k-3$ common points in $B$ and there is at most one common outside point. Adding these members and $B$ in place of its owners contradicts the maximum size of $M$.

On each rich owner delete all active faces except one if needed to keep the owner covered. The exposed private members at that owner have a common addition, so they can be covered in pairs, with one more face for an odd remainder. Deleting $j$ faces saves $\lfloor j/2\rfloor\ge(q_U-2)/2$. For a nonrich owner the same lower bound holds with no change. All members with $b\ge2$ remain covered by the preceding argument. Thus the savings are at least $(Q-2m)/2>tm$ as required.

## 4. How the cost estimate works

We buy faces in order of decreasing weight removed per unit cost. To estimate the total spent, we use an auxiliary random sample $S$ of the owners. Any packing of contacts with all owners in $S$ can replace $S$, so its size is at most $|S|$. We construct such a packing whose expected size nearly pays one unit per $k$ units of cost.

For the second procedure we sort by increasing price after clipping the prices of small contacts. With its other parameters fixed, each contact has target probability inversely proportional to the adjusted price $D$. Earlier neighbours have total target at most about $\log D$. To compensate for their interference we increase the conditional probability at a surviving contact by a factor close to $D$. The proof relies on the intersection geometry of the Johnson graph. We make the probability estimates uniform even for ground sets of unbounded size.
