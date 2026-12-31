# A cube-root saving for integral face covers

**Partial result on [Erdős problem 719](https://erdosproblemaday.com/problem/719).** The question for all ranks remains open.

[Read the paper](covers.pdf) · [Explicación en español](RESUMEN.md) · [Research notes and limitations](RESEARCH.md)

For a finite family of distinct $k$-sets, let $\nu$ be the maximum size of a subfamily with no repeated $(k-1)$-face and $\tau$ the minimum number of faces covering the family. For all sufficiently large $k$ we prove

$$
 \tau\le (k-c k^{1/3})\,\nu
$$

for an absolute $c>0$, with no size or multiplicity restriction. This improves the logarithmic saving in the unrestricted large-rank bound of Javi Lopez. His work already establishes the Erdős–Sauer inequality for all sufficiently large ranks.

If $m$ simplices fit without sharing an edge and $m$ is maximal in size, the resulting decomposition uses at most the extremal number of edges minus $(c k^{1/3}-1)m$ pieces, where $k=r+1$. The argument gives no effective improvement in the smallest rank covered.

## Review guide

1. [Statement, parameters, owners and private members](RESULT.md) reduces the result to (2) and (3). The proof takes $t=o(k^{1/3})$ along arbitrary sequences. The contradiction in I.2 gives an absolute constant.
2. [Conditional budget](MARKING.md) proves (2). The bound on joint probabilities uses independence of the final trials, followed by averaging over the earlier randomness.
3. [Ordered selection](ROUNDING.md) gives the probability argument behind (3). The change of law in (6) keeps its original predictable probabilities. In (7) the correction only affects the analysis.
4. [Initial truncation](TRIM.md) imposes two finite load limits independently of the size of the ground set.
5. [Face prices and conditional estimates](PRICES.md) derives (11), then sorts the contacts by increasing adjusted price. Clipping small contacts may overcount the cost.
6. [Concentration and conclusion](CLOSURE.md) checks the clique hypotheses and proves (3).

## Relation to previous work

* [Erdős Problem a Day, problem 719](https://erdosproblemaday.com/problem/719) gives the statement, earlier reports and scope of the open question. The original source is [P. Erdős, Combinatorica 1 (1981), Section IV.3](https://www.renyi.hu/~p_erdos/1981-16.pdf#page=8).
* [Aharoni and Zerbib](https://arxiv.org/abs/1611.07497) frame the stronger matching and cover conjecture. [S. Wang](https://arxiv.org/abs/2609.35836) proves the sharp bound for the fractional cover. We study integral covers.
* [Davis and contributors](https://github.com/1337isnot1337/solved-conjectures/blob/9a18b679ae4035ffba65a6470a998b47b4fe9e46/research/erdos-719-clique-decomposition/LINK-REDUCTION.md) give the link reduction and the implication for decompositions. [Martini](https://github.com/rolottr/erdos-719) treats bounded orders and uses owner sampling.
* [Javi Lopez, A logarithmic saving for integral face covers](https://github.com/Javilop/erdos-719-large-rank/blob/126dbd6f2eb681180f7837d8fc80ca2bd547385a/logarithm.pdf) gives $k-\Omega(\log k)$ for arbitrary orders. We build on the method of pricing contacts and sampling owners. The reverse order and probability compensation in Parts III–VI are essential here.
* [Lopez, Paired exchanges](https://github.com/Javilop/erdos-719-paired-exchanges/blob/8bccbc341d5b0012c2649edd87640b1c4fff1fa3/paper.tex) supplies the private-member argument adapted in I.3. See also his [explicit threshold](https://github.com/Javilop/erdos-719/blob/69bb43f8622b1102a768cbc9881cd54a67a9cbc0/supplements/marked-pairs/paper.pdf) at $r\ge16383$ and [polynomial-size bounds](https://github.com/Javilop/erdos-719/tree/main/supplements/polynomial-covers) under additional size assumptions.
* [Pikhurko, Yang and Zhu](https://arxiv.org/abs/2610.11757) use a random kernel. [C. Davis and contributors](https://itsdavis.com/solved-conjectures/results/turan-growing-facets/proof/) use slots and a [Denniston arc](https://doi.org/10.1016/S0021-9800%2869%2980095-5) to cap the possible deletions. Part II changes the treatment of multiplicities and bounds the joint marking probabilities via independent trials with a conditional budget.

## Reproduce the checks

Python 3.10+ and its standard library suffice. Run these commands from this directory.

~~~sh
python3 -I -B marking.py
python3 -I -B rounding.py
python3 -I -B prices.py
~~~

* **marking.py** tests 86 finite arcs, 4,096 binary matrices and 146,566 deletions. The altered rules test the need for the final independent trials, the multiplicity bound and the second statistic.
* **rounding.py** checks seven groups of identities including 720 orders, frozen masses, changing caps, the suppressed-neighbour law and higher moments. In one test the frozen mass is $1/3$ and the corrected one $1/5$.
* **prices.py** checks 192 purchase sequences, two price vectors, the two stages of truncation and 9,443 small private-member configurations. Some thresholds are deliberately reduced to exercise clipping on small families.

The checks exercise small local examples and deliberately altered rules. The proof of the asymptotic result is written and independent of these programs.

To rebuild the PDF, run `python3 -I -B typeset.py` and `tectonic covers.tex`. The six parts linked above are the sources.

## Provenance

OpenAI Codex (GPT-6) developed and wrote the mathematics, software and exposition under the direction of elcontemplador. Separate Codex agents were asked to challenge the proof and produce finite checks. No independent human review, formal proof or claim of priority is implied.
