# Research record

## Question and baseline

[Erdős and Sauer, problem 719](https://erdosproblemaday.com/problem/719) asks whether every finite simple uniform hypergraph has a decomposition into single edges and complete simplices, with no repeated edge, using at most the extremal number for avoiding the simplex. We consider the stronger integral covering question for arbitrary families of sets, with the notation of [Part I](RESULT.md).

The large-rank case was already settled. The baseline for this project is the unrestricted logarithmic saving of Javi Lopez. Results with bounded numbers of sets relative to the packing size can have larger savings. The new estimate is uniform over all family sizes. The sources checked for comparison include the public problem tracker, the teorth database, the original questions, the relevant arXiv preprints and the projects linked in the [bibliography](README.md). A search cannot establish priority.

## Routes tried

1. Deleting all sets through a point leads to the known reduction of Davis and collaborators. In rank three, a sufficient condition would be a suitable deletion estimate on triples in the link. Simple matching arguments on graph links run into complete graphs of order five. Marking by cyclic triangles of a tournament alone does not handle members with just two packed faces.
2. Charging the repair costs one price range at a time loses too much when the number of marked faces grows. We instead use the entire list of prices at once. The estimate (11) suggests compensating for a cumulative load of order $\log D$ with a factor close to $D$ in the selection probability.
3. The first marking used an ordinary zero count and rejected a zero in a repeated color. Its error was costly for growing parameters. The final scheme attaches the multiplicity to the last slot of a color and uses a second statistic to prevent a few large multiplicities from using more than the allocated probability.
4. An early proof used much smaller powers of the rank. Separating the corrected masses in (7) from the actual probabilities, distinguishing adjacent and nonadjacent pairs in (9), and clipping the small contacts separately allow the error scale in (1). The exponent in the theorem comes from a subsequence argument.

## Adversarial review

Separate AI reviews considered the marking, the ordered selection and truncation, the transfer to prices, and the six parts together. The reviews led to the shorter choice of representatives in I.3, explicit handling of the order after clipping and tests that distinguish a frozen mass from the mass corrected under the changed law. The complete proof requires none of the computed examples. The estimates are asymptotic and have not been formalized in a proof assistant.

## Next question

Can one get a fixed positive fraction of $k$ as the saving without a size restriction? The present proof needs $t^3/k$ to tend to zero in the marking, truncation and concentration estimates. The conjecture of Aharoni and Zerbib would give a saving close to $k/2$. For the original question, an argument in the small ranks, especially $r=3$, is still needed.
