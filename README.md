# Verification for Hamiltonian mutation distance on weighted stars

[Version 1.0.0](https://github.com/Youni2017/hamiltonian-mutation-weighted-stars/releases/tag/v1.0.0) · [Zenodo DOI 10.5281/zenodo.25643451](https://doi.org/10.5281/zenodo.25643451)

Zihan Chen, University of Pennsylvania, Philadelphia, PA, USA

How many quiver mutations does it take to obtain a directed Hamiltonian cycle? For a star with at least seven vertices, the answer depends on the order and the smaller of the two leaf counts. A single shortest word and cycle work for all positive integer weights at each fixed orientation.

The code accompanies *Hamiltonian mutation distance on weighted stars*. The section, theorem and table numbers refer to the manuscript version used for this release.

## Construct a shortest word

Vertex 0 is the centre. For the eleven-vertex example in Section 8.3, take ten unit weights and orient the edges to leaves 4, 9 and 10 outwards. Run the following in Python from the repository root.

~~~python
from profile_star import shortest
answer = shortest([1] * 10, {4, 9, 10})
assert answer["distance"] == 8
print(answer["word"])
print(answer["cycle"])
~~~

The word acts from left to right. Read the cycle cyclically, including the edge from the last vertex back to the first.

## Quick start

Open a terminal at the root of the extracted archive or the cloned repository and run the following commands with Python 3 and assertions enabled.

~~~sh
python3 -B verify.py records
python3 -B check_seed.py
python3 -B check_tables.py
~~~

The first command checks the archive contents against SHA256SUMS and verifies recorded totals. The next two commands check the seed reconstruction, the case tables and selected tours. See “Running the files” for the full set of tests.


## Choosing a check

- For a breadth-first search independent of the paper's lower bounds, run check_small.py. It tries every mutation from each expanded state, identifies duplicate labelled matrices by exact equality, and tests for a tour before expanding. The file small.json gives the word and cycle for each hit and the numbers of matrices tested at each depth. The single exhausted class at order five with unit weights contains 270 labelled matrices, reached from each of the three starting orientations. For orders 7 and 8, both constant weight choices give distances 7, 6, 5, 5 in increasing order of the smaller leaf count.
- For the specific order-eleven example, check_order11.py uses symmetry only among identical leaves, with no lower-bound pruning.
- The bounded searches in distance_checks.py and mixed_tests.py prune by the omitted-leaf estimate and the necessary centre visit. They test the stronger claims conditionally on those facts.
- Run check_seed.py to check the surviving initial variables and reconstruct the entire exchange matrix in the reverse-path case of Theorem 6.1. For the exchange lists, the first-return tables, the two order-six witnesses and the five tours in Table 10, run check_tables.py.

## Notation for the constructions

The centre is 0. In the word constructors, W is the mutation word and cycle is the tour. Blocks are ordered lists. The last edge of the tour returns to its first vertex.

| Function | Word and blocks in the article |
|---|---|
| witnesses.trial | Section 2 uses Y, A, T, U. The first p members of Y already point outwards and are skipped in the first block. At order ten, Y[0] is x. |
| witnesses.balanced_trial | Proposition 8.1 uses c A T or c A x i T. The singleton lists X and I contain x and i. |
| witnesses.near_trial | The last row of Table 8 uses c R T C, with R consisting of the single leaf r1. |
| profile_star.build | The remaining minimizing cases use c R T C. For the intermediate counts, c A c Z T C is the word in Proposition 8.2. The list G concatenates T and A. |

In the test programs, matrix symbols are local to each computation. The article denotes the degree and decoration matrices by Phi and Delta.

## Running the files

All checks use Python's standard library and exact integers. Tested with Python 3.11.7. Run from this directory, with assertions enabled.

~~~sh
python3 -B verify.py records
python3 -B verify.py
python3 -B check_acyclic.py
python3 -B check_profile.py
python3 -B check_opposite.py
python3 -B check_n11.py
python3 -B check_order11.py
python3 -B check_small.py
python3 -B check_seed.py
python3 -B check_tables.py
~~~

The first command checks totals and verifies the listed file hashes when SHA256SUMS is present. If the manifest is absent, the command explicitly reports that the file integrity check was skipped. The second also runs the eight original checks in a fresh temporary directory and compares the outputs with records.json. The eight later commands are separate. The consolidated log in results.txt omits the redundant first command. The original pseudorandom samples use fixed seeds. Different Python versions can select different samples.

## What each test covers

| Program | Coverage |
|---|---|
| witnesses.py and intermediate.py | Direct mutation of the explicit inward, balanced, near-balanced and selected intermediate words and tours. |
| profile_star.py | The shortest function takes a list of positive leaf weights and a set of outgoing leaf labels. Vertex 0 is the centre. The returned cycle lists each vertex once, with the final edge understood. Checks cover 1,287 constructions at orders 7 through 41 and 183 labelled examples. |
| separation_tests.py | 12,000 cuts and 9,465 words in the two-return check. |
| mixed_tests.py | 12,000 sampled words with reserved leaves and 60 finite searches for words shorter than the orientation minimum. |
| cluster_checks.py | Both signs of the principal coefficients on 6,500 seeds with 13,953 norm checks. |
| distance_checks.py | 108 bounded searches at orders 7 through 12 below the predicted distance. Uses the omitted-leaf bound, commutations and symmetry of identical leaves to prune. |
| matching_checks.py | 247,572 ordered cases with zero or one extra visit. Checks the absence of a perfect matching for the 54,674 balanced cases. |
| check_acyclic.py | Lemma 4.2 on all upper-triangular arrow assignments in 0,1,2 at order 3 and 0,1 at order 4. All words through lengths 5 and 3 respectively. Compares extended exchange matrices with the degree-based construction using tropical duality. Of 15,268 cases, 248 include a moved initial variable. |
| check_profile.py | Compares Table 1 and the maximum formula to the piecewise construction for 62,738 parameter pairs at orders 7 through 500. The comparison checks the transcription of the threshold and the length formula. |
| check_opposite.py | Reserves leaves 1 and 2 in opposite directions. For each order 4 through 7 and two fixed weight patterns, enumerates every orientation of the remaining leaves and all words of lengths 0 through 6 avoiding the two reserved leaves. A subset dynamic program detects tours before any claimed endpoint restriction is tested. Of 721,620 input-word pairs, 4,024 admit a tour. Two separate order-nine controls check genuine enlargement and the failure of the bound if the two-step hypothesis is dropped. |
| check_n11.py | The two final subcases of Proposition 7.2 at p = 3. Tests 3,645 and 7,290 seven-step patterns with omitted weights fixed at one and visited weights ranging from 1 to 3. Also checks a positive control. |
| check_order11.py | Independent arrow-count implementation of the order-eleven example. For each of two weight assignments, 49,934 symmetry representatives cover all 21,435,888 labelled words through length 7, including immediate repetitions. Checks a length-eight witness for both assignments and a third one. The output is compared to order11.json. |
| check_small.py | All 28 triples of order 5 through 8, smaller class size p, and constant multiplicity one or two. For p = 0, 1, 2, the order-five distances are infinite with unit weights and 5, 4, 3 with weight two. At order six the two rows are 7, 6, 5 and 6, 5, 4. |
| check_seed.py | All words up to length 6 on four fixed order-four inputs, plus 8,000 pseudorandom examples at orders 5 through 10. Checks 18,375 pairs of present leaves, including 594 with a change of position and 7,623 with a reverse path. For the 2,813 input-word cases containing a reverse path, the program recovers a permutation from the degree matrix and compares every entry with a direct centre mutation. The orientation changes in 2,089 cases, including 756 with at least one heavy reversed leaf. A surviving variable changes position in 290 cases. |
| check_tables.py | 1,260 choices for the two repeated-leaf lists. Tests 2,310 prefixes of Lemma 5.2 by comparing the printed coordinates and their weighted determinants with direct mutations. The initial Y block uses the negative sign. The tests cover all ten rows in Tables 3 and 4, both witnesses of Proposition 7.3 and 25 weight assignments per cyclic list in Table 10. |

Counts refer to input-word cases or pairs as specified above. Different words can give the same endpoint. All checks run offline.

## Citation and licence

Chen, Z. (2026). *Verification code and exact results for Hamiltonian mutation distance on weighted stars* (version 1.0.0). Zenodo. [https://doi.org/10.5281/zenodo.25643451](https://doi.org/10.5281/zenodo.25643451).

Citation metadata are in [CITATION.cff](CITATION.cff). The code, documentation and recorded data are distributed under the [MIT License](LICENSE).
