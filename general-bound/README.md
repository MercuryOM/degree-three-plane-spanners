# Plane graphs of maximum degree three

**MercuryOM** · R6 research draft · Internal mathematical review only

[Proof](manuscript.md) · [How to reproduce the checks](REPRODUCE.md) · [Source and version notes](SOURCES.md) · [SHA-256](SHA256SUMS)

For every set of $n\ge2$ distinct sites in the Euclidean plane, the draft proposes a proof of an all-pairs stretch bound

$$
\sqrt n\,\exp\!\big(O(\sqrt{\log(2n)})\big).
$$

**One graph serves every pair.** Its vertices are exactly the given sites. It is simple, undirected and connected, has maximum degree at most three, and uses straight edges weighted by Euclidean length. No open edge passes through a site. Edges may meet only at common endpoints. The claim includes collinear and cocircular sets, tied distances and arbitrary distance spread.

The bound implies $O_\epsilon(n^{1/2+\epsilon})$ for each fixed $\epsilon>0$. The factor above the square root remains in the estimate. This work leaves both the optimal growth rate and the universal constant question unresolved.

## Reading the argument

The construction handles two competing costs. A coarse cut can separate close neighbors, so the graph connects them through finer cells touching that cut. A route may then have to visit many cells. Grouping rows limits the number of visits even when the entry into a block is prescribed.

| Proof sections | Main question |
| --- | --- |
| 1–3 | Which edges are chosen, and how can several pairs share a single edge? |
| 4 | Why can edges at different scales coexist, and what prevents degree four? |
| 5 | How does the three-row overlap bound yield at most $16b$ visits in one round and a diameter bound for each starting cell? |
| 6–8 | How can one grid serve all pairs even when the depth is arbitrarily large? |
| 9–10 | How do the scale parameters give the exponent, and what changed from the earlier draft? |

## Offline replay

In this directory, with Python 3 and the standard library, run

~~~sh
python -B check.py
~~~

The [runner](check.py) checks file hashes and compares fresh output against the [expected results](data/expected.txt). The last line should read `PASS finite checks only`. Preserve file bytes, including LF line endings. The checks use fixed finite examples and arithmetic tests. They cannot establish the sampling argument or the theorem.

The earlier $O(n^{0.635})$ manuscript and the separate 108-site certificate are historical context. The proof here uses neither as a premise. AI contributed substantially to the research, internal checks, code and writing. The draft has no external peer review or formal verification. No priority claim or new license is made.
