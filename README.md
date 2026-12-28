# Degree-three plane spanners for restricted point sets

**MercuryOM · v0.3-preprint · Research preprint material, not peer reviewed**

For finite planar point sets we give plane straight-line spanners of maximum degree three with stretch O(min{n^(1/3), Δ^(2/5)}), where Δ denotes spread. A constant bound independent of n and Δ remains open.

- C · [English paper](preprints/v0.3-preprint/plane-spanners.pdf) · [Source and reproducibility files](preprints/v0.3-preprint/plane-spanners-source.zip)
- [SHA-256 checksums](preprints/v0.3-preprint/SHA256SUMS.txt)

AI systems contributed to mathematical exploration, implementation, drafting and internal checks. All rights reserved for original work.

---

## Earlier materials and version history

### Degree-three plane spanners for restricted point sets

**MercuryOM · Research candidate · Not peer reviewed**

Proposed constant stretch for bounded convex layers and a local tree-length condition. Neither establishes a universal constant for arbitrary point sets. Run python -B replay.py for finite checks only.

[Proof notes and supporting materials](layers/) in Chinese. References to earlier internal experiments may point outside this snapshot. No priority claim. AI systems contributed substantially to discovery, proofs, code, drafting and checks. Original work © MercuryOM. All rights reserved.

---

## Earlier work

# Plane spanners of maximum degree three

MercuryOM · Computational geometry · Research archive

Can every finite set of points in the plane be joined by straight, noncrossing edges with at most three edges incident to each site and a universal bound on detour? No additional sites are allowed. **This general question remains open here.**

## General upper bound · local rectangular grids

For every set of $n\ge 2$ distinct planar sites, the construction gives one connected straight-line plane graph of maximum degree three on exactly the input sites with all-pairs stretch at most

$$
n^{1/3}\exp\!\big(O(\sqrt{\log(2n)})\big).
$$

Collinearities, ties and arbitrary distance spread are allowed. The subpolynomial factor remains. The obstruction in the manuscript concerns a restricted set of construction rules. It does not rule out constant stretch on general inputs.

Each parent cell can choose its own cuts. At shared sides we propagate subdivision points only once. Near a corner, cells with several sites allow a detour through a third cell using two bridges. A simultaneous avoidance argument controls the remaining close pairs.

* [Current manuscript and proof order, Chinese](local-grids/README.md) · [Construction](local-grids/01-构图与一般界.md) · [Limits of the method](local-grids/05-九点局面.md)
* Run **python -B local-grids/replay.py** with standard Python 3.10+ and assertions enabled. Compare with [the reference log](local-grids/checks.txt). Finite tests do not establish the asymptotic estimate.
* [Earlier English manuscript](general-bound/README.md) gives the weaker square-root exponent with a subpolynomial factor using a different construction.

Both general bounds have received internal mathematical checks. Neither has been formally verified or externally peer reviewed. AI tools contributed extensively to the research, verification and writing.

## An exact finite result

For one 108-site subset of the triangular lattice, the smallest possible worst-pair stretch is **exactly 3**. Even allowing crossings cannot improve the optimum on this instance. The upper bound uses a particular plane graph. The lower bound excludes every graph of degree at most three with stretch strictly below 3 on these sites.

[Read the argument](研究报告.md) · [Inspect the checker](proof/lattice.py) · [Download the interactive figure](108点交互图.html)

From the repository root, run the following with Python 3 and its standard library.

```sh
python proof/lattice.py
```

The checker reads the supplied data and compressed proof traces. A successful run ends with `PASS. Exact optimum 3 on 108 sites. Propagation and puncture lemmas verified.` The propagation and puncture checks concern separate claims in the report. One instance gives a lower bound for a universal constant, without establishing its existence.

## A construction for a restricted family

The [recursive grid manuscript](round2/递归矩形格.md) proposes a degree-three plane construction with stretch at most **9** at arbitrary finite depth. Each template is a complete rectangular grid. Descendants must remain within 1/20 of the local nearest-site separation from their template site. Dropping that separation condition would require another argument.

[Overview and limitations](round2/第二轮研究报告.md) · [Verification guide](round2/复核说明.md) · [Layered example](round2/分层图.html)

Reports are in Chinese. Save the HTML files locally and open them in a browser. The second-round proofs are drafts. Finite tests do not verify their universal claims. AI contributed substantially to the arguments, software and writing. No external peer review or claim of priority. See [rights](RIGHTS.txt) and [file hashes](SHA256SUMS).