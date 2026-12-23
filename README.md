# Plane spanners of maximum degree three

MercuryOM · Computational geometry · Research archive

Can every finite set of points in the plane be joined by straight, noncrossing edges with at most three edges incident to each site and a universal bound on detour? No additional sites are allowed. **This general question remains open here.**

**Reading guide.** Start with the 108-site certificate below for a reproducible finite result. The later Chinese-language reports study a restricted family of grids and are preliminary.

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
