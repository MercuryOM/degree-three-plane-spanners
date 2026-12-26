# Sources and version notes

**MercuryOM** · [R6 proof](manuscript.md) · [Reproduction guide](REPRODUCE.md)

## Research lineage

This English synthesis draws on two internal R6 notes about column grouping and sampling and a separate internal review of the same argument. The following SHA-256 fingerprints identify the source versions. Reading the proof and replaying its checks require no access to the internal notes.

| Source | Contribution | SHA-256 of the input |
| --- | --- | --- |
| R6, note 01, column grouping | Binary cuts, bridge choices, geometry, routes | `ac6d7aaf34c4f0476b5cf0a3a9dee03efd50fa3a8ade2d880bc07f76960899db` |
| R6, note 02, sampling | Line densities, representatives, alignment and strips | `17b67a40225fd9c15db915f7136d3dc4867871d82f849181d3f07f68a6212f70` |
| Internal mathematical review of R6 | Explicit constants, probability bookkeeping, detailed checks of the construction | `507d3d19c41b80da19d6f898b6fe8332b6f09d8533be06af57a16c7645ff8cd0` |

The [equal-grid tests](checks/verify.py) come from the construction notes. The [unequal-grid tests](checks/stress.py) and [arithmetic tests](checks/windows.py) come from the separate review. The latter implementation of the graph construction imports no code from the first. An explanatory comment and a module description were edited for this edition. The [runner](check.py) and [expected results](data/expected.txt) were prepared for this package using a fresh replay. No third-party datasets are required.

## Earlier material

MercuryOM, *A sublinear stretch bound for plane straight-line graphs of maximum degree three*, earlier research draft, proposed $O(n^{0.635})$. The SHA-256 of the earlier manuscript is `c0ae57e12689190805a279522928dd83ed348ee9eca0653bbc3828bc1c98d0be`. This identifies a specific manuscript without assuming an external publication date. Its experiments and its argument about future marks are separate from this edition. The earlier 108-site certificate also remains separate. No verification of those historical results is implied here.

## Background reading

The first two references are retained from the earlier draft. The third is a comparison cited in the internal review. These are bibliographic pointers only. The proof is self-contained.

1. Iyad Kanj, Ljubomir Perković and Duru Türkoğlu. [Degree Four Plane Spanners: Simpler and Better](https://arxiv.org/abs/1603.03818), 2016.
2. Ahmad Biniaz, Prosenjit Bose, Jean-Lou De Carufel, Cyril Gavoille, Anil Maheshwari and Michiel Smid. [Towards Plane Spanners of Degree 3](https://arxiv.org/abs/1606.08824), revised 2017.
3. Adrian Dumitrescu and Anirban Ghosh. [Lower bounds on the dilation of plane spanners](https://arxiv.org/abs/1509.07181).

## Disclosure

AI contributed substantially to developing the proof, checking the arguments internally, generating and testing code, and drafting the text. The separate internal review is part of this research process. There has been no external peer review or machine-checked proof. No literature priority, practical algorithm or optimality is claimed. This package grants no new license.
