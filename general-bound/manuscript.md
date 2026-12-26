# A stretch bound for plane graphs of maximum degree three by grouping rows

**MercuryOM** · R6 · Mathematical proof draft · No external peer review or formal verification

## 1. The assertion

Given a finite set $P$ of distinct sites in the Euclidean plane, call a graph **admissible** if it is simple, connected and undirected, has vertex set exactly $P$ at its given positions, and has maximum degree at most three. Edges are straight segments. No open edge contains a site. Two distinct edges may meet only at a common endpoint. In particular, adding a vertex at a crossing is forbidden. We use Euclidean edge lengths, write $d_G$ for shortest-path distance, and put

$$
t(G)=\max_{p,q\in P,\ p\ne q} \frac{d_G(p,q)}{|pq|},
\qquad
F_3(n)=\sup_{|P|=n}\min_{G\text{ admissible on }P} t(G).
$$

The minimum has a nonempty domain. Order the sites along a direction with distinct projections and connect consecutive sites. The open projection intervals of these edges are disjoint.

**Theorem (proposed).** For every $n\ge 2$ and every such $P$ of size $n$, one admissible graph serves all pairs with

$$
F_3(n)\le \sqrt n\,\exp\!\big(O(\sqrt{\log(2n)})\big).
$$

More precisely, absolute constants $C,K$ suffice so that for each $P$ one can choose $G$ with $d_G(p,q)\le C\sqrt n\exp(K\sqrt{\log(2n)})|pq|$ for **every** $p,q\in P$. All logarithms are natural unless a base is specified.

Equal distances, collinear triples, fully collinear or cocircular inputs and arbitrary ratios of largest to smallest positive distance are allowed. A singleton needs no edges. Repeated descriptions of one location describe one set element. Distinct vertices at coincident locations would make the ratio undefined and are outside the model.

**Idea.** A coarse cut may separate an exceptionally close pair. We reserve a connection across that cut inside two much smaller cells. Several pairs can use the same edge. To keep routes short, we peel off one column at a time and group its rows according to point counts on both sides. This gives a route through only $16b$ of the up to $4b^2$ small cells per round. The cost of increasing $b$ is a tighter distance threshold in the grid selection argument.

Sections 2–5 construct and analyze the graph conditional on three grid properties. Sections 6–8 prove these properties simultaneously. Section 9 chooses the final exponent. The argument is existential. Neither running time nor grid depth is bounded here in terms of the number of sites alone.

## 2. A product grid and its binary cuts

### 2.1. Scales

Translate one point to the origin and scale to diameter one. Choose a single orthonormal frame by rotation. These operations preserve incidences, betweenness on lines and stretch. All sites are in $[-1,1]^2$ in every such frame. Define

$$
N=\max(n,2^{150}),\quad L=\log(2N),\quad b=\lceil e^{\sqrt L}\rceil,\quad
c=10^{-12},\quad \eta=\frac{c}{\sqrt N\,L b^2},\quad \theta=\eta/b,\quad r_j=4b^{-j}.
$$

The large floor on $N$ only simplifies inequalities. We never add points. For $x=\log N\ge100$, we have $\sqrt L\le0.101x$, $\log b\le\sqrt L+\log 2\le0.11x$ and $\log L\le\log(1+x)\le0.05x$ (the ratio $\log(1+x)/x$ decreases). Since $-\log c<28$, these imply

$$
16\le b\le N,\qquad N^{-2}<\theta<\eta<1/(1000b).
$$

Take the first $J$ with $\sqrt2\,r_J<N^{-2}\min_{p\ne q}|pq|$. It exists since the set is finite and its sites are distinct. We specify the grids through level $J$ even if the cells become singletons earlier. A connection chosen near the top of the tree may still need a finer grid to locate its endpoints.

The root is $[-2,2]^2$. At the start of round $j$ the grid is the product of two interval partitions with lengths in $[r_j/2,r_j]$. For $0\le j<J$ split each axis interval into at most $2b$ subintervals of lengths in $[r_j/(2b),r_j/b]$. Use each line across the entire other axis. The resulting **small cells** of this round are the **starting cells** at level $j+1$. Level $J$ has at most one site per cell.

### 2.2. The order of cuts

Fix the grids first. Realize each round inside each starting cell by binary splits along the new grid boundaries. Call the rectangle just before a split its **source** and the segment dividing it the **seam**. A split is active when both children contain sites. Rectangles are understood with their boundaries, and sites avoid all grid lines. Even in empty or singleton regions one may perform every split conceptually.

A subproblem $V$ consists of consecutive small-cell columns and consecutive small-cell rows. Start with the entire starting cell.

1. In a single column, separate the rows by binary horizontal cuts along row boundaries until all rows are separate. Otherwise cut off the leftmost column $A$, leaving a rectangle $B$ on its right.
2. If both $A$ and $B$ contain at least two sites each, scan whole rows upwards. End a **row block** at the first row where the running totals on both sides reach at least two. Reset both counters. Merge any unfinished tail into the last completed block. At least one block completes because both totals suffice. If either side has fewer than two sites, use the full height as one block.
3. Split both $A$ and $B$ along the block boundaries from bottom to top. Finish both sets of block cuts before refining further. For each block $I$, split the column segment $A_I$ into rows and recurse on the remaining columns $B_I$ within that block.

Each recursive column problem has fewer columns. The procedure produces every small cell, including those following empty rows or columns. Joining the rounds gives **one binary tree**. Starting cells, direct children of splits and the rectangles $A_I,B_I$ are nodes of this tree. Two nodes with overlapping interiors are comparable by inclusion. This statement will be used only for actual nodes. Arbitrary unions of grid cells need not have this property.

### 2.3. The three requirements

For each pair separated by an active split in round $j$, write $d$ for its distance. This is the unique split where the two sites belong to different children of one source. Call the pair a **demand** there if $d<\theta r_j$. Its target is the first $k>j$ with $r_k\le d/\theta$. The choice of $J$ ensures such a level exists. Minimality and the strict threshold imply

$$
\theta r_k\le d<\theta r_{k-1}=\eta r_k.
$$

We need the following properties of the frame and lines.

* **Separation.** Both coordinate projections are injective on the sites, no site lies on a grid line, and every pair split in round $j$ satisfies $d\ge N^{-10}r_j$.
* **Alignment.** At level $k$ the two sites of every demand occupy cells immediately adjacent across their original seam, sharing a full side. Call these their **nominal cells** and their common interval parallel to the seam their **band**. A band is generally much smaller than a row block.
* **Strip exclusion.** At an active split with a singleton child, the sites of the source cannot all be within $\eta r_j$ of any one internal wall perpendicular to the seam. For a horizontal cut the walls in question are the left and right sides. Internal walls include those created earlier in the same round and exclude the root frame.

The selection proof will bound failures for the full set of possible lines even though the order of the cuts depends on which cells are occupied.


## 3. Choosing all edges before any query

Here a **bridge** means an edge across a seam, regardless of whether deleting the edge disconnects the graph. Every bridge has two **landing rectangles**, one on each side. They share a complete side on the seam. For a vertical seam we join the easternmost site of the left rectangle to the westernmost site of the right rectangle. For a horizontal seam join the highest site below to the lowest site above. All these extrema are unique.

At inactive splits add nothing. At each active split apply the following rules.

**Delayed bridges.** List all demands at this source. Among their distinct bands keep those minimal under inclusion. For equal bands choose one with latest target, resolving any remaining tie arbitrarily. For each retained band put a bridge between its two nominal cells, which serve as the landing rectangles. Both endpoints are within $\eta r_k$ of the seam at this bridge's target $k$. The witnessing sites have that property and taking facing extrema can only reduce their normal distances.

The band intervals come from nested partitions of one axis. Thus distinct retained bands have disjoint interiors. Each demand's band contains a retained band, since the list is finite. Its target is at least as late as the demand's target, because intervals strictly shrink at each refinement. Along the other axis the intervals touching a fixed seam on its two sides also shrink by inclusion. Hence **a single chosen edge has one endpoint in each of the original demand's nominal cells**, even if the actual landing rectangles are smaller. This is the reason a later connection can serve several demands.

**Ordinary and supplementary bridges.** Except at a vertical split with several row blocks, add one ordinary bridge using the two direct children if there are no demands. With any demands the delayed bridges suffice at such a split.

At a vertical split with several blocks, keep all delayed bridges and omit the ordinary bridge. Each delayed bridge lies within one small-cell row, between the first and second columns, because its landing level is at least $j+1$. For each block $I$ without a delayed bridge add a supplementary bridge with landing rectangles $A_I,B_I$. Each contains at least two sites by the rule for ending blocks. The right rectangle covers **all** remaining columns in that block. Its first column may be empty.

These instructions ensure an edge across every active split. The landing rectangles are tree nodes even when the edge was specified at a strict ancestor. All edges are now fixed. Induction up from the terminal grid gives connectivity inside each occupied node using the edges from its own subtree. An inactive split requires only the nonempty child, if any. At an active split a bridge connects the two internally connected children.

## 4. Why the graph is admissible

### 4.1. Supporting lines and possible intersections

The endpoints are strictly inside their respective landing rectangles. The common interval along the seam contains both tangential coordinates in its interior. Thus each half of the open segment before it reaches the seam lies inside its landing rectangle and strictly beyond the supporting line of its sites in the normal direction. The seam point is in the relative interior of the shared side and is on a grid line. No open edge contains a site.

Each edge has a unique source, the first split of its endpoints. Bridges at one source occupy disjoint open tangential intervals. This includes supplementary edges because their blocks have no delayed bridges. There are no repeated edges. Distinct edges on a common line cannot overlap in positive length, since that would require a repeated edge or an endpoint inside an open edge.

Incomparable sources have disjoint interiors. Consider two bridges with one source a strict ancestor of the other. Call them the earlier and later bridges, according to their **sources**. The later source lies on one side of the earlier seam. If it is contained in the earlier landing rectangle on that side, its bridge stays in the convex hull of sites there, clear of the earlier open segment by support. If its interior misses that rectangle's interior, there can be no open intersection either.

Suppose then that the later source strictly contains the earlier landing rectangle on its side. By symmetry let the earlier bridge $pq$ cross $x=c_0$ from left to right, and let the later source be on the left, containing the landing rectangle $R=X\times I$ of $p$. At an intersection $m$ of the two open segments we would have $x_p<x_m<c_0$ and $m$ interior to $R$. The later split cannot cut through the interior of its descendant $R$.

**Parallel seams.** A later vertical seam $x=a$ must have $a\le\inf X$ since $R$ reaches the wall $x=c_0$. The right endpoint $h$ of the later bridge has $x_h>x_m>x_p$, and its landing rectangle contains $m$ in its interior. That rectangle and $R$ are comparable. If it is contained in $R$, then $h$ contradicts the choice of $p$ as easternmost. If it contains $R$, then $p$ contradicts the choice of $h$ as westernmost.

**Perpendicular seams.** Reflect vertically if necessary so the later seam $y=a$ satisfies $a\le\inf I$. Let $h,g$ be the upper and lower endpoints of the later bridge. Its two landing rectangles have the same horizontal interval $K$. The upper rectangle contains $m$ in its interior.

We first show $y_h\le y_p$. If the upper rectangle contains $R$, this follows from the choice of $h$ as lowest there. Otherwise it is contained in $R$, so $x_h\le x_p$. Now $x_m>x_p$ forces $x_g>x_p$, putting $x_p$ inside $K$. Since $p$ is above the seam, it is in the upper rectangle or above it. Both possibilities give $y_h\le y_p$.

We have $y_h>y_m\ge\min(y_p,y_q)$ and $y_q\in I$. Hence

$$
y_g<a<y_q<y_h\le y_p.
$$

In particular $y_h$ lies in $I$. Since $x_h<c_0$, having $x_h>x_p$ would put $h$ in $R$ farther east than $p$. Thus $x_h\le x_p$. At height $y_h$ the earlier segment is at least as far right as $h$. At height $y_q$ it reaches $q$, strictly to the right of the later segment. The difference of their horizontal coordinates varies affinely with height and is strictly positive between these heights. This excludes $m$.

Endpoint contacts with an open segment have already been excluded. The proof uses no assumption about general position beyond the chosen projections and grid lines. In particular, on a wholly collinear input a connected such drawing must join consecutive sites and has stretch one.

### 4.2. From four directions to three incident edges

Label a bridge endpoint by the supporting direction used in its landing rectangle. The left endpoint at a vertical seam receives east, the right endpoint west, and similarly for north and south. These labels refer to the extrema, irrespective of the slope of the bridge.

A site $u$ receives each direction at most once. All its sources lie on its path down the tree, and different bands at one source cannot share $u$. Suppose it has received east. At a later active vertical split whose source lies inside that landing rectangle, $u$ is still easternmost, so it lies in the right child. If the later source strictly contains the landing rectangle, that source is inside the original left child and still reaches the original seam on the east. Its vertical split must send the landing rectangle to the right child. Either way $u$ cannot receive east again. The other directions follow by symmetry.

Suppose $u$ receives all four directions. Take the **last active split** on its path, with source $U$ in round $j$. By symmetry it is horizontal and $u$ goes upwards. The upper child contains only $u$, since another site with it would require a further active split before level $J$. The east and west edges come from strict ancestors. Call each of these edges settled at $U$ if its landing rectangle at $u$ contains $U$, including equality.

If both are settled, $u$ is both easternmost and westernmost in $U$, impossible with distinct projections and at least two sites. Any unsettled rectangle is a strict descendant of $U$ and lies inside the singleton child. An ordinary edge from an ancestor has already settled. A supplementary landing rectangle must contain at least two sites. Thus each unsettled edge is delayed.

Such a rectangle touches its original seam, which must still be the corresponding internal wall of $U$. As the landing level is at least $j$, the site is within $\eta r_j$ of that wall. Both directions cannot be unsettled because the width of $U$ is at least $r_j/(2b)>2\eta r_j$. Suppose east alone is unsettled. The settled west edge makes $u$ the westernmost site in $U$, so every site there is within $\eta r_j$ of the east wall. This contradicts strip exclusion. The reflected case is identical. The maximum degree is at most three.


## 5. Routes in the fixed graph

### 5.1. A short route through the small cells

In one starting cell contract each occupied small cell to a vertex. Use as adjacencies just the actual bridges whose sources belong to this round in this starting cell. This includes delayed bridges, however deep their landings. Count visited cells including both ends of a path.

Within a column subproblem $V$ let $m$ be its number of columns and $h$ its number of rows containing a site somewhere in $V$. We claim that **from any occupied cell in the first nonempty column** we can reach any occupied cell in $V$ using at most $h+3m$ cells. We need two observations.

* Consecutive occupied cells of the leftmost column form a vertical chain. At the horizontal split first separating two such cells, the source lies in that column. An ordinary edge uses the highest occupied row below and the lowest above. If there is a demand, any delayed bridge there uses the two rows immediately adjoining the seam, so there is no empty row between them. Either way these are the two consecutive occupied cells. The argument applies to block cuts in the column as well as the cuts within blocks, and to the single remaining column.
* Suppose $A$ is occupied and the target is in $B_I$. In a single block we have $A_I=A$. With several blocks both sides of each are occupied. A bridge goes from $A_I$ to the **first nonempty column** of $B_I$. For ordinary or supplementary edges this is the westernmost-site rule. For a delayed edge, contact with the seam forces the first column of $B_I$ itself to be occupied.

For the induction on $m$, skip an empty first column, since there is just one block in that case. If the target is in the occupied first column, use the chain, visiting at most $h$ cells. This includes the base case. Otherwise let $a$ count occupied rows in $A$ and $h'$ count occupied rows in the target rectangle $B_I$. Then

$$
a+h'\le h+3.
$$

Indeed, a row counted twice belongs to $I$ and has sites on both sides. Just before a block completes, one side has accumulated at most one site, so at most one row so far is occupied on both sides. The completing row contributes at most one more. A merged unfinished tail contributes at most one further such row. When one side has fewer than two sites to begin with, at most one row can be counted twice in the whole block. For example, three rows with one site on each side in each row give two rows followed by a merged tail, attaining three.

Follow the chain to the chosen bridge, cross it and use induction from its right endpoint. Counting that endpoint only in the recursive part gives at most $a+h'+3(m-1)\le h+3m$ cells. This proves the claim.

Choose one common start in the first nonempty column and concatenate the reverse of one route with the other. Erasing loops gives a simple path between any two occupied cells visiting at most

$$
2(h+3m)\le 16b
$$

cells, since $h,m\le2b$. We retain an actual bridge for each step. Its endpoint in an intermediate cell may differ from the next bridge's endpoint there. Connect these two sites recursively inside that cell. The first and last cells similarly connect to the requested sites. If both sites start in one small cell, recurse just once in it. This uses at most one recursive call per visited cell.

### 5.2. Diameter inside a starting cell

Start at scale $s$ and route between two of its sites. At relative depth $\ell$, the recursion visits disjoint occupied cells, each at most once. Consequently there are at most $\min(n,(16b)^\ell)$ calls, each using at most $16b$ bridges of length at most $\sqrt2\,s b^{-\ell}$. A singleton costs zero. Set

$$
t=\lfloor\log_{16b} n\rfloor,\qquad \rho=\frac{\log 16}{\log(16b)}.
$$

Then $16^t\le n^\rho$ and $b^{t+1}\ge n^{1-\rho}$. Splitting the geometric sum gives

$$
\sum_{\ell\ge0} b^{-\ell}\min(n,(16b)^\ell)
\le \sum_{\ell=0}^t16^\ell+\frac{n b^{-(t+1)}}{1-1/b}
\le \frac{32}{15} n^\rho.
$$

Multiplication by $16\sqrt2\, b s$ bounds the internal route length by $50 b s n^\rho$. The bound applies to starting cells. We never need such a claim for a rectangle partway through a round. Long runs of levels with just one occupied descendant incur no factor depending on $J$.

### 5.3. Every pair

For any two distinct sites at distance $d$, consider their first split, in round $j$. If $d\ge\theta r_j$, use the route inside their common starting cell at level $j$, with $r_j\le d/\theta$. Otherwise Section 3 supplies one actual edge between their two nominal cells at level $k$. Reach its endpoints inside those respective cells. Their union has diameter at most $\sqrt5\,r_k<3r_k$ and $r_k\le d/\theta$. Thus in the latter case the length is at most $(100 b n^\rho+3)d/\theta$. Both cases give

$$
t(G)\le 103 b n^\rho/\theta .
$$

The graph was fixed in Section 3. Only the choice of route depends on the pair. We next justify that the grids assumed there exist.


## 6. Sampling all lines in advance

Choose the frame by a uniform angle in $[0,2\pi)$. Given the rotation, sample the two axis partitions independently. In a round with scale $r=r_j$, for every interval of length $w\in[r/2,r]$ set

$$
m=\left\lceil\frac{4bw}{3r}\right\rceil .
$$

Start with $m$ equal parts. Move each internal division point independently and uniformly by an amount in $[-r/(100b),r/(100b)]$. Use fresh randomness at each round. The existing endpoints stay fixed. We have $m\le2b$ and

$$
\frac{r/b}{4/3+2/b}\le w/m\le\frac{3r}{4b}.
$$

The length of each part changes by at most $0.02r/b$. Since $b\ge16$, the new lengths lie in $[r/(2b),r/b]$. The sampling intervals of different new lines on one axis are disjoint. The finite grids can be generated without choosing the binary cuts.

**Line counts.** Take windows fixed given the rotation, before seeing any lines. We count only internal grid lines. Conditional on the rotation and all preceding rounds, the expected number of new lines of one axis in a window of length $u$ is at most $50bu/r$. Indeed each uniform density is $50b/r$ on its own sampling interval and these intervals are disjoint. Conditional on just the rotation, earlier rounds contribute at most $50bu/((b-1)r)$ by summing the geometric series of reciprocal scales. Through the current round the total is at most $60bu/r$.

For windows of lengths $u,v$ on one axis, require a new line in the first and a **different** line, new or earlier, in the second. The expected number of ordered such pairs, hence also the probability of existence, is at most

$$
50^2\left(1+\frac1{b-1}\right)b^2uv/r^2\le3600 b^2uv/r^2.
$$

For two new lines, condition on earlier rounds and sum products of probabilities over distinct independent displacements. For an older second line, first hold the older lines fixed, apply the fresh bound, then average over the old count. Overlapping windows cause no difficulty because the diagonal pair is excluded. For windows on different axes we may multiply the separate bounds conditional on the rotation.

We always estimate probabilities in this original experiment. When an implication uses a previously established good property, we bound the event of a later failure **together with** that property by a union of events in the original experiment. No density is asserted for a particular cut chosen by the occupancy rule.

## 7. Handling arbitrarily many scales

### 7.1. Separation and clearance

For a fixed pair at distance $d$, a split in a round with $r_j>N^{10}d$ requires a new line in a projection interval of length at most $d$. Summing over both axes and these rounds gives a probability at most $100 b N^{-10}/(1-1/b)\le120bN^{-10}$. Over all pairs the cost is at most $120 b N^{-8}$. Projection ties occur at finitely many angles for each pair. Hitting a site with a new line has probability zero by continuity, and the root frame stays at distance at least one.

Call a round relevant if some pair distance belongs to $[N^{-30}r_j,N^{30}r_j]$. Each distance yields at most $1+60\log N/\log b\le24L$ such indices, determined independently of all sampling. In every relevant round exclude any site within $N^{-40}r_j$ of an internal line of that or an earlier round. The cost is at most

$$
24N^2 L\cdot N\cdot 2\cdot 60b\cdot 2N^{-40}
=5760 b N^{-37}L .
$$

The two factors of two are for the axes and the two sides of a window. Clearance is needed only in these rounds.

### 7.2. Representatives fixed before the rotation

For counting rarer local events we need a smaller list than all pairs at all relevant levels. Put $\delta_j=N^{-60}r_j$ and $Z_J=P$. Working backwards, take a maximal subset $Z_j$ of $Z_{j+1}$ with interpoint distances strictly greater than $\delta_j$. Continue to negative indices with the same formula for $r_j$ until only one point remains, then keep that singleton. All these choices use distances alone with a fixed order for ties.

By maximality, moving to the next coarser set costs at most $\delta_j$ at that step. Fix these choices of replacements, leaving surviving sites unchanged. Each site has a representative in $Z_j$ within $2\delta_j$ by geometric summation. Define

$$
A_j=\{z\in Z_j\mid \text{some }y\in P\text{ satisfies }N^{-15}r_j\le |zy|\le4r_j\}.
$$

For $z\in A_j$, replacing $y$ by its representative gives a distinct neighbor of $z$ in $Z_j$ at distance at most $5r_j$. Take $a=\lceil\log_b(20N^{60})\rceil$. The sites of $Z_{j-a}$ are more than $10r_j$ apart. Each active representative in $A_j$ that survives in this coarser set can point to a neighbor that disappears. Two survivors cannot point to the same neighbor by the triangle inequality. Counting also the active representatives that disappear gives

$$
|A_j|\le 2(|Z_j|-|Z_{j-a}|),\qquad
\sum_{j=0}^J|A_j|\le 2aN\le50NL.
$$

Indeed the differences telescope separately in each residue class modulo $a$, and $a\le1+(\log20+60\log N)/\log16\le25L$. This bound is independent of the depth.

On separation and clearance, each site in an active source of round $j$ can use a site in the opposite child as a witness at distance in $[N^{-10}r_j,\sqrt2 r_j]$. This makes the round relevant. Moving the first site to its representative leaves the witness distance in $[N^{-15}r_j,4r_j]$, and $2\delta_j<N^{-40}r_j$ keeps the representative in the same small cell. In particular it belongs to $A_j$ and to the same child of the same source.

### 7.3. Simultaneous alignment

Take a demand from round $j$ with target $k$. The seam persists as a grid boundary. Since $d<\eta r_k<r_k/2$, both sites lie in the immediately adjacent normal intervals at level $k$. Failure of alignment requires a perpendicular line separating the sites tangentially. It was generated in some round $\ell$ between $j$ and $k-1$ inclusive, since the sites shared a starting cell in round $j$. We allow $\ell=j$.

Both sites lie within $\eta r_\ell$ of both lines. Separation gives $N^{-10}r_\ell\le d<r_\ell$. Thus by the distance test of Section 7.2 the representative of either site at level $\ell$ belongs to $A_\ell$ and lies within $2\eta r_\ell$ of both lines. The sites need not belong to the same source at level $\ell$.

For each preset $z\in A_\ell$ place a window of length $4\eta r_\ell$ around each projected coordinate. We need a new line on one axis and a line through the current round on the other. Conditional independence of the axes and both choices of axis order give total cost at most

$$
2(240 b\eta)^2\sum_\ell |A_\ell|
\le 5\,760\,000\,NL b^2\eta^2.
$$

This counts the location of a possible failure once in the list of representative events. There is no further factor for the number of demands or their possible delays.


## 8. The strip event

### 8.1. Reducing to a fixed representative

Consider a horizontal split of a source $U$ at scale $r=r_j$ with a singleton $u$ above, a nonempty child below and every site within $H=\eta r$ of an internal right wall. There are eight choices of axis, singleton side and wall. We analyze this one. Take the representative of any site in the lower child. On the good events of Section 7.1 it is still in that child and belongs to $A_j$.

Now fix a prespecified $z\in A_j$ and use coordinates relative to $z$ after rotation. For $z$ to play this role we must have all of the following.

1. An internal vertical line from this or an earlier round is in $(0,H]$.
2. A new horizontal line is in $(0,y_u)$ and $|x_u|\le H$.
3. Every input site with $-r/(5b)<x<-H$ and $y>0$ is above the top wall of $U$.

For the last observation, the left wall is at most $H-r/(2b)<-r/(5b)$ and the bottom is below $z$. Such a site below the top would lie in $U$ outside the strip. A site on a wall has already been excluded.

We will replace items 2 and 3 by necessary events depending only on the angle and horizontal lines. Conditional on the angle, item 1 then contributes a separate factor of at most $60b\eta$. In particular we will not condition on the identity of the random source.

If $|zu|\le1000 bH$, all candidates use the single window $(0,1000bH)$ for item 2. The joint cost is at most $60b\eta\cdot60b(1000bH)/r=3\,600\,000 b^3\eta^2$ per representative and orientation.

### 8.2. Far candidates and the top wall

For the remaining distances use dyadic intervals $[D,2D]$ starting at $500bH$ and doubling the lower endpoint while $D\le2r$. The source has diameter at most $\sqrt2 r$. There are at most $4L$ intervals since $\eta>N^{-2}$ and the count is at most $1+\log_2(2r/(500bH))$ when nonempty.

Fix such an interval. In the original plane, before rotating the axes, partition the directions from $z$ into at most $\lceil200\pi b\rceil\le630b$ sectors of width at most $1/(100b)$. Divide each sector clockwise into angular bins of width

$$
\gamma=2H/D\le0.004/b ,
$$

allowing only the last bin to be shorter. Resolve boundary ties consistently. Classify bins by their **original index modulo eight**, then discard empty bins. Use every site at distance in $[D,2D]$ in these bins, without any test of membership in a random source.

Fix a sector and a residue class. Number its occupied bins clockwise from $1$ to $m$, with minimum radii $d_i$ and prefix minima $M_i=\min_{h\le i}d_h$. If $u$ is in bin $i$, its direction is within $\arcsin(H/D)\le\gamma$ of the upwards axis by item 2. Thus the admissible rotations for this bin have total angular measure at most $3\gamma$, even across the angle origin.

Every point of an earlier bin in this class lies to the left of the upwards axis, at angular difference between $6\gamma$ and $0.014/b$. Indeed there are at least seven full intervening bin widths, from which we allow one width for the possible deviation of the axis. The upper estimate is the sector width plus $\gamma$. The short final bin cannot be one of the intervening bins. Thus these earlier candidates have positive height and leftward displacement bounded below and above by

$$
D\sin(12H/D)>H,\qquad
2D(0.014/b)\le0.056r/b<r/(5b),
$$

respectively. The first inequality follows from $\sin t\ge t-t^3/6$ for $0\le t\le12/(500b)$. Item 3 puts **all** these sites above the top wall.

For $i>1$ that wall must therefore be internal, as the root frame contains every site. It is a horizontal line through the current round, distinct from the new line separating $z$ and $u$. This remains true if both lines were generated in round $j$. The wall is above $u$ and below every earlier candidate. Since $y_u\ge |zu|-|x_u|\ge d_i-H$ and each earlier height is bounded by its radius, the top wall is in the fixed window

$$
[d_i-H,M_{i-1}].
$$

An inverted window is empty. With $[v]_+=\max(v,0)$, the sum of window lengths satisfies

$$
\sum_{i=2}^m[M_{i-1}-d_i+H]_+
\le\sum_{i=2}^m(M_{i-1}-M_i+H)
\le D+mH\le2D.
$$

Here the prefix minima drop by at most $D$ in total and $m\le1+1/(100b\gamma)$, so $mH\le H+D/(200b)\le D$. Using prefix minima allows the individual minimum radii to rise repeatedly.

### 8.3. Summing the probabilities

The first occupied bin needs only the new horizontal cut in $(0,2D)$, of probability at most $120bD/r$. Each later bin also needs the distinct top line. Use the two-line bound of Section 6 with first window length $2D$ and the top windows just summed. Integrate over the allowed rotations for each bin, bounding the angular density $1/(2\pi)$ by one. The combined horizontal and angular cost for a sector, class and distance interval is at most

$$
3\gamma\left(120bD/r+14400 b^2D^2/r^2\right)
\le 6(120+28800)b^2\eta .
$$

This estimate used $D\le2r$. The independent vertical factor $60b\eta$ is uniform in the angle and can be applied inside the integral. Swapping axes or reflecting the picture gives the same estimates, reversing the bin ordering when needed.

Put $T=NL^2 b^4\eta^2=c^2$. Multiplying the far estimate by the vertical factor, $630b$ sectors, eight classes, $4L$ intervals, eight orientations and $50NL$ representatives bounds the far cost by $83\,955\,916\,800\,000\,T$. The near cost is at most $1\,440\,000\,000\,T$ and alignment costs at most $5\,760\,000\,T$. Thus all failures, including separation and the auxiliary clearance test, have total probability at most

$$
120bN^{-8}+5760 b N^{-37}L+10^{14}c^2<1 .
$$

The last inequality follows already from $b,L\le N$, $N\ge2^{150}$ and $c=10^{-12}$. One rotation and one full set of grids therefore satisfy all three requirements at once. This also shows why charging separately for each potential singleton would be too expensive.

## 9. The exponent and small inputs

Use that successful grid in Section 5. Substituting $\theta=c/(\sqrt N\,L b^3)$ yields

$$
t(G)\le 103 b n^\rho/\theta
\le (103/c)\sqrt N\, L b^4 N^\rho .
$$

Since $e^{\sqrt L}\le b\le2e^{\sqrt L}$,

$$
\rho\log N=\frac{(\log16)\log N}{\log(16b)}\le(\log16)\sqrt L,
\qquad \log L\le\sqrt L .
$$

Thus $L b^4 N^\rho\le16\exp((5+\log16)\sqrt L)$ and a deliberately loose bound is

$$
t(G)\le 2\cdot10^{15}\sqrt N\,\exp(8\sqrt{\log(2N)}).
$$

When $n<2^{150}$ this is an absolute constant independent of the configuration, so it can be absorbed into the multiplicative constant for the bound in $n$. The actual vertex count remains $n$ throughout. Inverting the initial similarity returns the graph to the input positions without changing its stretch. This proves the proposed estimate

$$
F_3(n)\le \sqrt n\,\exp\!\big(O(\sqrt{\log(2n)})\big).
$$

For every fixed $\epsilon>0$ this implies $F_3(n)=O_\epsilon(n^{1/2+\epsilon})$ because $\sqrt{\log(2n)}=o(\log n)$. The bound retains a growing subpolynomial factor. It gives no pure square-root estimate, optimal exponent, growing lower bound or universal constant stretch result.

## 10. Relation to earlier work and status

The earlier MercuryOM manuscript *A sublinear stretch bound for plane straight-line graphs of maximum degree three* proposed $O(n^{0.635})$. Its version and the background references are identified in the [source notes](SOURCES.md). The present argument retains supporting extrema, delayed connections and angular windows. The row blocks and the count of cells on a route replace the earlier analysis of future marks and lost area. Taking $\epsilon=0.1$ above implies the older numerical bound independently of that argument. No result about a restricted construction or a separate finite certificate is required.

AI contributed substantially to the argument, internal review, implementation and exposition. This is a research draft without external peer review or formal verification. The [finite checks](REPRODUCE.md) test selected configurations and arithmetic. All statements about arbitrary inputs, simultaneous sampling and asymptotic growth depend on the proof above.

