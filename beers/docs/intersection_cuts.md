# Intersection Cuts and Disjunctive Cuts for KKT-Reformulated LP-LP Bilevel Problems

---

## 1. The Balas (1971) Intersection Cut

### 1.1 Setup and Notation

Let the single-level KKT reformulation be written as a mixed-integer program (MIP) whose continuous relaxation at a given B&B node has an LP optimal vertex $x^*$. Let $B$ denote the optimal basis at $x^*$, with $B^{-1}$ the basis inverse. Partition the variables into basic ($x_B$) and non-basic ($x_N$). Non-basic variables are at one of their bounds: lower bound $\ell_v$ or upper bound $u_v$.

The simplex tableau at $x^*$ reads

$$
x_B = \bar{b} - \bar{A}_N x_N,
$$

where $\bar{b} = B^{-1}b \geq 0$ (primal feasibility) and $\bar{A}_N = B^{-1}A_N$. For each non-basic variable $x_v$ at its lower bound, define the *improving direction* $d^v \in \mathbb{R}^n$ by $d^v_v = 1$, $d^v_{v'} = 0$ for $v' \neq v$ in $N$, and $d^v_B = -\bar{A}_{B,v}$ (the $v$-th column of the tableau, negated). Moving $x_v$ from $\ell_v$ in direction $d^v$ by step $\theta \geq 0$ traces the ray $x^* + \theta d^v$ in the feasible polyhedron of the LP relaxation.

### 1.2 The Disjunction

Complementarity of the pair $(s_i, \lambda_i)$ imposes the condition

$$
s_i \lambda_i = 0, \quad s_i \geq 0, \quad \lambda_i \geq 0.
$$

This is equivalent to the *disjunction*

$$
\mathcal{D}_i \;:\; s_i = 0 \quad \text{OR} \quad \lambda_i = 0.
$$

Any MIP-feasible point must lie in $S_0 := \{s_i = 0\} \cap P$ or $S_1 := \{\lambda_i = 0\} \cap P$, where $P$ is the LP-relaxation feasible set at the node. An LP vertex $x^*$ *violates* $\mathcal{D}_i$ when $s_i^* > 0$ and $\lambda_i^* > 0$ simultaneously. In this case $x^*$ lies in neither $S_0$ nor $S_1$, and the intersection cut is designed to cut off $x^*$ while keeping all points in $S_0 \cup S_1$.

### 1.3 The Intersection Cut: Theorem

**Theorem (Balas 1971).** Let $x^*$ be a vertex of the LP relaxation $P$ with basis $B$, and suppose $x^*$ violates the disjunction $\mathcal{D}_i$, i.e., $s_i^* > 0$ and $\lambda_i^* > 0$ where both $s_i$ and $\lambda_i$ are basic. For each non-basic variable $x_v$ (at lower bound $\ell_v$), let $\bar{a}_{r_s,v}$ and $\bar{a}_{r_\lambda,v}$ denote the tableau entries in the rows of $s_i$ and $\lambda_i$, respectively. Define

$$
\alpha_v^{(0)} \;=\; \frac{s_i^*}{\bar{a}_{r_s,v}} \quad (\text{if } \bar{a}_{r_s,v} > 0), \qquad
\alpha_v^{(1)} \;=\; \frac{\lambda_i^*}{\bar{a}_{r_\lambda,v}} \quad (\text{if } \bar{a}_{r_\lambda,v} > 0),
$$

and set

$$
t_v \;=\; \min\!\bigl(\alpha_v^{(0)},\; \alpha_v^{(1)}\bigr),
$$

where the minimum is taken only over the cases that are defined. For non-basics at upper bound $u_v$, reverse the sign of the tableau column (replace $\bar{a}_{r,v}$ with $-\bar{a}_{r,v}$ and consider positive entries). If neither entry is positive (in the appropriate sense), the cut coefficient for $x_v$ is zero. Then the *intersection cut*

$$
\sum_{v \in N,\, t_v < \infty} \frac{1}{t_v}(x_v - \ell_v) \;\geq\; 1
$$

is valid for the convex hull of $S_0 \cup S_1$ intersected with $P$.

### 1.4 Geometric Intuition

The proof is direct and elegant. Consider the ray from $x^*$ in direction $d^v$ (increasing $x_v$ from its lower bound). Along this ray:

- $s_i$ changes at rate $-\bar{a}_{r_s,v}$, so $s_i$ reaches zero after $\theta = s_i^*/\bar{a}_{r_s,v}$ steps (when $\bar{a}_{r_s,v} > 0$).
- $\lambda_i$ changes at rate $-\bar{a}_{r_\lambda,v}$, so $\lambda_i$ reaches zero after $\theta = \lambda_i^*/\bar{a}_{r_\lambda,v}$ steps (when $\bar{a}_{r_\lambda,v} > 0$).

The ray *first hits the boundary* of $S_0 \cup S_1$ at step $\theta = t_v = \min(\alpha_v^{(0)}, \alpha_v^{(1)})$: at that point, either $s_i = 0$ or $\lambda_i = 0$ (or both), so complementarity holds. The intersection point is $x^* + t_v d^v$.

The intersection cut asserts that any convex combination of intersection points (one per ray direction) must be at least as far from $x^*$ as the origin of the cut. More precisely, writing any point in $P$ as $x = x^* + \sum_v \theta_v d^v$ with $\theta_v \geq 0$, the condition that $x$ is not cut off implies $\sum_v \theta_v/t_v \geq 1$. Substituting $\theta_v = x_v - \ell_v$ gives the stated cut.

The cut passes through the intersection points $\{x^* + t_v e^v : v \in N\}$ on the boundary of $S_0 \cup S_1$ and cuts off the LP vertex $x^*$ (at which $\sum_v 0/t_v = 0 < 1$).

### 1.5 Properties and Requirements

**Validity.** The cut is valid for any LP-feasible set $P$ satisfying the disjunction. No integrality of variables is required; the cut derives solely from the combinatorial structure of the disjunction $\mathcal{D}_i$.

**Deepest intersection cut.** Among all cuts valid for $\text{conv}(S_0 \cup S_1) \cap P$, the intersection cut derived from the current basis is the *deepest* cut through the LP vertex — it has the largest right-hand side relative to the gradient, given the current basis representation.

**Basis requirements.** Both $s_i$ and $\lambda_i$ must be *basic* at $x^*$ with values $s_i^* > 0$ and $\lambda_i^* > 0$. If either is non-basic, complementarity is already (weakly) satisfied and no cut is needed from this pair.

**Strength.** The intersection cut is not generally facet-defining for $\text{conv}(S_0 \cup S_1) \cap P$ but is a supporting hyperplane of the convex hull of feasible points. Its strength depends on how tightly the rays from $x^*$ hit the boundary of $\mathcal{D}_i$. When many non-basic variables drive both $s_i$ and $\lambda_i$ to zero quickly (small $t_v$), coefficients $1/t_v$ are large and the cut is strong.

---

## 2. Cuts Requiring Bounded Duals vs. Cuts Valid for Unbounded Duals

### 2.1 The Core Issue

In the KKT reformulation, $\lambda_i \geq 0$ has *no explicit finite upper bound*. The slack $s_i = e_i - (Ex)_i - (Dy)_i$ satisfies $0 \leq s_i \leq e_i$ (at $x=0$), so $s_i$ is bounded above. The distinction matters for several classes of cuts.

### 2.2 Balas Intersection Cuts: Valid Without Bounded Duals

The Balas intersection cut is valid *regardless of whether $\lambda_i$ is bounded above*. The derivation uses only $\lambda_i^* > 0$ (the current LP vertex value, which is always finite) and the tableau entries $\bar{a}_{r_\lambda,v}$. The step length $\alpha_v^{(1)} = \lambda_i^*/\bar{a}_{r_\lambda,v}$ is finite whenever $\bar{a}_{r_\lambda,v} > 0$, because $\lambda_i^*$ is finite even though $\lambda_i$ is unbounded above in domain. **Balas intersection cuts from complementarity disjunctions are fully valid when $\lambda_i$ is unbounded above.**

### 2.3 Strengthened Intersection Cuts: Require Bounded Duals

The *Balas-Jeroslow (1975) strengthened intersection cut* improves coefficients using the upper bound $\bar\lambda_i$ on $\lambda_i$. When a ray drives $\lambda_i$ down to zero, the strengthening factor is

$$
\rho_v \;=\; \frac{\bar\lambda_i}{\bar\lambda_i - \lambda_i^*} \;\in\; [1, \infty).
$$

As $\bar\lambda_i \to \infty$, $\rho_v \to 1$ and no strengthening is achieved. **Strengthening via Lift-and-Project (Balas et al. 1993) and Reduce-and-Split (Andersen et al. 2005) that uses bounds on $\lambda_i$ provides zero benefit when $\lambda_i$ is unbounded.**

One-sided strengthening using the *upper bound on $s_i$* remains available: since $s_i \leq \bar{s}_i$ is finite, the factor $\bar{s}_i / (\bar{s}_i - s_i^*)$ can tighten coefficients on directions driving $s_i$ to zero, at no additional cost.

### 2.4 GMI Cuts: Require Big-M or Integer Variables

Gomory mixed-integer cuts require either an auxiliary binary variable $z_i$ (via big-M: $s_i \leq M(1-z_i)$, $\lambda_i \leq M z_i$) or integrality. In the big-M-free branching approach used here, neither $s_i$ nor $\lambda_i$ is integer, so GMI cuts do not apply directly. If a big-M is used, cut quality degrades with a loose bound on $\lambda_i$.

### 2.5 Summary Table

| Cut type | Requires $\lambda_i$ bounded? | Notes |
|---|---|---|
| Balas (1971) intersection cut | **No** | Requires $s_i^*, \lambda_i^* > 0$, both basic |
| Balas-Jeroslow (1975) strengthened | **Yes** (for $\lambda_i$ side) | Factor $\to 1$ when $\bar\lambda_i = \infty$; no gain |
| Lift-and-Project (Balas et al. 1993) | **Yes** (for $\lambda_i$ side) | Tightening via bound reflection requires finite $\bar\lambda_i$ |
| Disjunctive programming cuts | **No** | Derivable from $\{s_i = 0\} \cup \{\lambda_i = 0\}$ directly |
| GMI cuts with big-M binary encoding | **Yes** | Quality degrades with loose $M_\lambda$ |
| GMI cuts without binary encoding | N/A | Framework does not apply |
| CG cuts from LP constraints | **No** | Standard LP cuts; do not exploit complementarity |
| SOS1-based cuts | **No** | Equivalent to intersection cut for two-variable SOS1 |
| One-sided strengthening via $\bar{s}_i$ | **No** | Strengthens $s_i$-side coefficients; always available |

---

## 3. Lifting Local Node Cuts to Global Cuts

### 3.1 Why Node Cuts Are Local

Intersection cuts generated at a B&B node where complementarity pair $(s_k, \lambda_k)$ has been branched are in general only valid for the subtree rooted at that node. In our solver, branching on pair $k$ sets the upper bound of either $s_k$ or $\lambda_k$ to zero. Since both variables already satisfy $s_k \geq 0$ and $\lambda_k \geq 0$, this is a **bound change** (not a new constraint row): the branched variable is fixed to zero (lower bound = upper bound = 0).

A fixed variable contributes no ray direction to the intersection cut for a different violated pair $(s_j, \lambda_j)$, because it has no room to move. So the branched variable is simply absent from the cut. However, the cut coefficients $1/t_v$ for all other non-basic variables are computed from the local LP basis, which reflects the fixing of $s_k$ (or $\lambda_k$) to zero. At a sibling subtree where the other branch holds ($\lambda_k = 0$ instead), the LP basis is different and the cut may not be valid.

### 3.2 The Lifting Idea

Since branching is a bound change, the local cut already uses global lower bounds for every variable except the fixed one (whose lower bound was already 0 globally). The cut for pair $(j)$ at a node where $s_k = 0$ reads:

$$
\sum_{v \neq s_k,\, t_v < \infty} \frac{1}{t_v}(x_v - \ell_v^{\text{global}}) \;\geq\; 1.
$$

To promote this to a globally valid cut, we **lift back in** the missing variable $s_k$. The lifted cut is:

$$
\frac{1}{t_{s_k}} s_k \;+\; \sum_{v \neq s_k,\, t_v < \infty} \frac{1}{t_v}(x_v - \ell_v^{\text{global}}) \;\geq\; 1,
$$

where $t_{s_k}$ is the step from $s_k = 0$ (its global lower bound) in the direction of increasing $s_k$ until the disjunction boundary for pair $(j)$ is first hit:

$$
t_{s_k} \;=\; \min\!\left(\frac{s_j^*}{\bar{a}_{r_j,\, s_k}},\; \frac{\lambda_j^*}{\bar{a}_{r_{\lambda_j},\, s_k}}\right),
$$

where $\bar{a}_{r_j, s_k}$ and $\bar{a}_{r_{\lambda_j}, s_k}$ are the entries in the rows of $s_j$ and $\lambda_j$ in the column of $s_k$ of the local LP tableau ($B^{-1}A$, evaluated at the local LP vertex). This is a single column lookup — no additional LP solve is required.

### 3.3 Validity Condition

At the current node: $s_k = 0$, so the lifted term contributes zero and the lifted cut reduces exactly to the local cut. At a sibling subtree where $s_k > 0$: the lifted term provides positive slack that compensates for the changed LP basis.

The lifted cut is globally valid provided $1/t_{s_k}$ is a **conservative** (not too large) lifting coefficient — i.e., $t_{s_k}$ from the local LP is a lower bound on the true step length in the global LP. Whether this holds depends on the LP structure. When it cannot be guaranteed, the exact lifting coefficient can be computed by solving:

$$
\gamma_{s_k} \;=\; \min\left\{\, \sum_{v \neq s_k} \frac{1}{t_v}(x_v - \ell_v) \;\bigg|\; x \in P_{\text{global}},\; s_k = \bar{s}_k,\; (s_j = 0 \text{ or } \lambda_j = 0) \right\},
$$

and setting the lifting coefficient to $(1 - \gamma_{s_k})/\bar{s}_k$, but this requires an LP solve per fixed variable.

### 3.4 Benefit and Scope

Node cuts derived from tight LPs deep in the tree can be substantially stronger than root cuts, because the local LP vertex is more tightly constrained. Lifting these cuts and adding them to the global pool allows all subtrees to benefit. The cost is one tableau column lookup per fixed complementarity variable ($O(m)$ where $m$ is the number of rows), making it cheap relative to the LP solve at each node.

The same idea applies symmetrically when $\lambda_k = 0$ is the branching decision: lift back in $\lambda_k$ using $t_{\lambda_k}$ from the local tableau.

### 3.5 Implementation: shifted-apex globalization

The implemented globalization (`bilevel_node_cut_globalization`, default on: it
pools only the variants of node cuts accepted by the node-cut selection) is the
rigorous form of §3.2 and settles the §3.3
validity worry without any conservativeness condition. Instead of lifting one variable back into the
local cut, a second cut is derived **from the same basis over the global
domain**: the cone apex is moved so that every nonbasic entity sits at a
globally valid bound, and the pair margins are adjusted by the induced
apex displacement,

$$
\tilde v = v + \textstyle\sum_j \Delta_j\, \tau_j,
$$

where $\Delta_j$ is the (signed) apex shift of nonbasic entity $j$ and
$\tau_j$ its tableau derivative against the pair row. Validity is the plain
corner-polyhedron argument on the global domain with the node's basis $B$ —
the steps are exact, not estimates, so no lifting-coefficient LP (§3.3) is
needed. The rules:

- **Branching fixings** ($s_k = 0$ or $\lambda_k = 0$) sit at their global
  lower bound: they regain their ray with zero apex shift — exactly §3.2,
  including the same single-column tableau lookup.
- **Propagation/redcost-tightened bounds** are re-anchored to the global
  bound on the status side (or the opposite side when only that one is
  finite), with the margin adjustment above. If neither global bound is
  finite the entity must not affect the pair (same rule as free nonbasics),
  else the global variant is abandoned.
- **Rows pinned by row-active branching** regain their logical's ray at the
  global row bound; **locally valid cut rows** in the LP have no global
  bound and fall under the must-not-affect rule.
- If either adjusted margin $\tilde v_s, \tilde v_\lambda$ is nonpositive,
  the shifted apex has left $\operatorname{int} Q$ and this basis yields no
  global cut (`margin-dead` in `BEERS_COMPL_GLOBAL_STATS`).
- The $\alpha$ tilt is re-anchored on globally valid bounds relative to the
  shifted margins; the $\beta$ tilt is skipped for the global variant.

The global variant shares all tableau work with the local cut (one extra
dense pass per pair), is kept only when it still cuts off the current LP
vertex, and goes to the global cut pool, where `separationRound` can select
it at any later node. The node-local cut itself is never delivered: the
global variant is the only sink for a node candidate. Note the pool cuts are
*optimality-valid*: they inherit the incumbent-driven tightenings already in
the global domain (redcost fixing, depth-0 promotions), the same validity
class as dual proofs — the `BEERS_COMPL_CUT_CHECK_SOL` harness therefore
reports a reference optimum already excluded by the global domain as
`excluded-by-domain` rather than `VIOLATED`.

**Pooling gates (benchmark sweep of the pooling modes).** On the interdiction family the
sweep split cleanly: 13 instances went from time-limit to sub-2s solves
(hp1, pb1, pet5, K5030 knapsack, interdiction*), while all losses sat in
the general* family — there the pooled cuts froze the best bound (1.2M
nodes with an immobile bound on general20-20-10-20-20-4): the cuts remove
exactly the both-positive vertices that most-violated-pair branching would
have resolved, so branching goes bound-neutral. The margin-death rate of
the apex shift discriminates the two regimes sharply (0% on every win,
>25% on every loss — deeply tightened node domains do not transfer). Two
gates encode this: a per-cut quality gate
(`kGlobalizeMinRelScore`, 0.5) and an adaptive per-phase regime decision
on the margin-death rate (`kGlobalizeMaxMarginDead`, 0.2). Crucially, the
cuts built during the 50-attempt probing window are **buffered, not
pooled** — a handful of weak global cuts reaching the pool before the
decision was enough to freeze the bound on knife-edge instances; on a
disable decision the buffer is discarded, on a healthy decision it is
flushed. With this, every general* loss returns to the parity of globalization
off or better
(general20-20-10-20-20-4: 1.4s vs 2.6s baseline; general30-30-10-20-20-1:
7.5s vs 12.3s) and every win is preserved.

---

## 4. Practical Implications

### 4.1 Available Cuts in the Unbounded Dual Setting

1. **Balas (1971) intersection cuts** (implemented): Primary tool. Valid, $O(n)$ per pair from the current LP basis, cuts off any complementarity-violating vertex. Fully available.

2. **One-sided strengthening via $\bar{s}_i$**: Since $s_i$ is bounded, the strengthening factor $\bar{s}_i/(\bar{s}_i - s_i^*)$ can tighten coefficients on $s_i$-driving directions. This is a free improvement over the basic Balas cut.

3. **General disjunctive programming cuts**: For each violated pair, one can solve a disjunctive LP to find the strongest cut from $\{s_i = 0\} \cup \{\lambda_i = 0\}$. More expensive but stronger. Valid without bounding $\lambda_i$.

### 4.2 Relative Strength

The gap between the basic and strengthened intersection cut is entirely in the $\lambda_i$ directions. Since $\lambda_i$ is unbounded, the unstrengthened Balas cut may require more B&B nodes to close the gap. Pairing intersection cuts with a good branching strategy (e.g., branching on the most-violated complementarity pair) compensates for this.

If problem-specific structure allows deriving finite bounds on $\lambda_i$ — e.g., from dual bounds when the lower-level primal is strictly feasible and bounded — those bounds can be used to strengthen cuts via the Balas-Jeroslow formula without modifying the reformulation.

---

## 5. Follow-up: Complementarity Presolve and Per-Node Propagation

### 5.1 Static Presolve (Current)

Before B&B, bound-propagation presolve can fix complementarity pairs whose zero-side is provable from:

- **Interval arithmetic (Phase 1):** If $\text{lb}(s_i) > 0$ over all feasible $(x,y)$, constraint $i$ is always slack, so $\lambda_i = 0$ always.
- **Stationarity (Phase 2):** From $-D^T\lambda + \lambda_{\text{lb}} - \lambda_{\text{ub}} = -d_l$, if all contributing constraint duals on one side are already fixed to zero, the bound dual must be positive, fixing the corresponding slack to zero.

Pre-fixed pairs should **not** be registered with HiGHS for complementarity branching (they are trivially satisfied and registration causes the LP relaxation to lose intersection-cut benefit from those pairs).

### 5.2 Per-Node Propagation

`VariableDomain::propagateComplementarity()` runs whenever the generic
propagation queues drain (so every `VariableDomain::propagate()` reaches a joint
fixpoint of row propagation and complementarity deductions), using the
domain's node-local bounds and incrementally maintained row activities as
certificates. Deduction classes (bitmask `bilevel_compl_propagation`, default 5):

1. **Column pairs** (bit 1, on): a side provably positive
   ($\text{lb} > \varepsilon$) fixes the partner's upper bound to zero; both
   sides provably positive prunes the node via the bound-crossing check.
2. **Row residual nonbinding** (bit 2, **off by default**): max activity
   below the row bound fixes the dual to zero.
3. **Row pin** (bit 4, on): a provably positive dual pins the row active,
   exactly like the primal-tight child of row-active branching.

All fixings go through `changeBound` on the domain-change stack, so they are
undone on backtrack and pushed to the node LP by `flushDomain`.

**Why the deductions carry scale-aware margins**: each deduction is sound in
exact arithmetic, but 1+2 together chain through the stationarity rows — an
exact $\lambda=0$ fixing feeds generic propagation, whose derived bounds
trigger the next fixing. The solver accepts *ε-complementary* solutions
(per-part test), and on badly scaled instances (dual bounds $\sim 10^5$) each
feastol-level gap is amplified by the row coefficients until every acceptable
optimum is excluded (observed with bare-feastol margins as "no incumbent in
100k+ nodes" on general20-20-10-20-20-4 with masks 3/7). With the scale-aware
trigger margins every pairwise combination (masks 3, 5, 6) is sound; mask 7
still churns on general20-20-10-20-20-4 and is not recommended. Mask 5 is the
default ([propagation_hardening.md](propagation_hardening.md), "Complementarity
propagation masks"). This tolerance-amplification interaction is the thing to
re-examine before enabling further deduction chaining.

---

## 6. Row-Based Complementarity Pairs and HiGHS Simplex Conventions

LL primal constraints enter the model as **row-based pairs**
$(r, \lambda_i)$, with no slack column: the residual of inequality row $r$
(distance of the activity $a_r^T x$ from its finite bound) must be
complementary to the dual column $\lambda_i$. The intersection-cut separator
(`ComplementarityCuts.cpp`) handles both pair forms. The "s side" of a
row pair is the row's **basic logical variable** instead of a structural
column; everything else in the derivation is unchanged.

### 6.1 HiGHS conventions

- Simplex system: $[A\;I]\,[x;\,s_{\text{log}}] = 0$ with logical
  $s_{\text{log}}(k) = -\text{activity}(k) \in [-U_k, -L_k]$
  (`HEkk::initialiseLpRowBound`, `collectAj`, `computePrimal`:
  $x_B = -B^{-1}N x_N$).
- `getBasicVariablesArray()` entries $\ge$ numCol denote the logical of row
  (entry − numCol); its position in the array is the basis row usable with
  `getReducedRow` / `getBasisInverseRow`.
- `HighsBasis::row_status` refers to the **activity**: `kLower` = activity at
  `row_lower_`.

For a basic variable at basis position $p$ and a nonbasic entity moved by
$\delta \ge 0$ into its feasible direction:

| ray | change of basic value at position $p$ |
|---|---|
| structural $j$ at lower ($x_j \mathrel{+}= \delta$) | $-\delta\,(B^{-1}A)_{p,j}$ |
| structural $j$ at upper ($x_j \mathrel{-}= \delta$) | $+\delta\,(B^{-1}A)_{p,j}$ |
| row $k$ at lower (activity $\mathrel{+}= \delta$)   | $+\delta\,(B^{-1})_{p,k}$ |
| row $k$ at upper (activity $\mathrel{-}= \delta$)   | $-\delta\,(B^{-1})_{p,k}$ |

A swap of the row-ray signs (`kLower` accepting $(B^{-1})_{p,k} > 0$ instead
of $< 0$) stays latent on a model whose rows are all equalities (equality rows
generate no rays) and turns live on the inequality rows of row pairs.

The residual of a $\le$ row ($\text{res} = U - a_r^Tx = U + s_{\text{log}}$)
changes like the basic logical itself; the residual of a $\ge$ row
($\text{res} = a_r^Tx - L = -s_{\text{log}} - L$) changes with opposite
sign, handled by negating the s-side tableau entries. Ranged and equality
rows (including rows pinned by row-active branching) are skipped.

### 6.2 Soundness rules in the separator

- Free nonbasics (`kZero`) can move both ways; no finite linear coefficient
  covers both rays, so a pair whose tableau touches such a variable is
  abandoned.
- A step below `kMinStep` would produce a huge coefficient; the cut is
  abandoned rather than dropping the term (dropping would claim the ray never
  exits $Q$ and cut off feasible points).
- Node cuts are derived over node-local bounds, so they are NOT delivered as
  rows: only the globally valid shifted-apex companion of an accepted node candidate reaches the cut
  pool. Root cuts are globally valid → cut pool directly.

### 6.3 Restart interaction

MIP restarts rebuild `presolvedModel` from the B&B LP, which stores only LP
structure and clears both pair vectors. The restart path restores both the
column pairs and the row pairs (`RestartAnnotations`,
`BranchAndBoundDataRestart.cpp`). Without the row pairs the restarted presolve
round sees none, drops protected LL rows as redundant, and silently loses
their complementarities (observed as a bogus better-than-optimal "Optimal" on
general20-20-10-20-20-4 with `--cut-mode both`). `BranchAndBound::cleanupSolve`
verifies the final original-space solution against the *original* model's
pairs, warning loudly on violation.

### 6.4 Tilt (bound) strengthening and future λ bounds

With a valid upper bound $\bar{s}$ on the s side, the disjunctive set
$Q = \{s > 0, \lambda > 0\}$ enlarges to the tilted set

$$
S_\alpha = \{\, s > 0,\; \lambda + \alpha(s - \bar{s}) > 0 \,\},
\qquad 0 < \alpha < \lambda^*/(\bar{s} - s^*),
$$

whose interior still avoids every feasible point: on the s-arm of the
complementarity "L" ($\lambda = 0$, $s \le \bar{s}$) the tilted constraint is
$\le 0$, and the λ-arm fails $s > 0$. Rays along which $s$ increases exit
later (deeper cut); rays decreasing $s$ exit sooner — $\alpha$ trades depth
between directions, so it is set to a fraction (0.5, `kTiltFraction`) of
its maximum. A finite $\bar\lambda$
symmetrically tilts the s-constraint. Bounds used: column upper bounds for
column pairs and the λ column, interval arithmetic on the row activity for
row-pair residuals. Node-local bounds are sound for local cuts; at the root
the LP bounds are global.

**Slater-type dual bounds (not in the solver).** Slater-type aggregate dual
bounds were measured as a source of finite $\bar\lambda$ and are not part of
the solver: on the curated set they were slower in both their apply and
their row modes ([measured_negatives.md](measured_negatives.md)). The
construction: the stored $d_l$ is normalized to the MAX convention, so for
any KKT point and any $\hat{y}$ primal-feasible for LL($x$) the
complementary-slackness identity gives
$\varphi(x) - d_l^\top\hat{y} = \sum_i \lambda_i\,\text{slack}_i(\hat{y}) +
\sum_j \mu_j(\text{bound slacks})$; the optimal per-dual bound
$\min (\varphi_{\max} - d_l^\top\hat{y})/\sigma_i$ is a linear-fractional
program, solved exactly via Charnes–Cooper (one small LP per dual), robustified
over $x$ by per-row worst cases over the HPR+dual relaxation. Findings:
(i) **interdiction structurally violates robust Slater** —
$y_j \le u_j(1-x_j)$ has zero width at $x_j = 1$, so a uniform margin is
impossible; per-dual LPs are infeasible for exactly those duals and they
remain unbounded, while the covered duals come out at the instance's natural
constant (~1e5). (ii) On non-interdiction families the bounds are new and
small (miblp: 25/50 duals in [0.7, 74]; bmilplib: 32/154 in [4, 403]).
(iii) Applied bounds are valid (all reference optima preserved) and help
search: gen-10-4 `none` mode 3670 → 2034 nodes, `node` mode 4085 → 1389.
(iv) The aggregate certificate row (row mode) was neutral-to-better on the
families first measured (bmilplib_110 −38 % nodes), and identical to the
apply mode on the curated set. (v) Structure-specific "exists" bounds for
interdiction duals are valid and cover close to 80/80 duals, but slow the
plain B&B 3–6× ([lambda_bound_tightening.md](lambda_bound_tightening.md)).
(vi) Applied bounds need relative headroom (1e-4 was used, a soundness margin,
not a tuning parameter): exactly-tight caps sit on stationarity-forced values
and trigger a fixed-positive-pair-member B&B bug (repro: gen-20-5 in apply
mode with a relative headroom of 1.0).

(iii) exposed a tilt design flaw: the **β (λ̄-side) tilt always sacrifices
the tilt-fraction of the s margin** ($\beta(\bar\lambda-\lambda^*) =
\text{tilt}\cdot s^*$ identically) while a far bound buys negligible slope
— with 1e5–4e7-scale dual bounds it exploded gen-10-4 to 200k+ nodes. The
λ̄-side tilt is therefore reduced, NOT disabled: `kTiltLambdaFraction`
is **0.5** (`ComplementarityCuts.cpp`), built with and without and the
better-scored variant kept, with a far-bound guard `kTiltFarBound`. The
s̄-side (α) tilt is best-of-two as well (see "Best-of-three tilt selection"
below). `BEERS_COMPL_ANALYTICS=1` prints, once, how many pair sides carry
finite bounds and the λ-bound magnitudes.

### 6.5 CLI control

The options `bilevel_compl_root_cuts` (default on) and
`bilevel_compl_node_cuts` (default off) select where the cuts are
separated; `--cut-mode none|root|node|both` (`-C`) is the shorthand for the
pair (`solver_options.md`, feature controls).  While pair branching
uses the face-canonical point (`bilevel_complementarity_branching_point`
`face`, or `auto` when it chose it on the root LP), the root separates no
intersection cuts and behaves as with `-C none`
(`BranchAndBoundData::rootComplementarityCuts`;
[branching_policies.md](branching_policies.md#7-branching-point-strategies),
issue #435).  The parameters
`bilevel_complementarity_cut_limit` and `bilevel_complementarity_cut_frequency`
stay HiGHS options.

Diagnostics: `BEERS_WRITE_SOL=<file>` dumps the KKT-space solution;
`BEERS_COMPL_CUT_CHECK_SOL=<file>` makes the separator evaluate every
generated cut at that reference point (presolve off) and report violations.

#### Measured effect of root cuts (161 instances x 3 arms)

Root cuts do improve the dual bound on LP-LP bilevel instances, but by
family.  Root dual bound moves under `--cut-mode both` (read from `Root relaxation:`
vs `Root cut separation:` in the logs; every cut in all 483 logs was a
complementarity cut, so no other separator is involved):

| family | n | bound moved |
|---|---|---|
| general30 | 26 | 25 |
| general20 | 19 | 18 |
| OR | 17 | 2 |
| interKP | 37 | 1 |
| 2AP05 / plusBCPIns / enigma | 31 | 0 |

48 of 124 move; median relative improvement 26%, max 3.6x.  `lotsize_0_100`
is the extreme case: 83 rounds / 230 cut rows take the root LP from
4,005,420 to 4,866,750 in 0.45 s -- 99.6% of the gap to the optimum
4,870,215 -- and the tree goes 227,683 nodes / timeout (`-C none`) ->
1,579 nodes / 3.2 s (`-C node`) -> **69 nodes / 1.0 s** (`-C root`).

On this set both arms cost wall time against `--cut-mode node`.  Two
costs of the root loop dominate.  `hasViolatedComplementarityPairs()`
(`BranchAndBoundDataPairs.cpp`) returns true only when the root takes
complementarity cuts (`rootComplementarityCuts`: the root cut lane on, cuts
on, no face branching point),
so only then does a violated pair keep the root separation loop open; on
LP-LP models the loop allows up to `2*sqrt(n)` rounds, n the number of
pairs and row pairs (`BranchAndBoundData::evaluateRootNode`), and the lane
raises the stall limit from 3 to 25 (`rootStallLimit` in
`BranchAndBoundData.cpp`).  The bound-stall exit
(`rootCutLaneTailedOff`: five consecutive rounds without LP objective
improvement) ends the loop earlier.  Median root rounds went 1 -> 17 in
this measurement.  And `--cut-mode both` seeds the node-cut cascade on families whose
bound does not move (plusBCPIns_8_7_9 node cuts 326 -> 2,883 at flat tree).

Two attribution traps recorded so they are not repeated:

* plusBCPIns appears to gain ~2x from root cuts, but a `-C none` arm shows
  `root ~= none` there -- the gain is **node-cut removal**, not root cuts.
  Only general20/general30/lotsize beat `none` on both nodes and time.
* The add-time efficacy floor does not apply at the root: the scoring,
  floor and parallelism selection block is guarded by `if (!atRoot ...)`,
  and root candidates go straight to `cutpool.addCut` under a fixed cap of
  100.  Root-cut pool survival is 9.5%.

The solver's default `root` (root cuts on, node cuts off) rests on later
measurements with the first-LP heuristics and the bound-stall exit of the
root loop ([measured_negatives.md](measured_negatives.md#node-complementarity-cuts-their-globalization-and-root-bound-product-cuts)).

On this set, general20 + general30 + lotsize is exactly the set where the
`[cutuse]` detector already latches node cuts off as bound-neutral churn,
so root cuts are the natural *replacement* there rather than an addition
(`-C root` is 0.758x on general30, 0.912x on general20, 0.31x on lotsize).
A gate that enables root cuts when the first two root rounds actually move
`lower_bound`, and disables node cuts when they do, is the shape that would
capture this without paying interKP's 1.23x or OR's 1.26x -- OR loses
115% more nodes when node cuts are removed, so the two halves of such a
gate must fire independently.  Not built or measured.

The root-only half of that shape is measured: taking back the root loop's
cuts when the loop leaves the root bound unmoved (the cuts on a dual
degenerate root LP, which move the vertex but not the objective) gains on
the small instances where those cuts only make node LPs dearer, and loses
where the same cuts pay later in the tree, through cheaper node LPs, a
smaller tree or a smaller model at a pair restart's rebuild.  Nothing at the root tells the two
apart; see `measured_negatives.md`, "Root complementarity cuts taken back
when the root loop leaves the bound unmoved".

---

## References

- E. Balas (1971). *Intersection cuts — a new type of cutting planes for integer programming.* Operations Research 19(1), 19–39.
- E. Balas and R.G. Jeroslow (1975). *Strengthening cuts for mixed integer programs.* European Journal of Operational Research 4(4), 224–234.
- E. Balas, S. Ceria, G. Cornuéjols (1993). *A lift-and-project cutting plane algorithm for mixed 0-1 programs.* Mathematical Programming 58, 295–324.
- W.J. Cook, R. Kannan, A. Schrijver (1990). *Chvátal closures for mixed integer programming problems.* Mathematical Programming 47, 155–174.
- R.E. Gomory (1960). *An algorithm for the mixed integer problem.* RM-2597, The RAND Corporation.
- K. Andersen, G. Cornuéjols, Y. Li (2005). *Reduce-and-split cuts: improving the performance of mixed-integer Gomory cuts.* Management Science 51(11), 1720–1732.

---

# Notes on the separator code

Code keeps the contracts; these notes keep the why.  The separator is
`beers/bnb/ComplementarityCuts.cpp`.

## Shifted-apex certificate: the three wrong-optimum incidents

The rule is stated in the file header of `ComplementarityCuts.cpp` and
applied in `buildCutForPair` (its `rayStep`).

The margin-scaled eps_s/eps_l floors alone are NOT a valid certificate for
dropping a ray or treating a side as non-binding, for ANY entity of ANY build
(globally pooled or interior-node local).  Proven three times:

- general20-30-10-20-20-4: a node-fixed entity "regained its ray" under the
  shifted apex with a rate below eps; its global range is unbounded and the
  reference optimum's displacement made the dropped contribution real (fixed
  first, for node-narrowed "widened" entities only).
- general20-20-10-20-20-4 (LP-LP, bound-pair encoding): a <= model row whose
  LOCAL bounds equal its GLOBAL bounds [-inf, 0] -- not widened by the node at
  all -- was nonbasic at its bound with s-rate 1.56e-7, below eps_s = 2.68e-7.
  The drop got no certificate (a gate that ran only for widened entities);
  the reference optimum sits at row activity -2.0e7, so the dropped ray
  carried 3.18 of the 2.68 margin and the pooled "global" cut cut off the
  true optimum.
- general20-20-10-20-20-4 again, this time the INTERIOR-NODE local build (`-X`,
  with a lambda-side complementarity FBBT on that the solver does not have, so
  the configuration cannot be repeated as written): the same <= row, node bounds [-inf, 0], nonbasic
  at 0 with s-rate 1.5625e-7 against eps_s = 2.807e-7 (above the 1e-9 noise
  floor).  Its ray was dropped by a local rule that exempted interior-node
  builds, while the
  reference optimum sits at row activity -2.036e7, i.e. 2.036e7 along exactly
  that ray, losing 3.18 of a 2.81 margin.  The resulting node-local cut cut
  the optimum out of a node that still contained it (caught by the
  nodeContains check); the solve then claimed Optimal -197.361653272 against
  the true -201.513513514.

`-X` in that setup switched the static strong-duality block (the default of
the measured code; its present form is the default root SD block) off for
the lazy SD separator, which the solver does not have; the flag itself is
rejected.

Hence rayStep's `range` is required for EVERY rayed entity of EVERY build.
Interior-node builds are NOT exempt: inside their own subtree they must
hold at every complementarity-feasible point of the node, and "the node geometry bounds the excursion" is false as
soon as the entity's node-local range is large or infinite -- which finite
lambda upper bounds (3e7 here) and free <= rows both produce routinely.  The
range is read off the LP the build is derived on: the global bounds at the
root, the node's bounds at an interior node.

The diagnostic counter cdiag.g_eps_rescued counts rays whose rate is below
the margin-scaled floor but which the range-aware rule binds -- the exact
regime of the fixed bug.

## Best-of-three tilt selection

The selection is in `ComplementarityCuts::buildCutCandidates` (constant notes
at `kTiltLambdaFraction`).  The beta (lambda-bound) tilt is applied "best of
both" -- built with and without, better score wins -- because sacrificing s
margin for slope is not always a win.  The alpha (s-bound) tilt sacrifices
the same fraction of the LAMBDA margin: v_l = lambda* - alpha (s_ub - s*).
When the apex is shallow in lambda (a tight derived lambda bound, or simply a
near-complementary vertex) that fraction is most of the depth the cut had.
The separator therefore builds the untilted variant as well and keeps the
best of the three, i.e. makes the enlargement of S a per-cut choice instead
of a per-run one.

Applied blindly, the alpha tilt spends lambda margin which the derived lambda
upper bounds have already made scarce; the resulting cuts then die at
globalization.  Best-of-three against the blind alpha tilt, measured against
the baseline without derived lambda bounds, where all of these solved:

    K5050W05.KNP        TL 4710.40 -> OPTIMAL
    interKP-200-100-4-1 TL  915.16 -> OPTIMAL
    weish10/11, OR30x100: dual improves but they still time out.

Primal bounds unchanged everywhere, and the instances that GAIN from the
lambda bounds (interKP-400-100-4-3, interKP-500-100-1-2) keep bit-identical
dual bounds -- this only ever keeps the better of two candidate cuts, so it
cannot lose ground.

## Node-cut candidate multiplier stays at 1

The constant is `kCandidateMult` in `ComplementarityCuts.cpp`.

A/B experiments (general20-20-10-20-20-4, general20-20-20-20-8) showed that
expanding the candidate set (a candidate multiplier above 1) and picking by
efficacy score explodes the tree -- node cuts must target the most-violated
pairs, the same disjunctions branching resolves; geometrically deeper cuts
elsewhere leave those pairs open.  The scoring then only orders the set and
feeds the parallelism/dynamism filters.
The parallelism filter (`kMaxParallelism` = 0.9 in `ComplementarityCuts.cpp`,
`selectNodeCuts`) takes a node round's candidates by decreasing score and
drops a candidate whose cosine with a cut already accepted in that round
exceeds 0.9 (|a·b| > 0.9 ‖a‖ ‖b‖ over the node cuts' coefficients); a
dropped candidate does not count against the round's cut limit, and its
globally valid variant is not pooled.

## Pooling gate: the family split

The gate is `kGlobalizeMinRelScore` in `ComplementarityCuts.cpp`.

A large apex shift (deeply tightened node domain, e.g. the general*
interdiction family) leaves a weak far-shifted cut whose tree-wide
re-separation replaces bound-improving branching with bound-neutral churn; a
near-zero shift (hp1/K5030/interdiction* families) leaves the global cut as
strong as the local one and pooling it is transformative.  The
relative-score gate (`kGlobalizeMinRelScore`, 0.5) pools only global variants
whose efficacy score at the deriving vertex is at least that fraction of the
local cut's.

## Probing-window sizing and buffering

The window is `kGlobalizeMinAttempts` in `ComplementarityCuts.cpp`; the
regime state is `CutGlobalizeState` (`beers/bnb/CutGlobalizeState.h`) and the
buffer is in `ComplementarityCuts.h`.

The margin-death regime decision separates cleanly: wins run 0-8%
margin-dead, losses >25%.  Cuts built during the probing window are
buffered, not pooled: a handful of weak global cuts reaching the pool before
the decision froze the bound on knife-edge instances
(general20-20-10/20-20-20-20-20-4), so a longer window costs nothing but
decision latency -- and 25 was short enough for general30-20-10-20-20-9's
early clean streak to slip through a decision its 48% overall death rate
contradicts.  Hence kGlobalizeMinAttempts = 50 (scaled by worker count).

The decision aggregates attempt/margin-dead counters across workers in
BranchAndBoundData (`cut_globalize_`): a per-separator sample fragments across parallel workers
and diverges from serial, wrongly re-enabling the general* pathology.  The
cut buffer stays per-worker.

## Anchor-side choice minimizes the apex shift

The choice is made where `ComplementarityCuts.cpp` sets up the global cone's
anchor bounds (the anchor-side note at the constants); it is always on.
When a nonbasic entity has finite global bounds on BOTH sides, either bound
is an equally valid anchor for the shifted-apex cone (the ray simply points
the other way), so the side choice is free.  Copying the LOCAL basis status
instead is pathological for a column the node fixed at its lower bound while
the global domain carries a finite upper bound M: status kUpper (fixed
columns are nonbasic at "upper" = the local fixing) then anchors the apex at
M, displacing it by M.  Choosing the side that MINIMIZES |value - bound|
keeps the apex where the LP already is.

Measured, -r lp-lp -V -j 1, against the same build anchoring by the local
basis status:

    weish10.dat-100      TL dual 2052.01 -> OPTIMAL 2079.29
    weish11.dat-100      TL dual 2497.31 -> TL 2597.85  (+100)
    K5050W05.KNP, interKP-200-100-4-1, interKP-400-100-4-3,
    interKP-500-100-1-2  Optimal both ways, dual bounds identical

Primal bounds unchanged throughout.  On weish10 the shifted-apex
margin-death rate falls 63.5% -> 7.2% (avg|dv_l| 10.41 -> 0.231), which also
keeps the globalize kill switch below its threshold so it never latches.

This is why the derived lambda upper bounds can look as if they weakened the
cuts: they do not.  They merely supply the finite M that an anchor rule
copying the local status grabs.  With lambda_ub = +inf there was no finite upper bound to
anchor at, so the pathology could not occur.

## Nonbasic pair sides: the unit-tableau-row path

`ViolatedPair::s_unit_row` / `l_unit_row` in `ComplementarityCuts.cpp`.  With
a slack column per pair a nonbasic violated s side cannot occur (a violated
slack, ub = +inf, is always basic).  Bound pairs make "y nonbasic at its
OTHER bound, pair violated" routine, so the separator synthesizes the
nonbasic side's tableau row as a unit vector instead of requiring a basic s
member.  Without that path the cuts on these pairs are lost: measured on cclw
interdiction as a 25x node blowup.

## Unit-row sign convention

The row is set in `ComplementarityCuts::buildCutCandidates`.

The synthetic tableau row for a nonbasic pair member must be -e_col, not
+e_col: the machinery's convention is "a basic entity's value moves as
-tableau * t along ray t", while the nonbasic member's own value moves as +t
along its own ray.  Using +1 inverts the member's own ray direction and
produced invalid cuts: interdiction50-1 claimed Optimal 509.167 against the
zero-gap-verified 507.5745.

## Bound-product cuts follow the globalization regime

`ComplementarityCuts::emitBoundProductCuts`.

The BPC sweep showed the same family split as shifted-apex globalization:
2-3x wins where local cones transfer, general*-family churn (2 fresh TLs)
where they don't.  So BPC pooling routes through the same phase-aware sink
(buffer while probing, pool when healthy, drop when disabled); with
globalization disabled entirely there is no regime signal and the cut is
pooled directly.

## Tiny-coefficient drop compensation: measurements

The nonzero collection of `ComplementarityCuts::buildCutForPair` calls the
shared helper `safeDropTinyCoefficientsOverBox` (`beers/bnb/CutSafety.cpp`).
The cut is assembled in the a'x >= rhs form, so dropping a term a_j*x_j is
sound only after weakening the rhs by that term's MAXIMUM over a box valid
wherever the cut applies (a <= cut subtracts the MINIMUM instead).  Without the
compensation the drop is unsound: the post-normalization dynamism guard
bounds only the RETAINED coefficient band, never (dropped coefficient x
reachable value), and on these instances a row activity of ~2e7 turns a
1e-10 coefficient into ~1e-3 -- three orders above feastol.

But the compensation is a WEAKENING, so it is only paid when provably
immaterial (shift <= feastol); otherwise the coefficient is KEPT, which is
both sound and exact.  Trading a 1e-10 coefficient for a 3.2e-4 rhs shift
(300x feastol, what an unconditional compensation does) is a bad deal;
capping the shift at feastol makes the drop free.  Measured on
general20-20-10-20-20-4 (seed 0, default settings), unconditional against
capped: 19158 -> 19152 compensations, largest shift 3.19e-4 -> 5.93e-7, i.e.
538x tighter for six extra retained coefficients out of 28047.

Deliberately NOT "always keep": a retained 1e-10 coefficient survives
normalization as ~1e-10 and then fails the dynamism screen, which discards
the WHOLE cut.  On interdiction45-1 always-keep rejected 87649 of 87649 cuts
that retained a tiny coefficient (total dynamism rejects 10680 -> 88163) and
cut counts fell 67-77% corpus-wide.  Losing the inequality is a far worse
trade than losing the 1e-10 term.

## Root-vs-node predicate

Separators decide root against node by the explicit root-eval window
(`root_eval_active_`, set around `evaluateRootNode` in `BranchAndBound.cpp`),
NOT by num_nodes == 0: num_nodes is only flushed after a plunge completes, so
it reads 0 for every node of the FIRST plunge.  Calls keyed on num_nodes
take the root branch there, and the root branch POOLS the winning
locally-derived cone (rays anchored on the node-local domain, including the
pair branching pins of the plunge) into the global cut pool -- an invalid
globalization whenever local != global, a wrong-Optimal trap.  A separator
whose node sink uses a node-local box must keep the root/node split exact
for the same reason: with the num_nodes predicate, first-plunge nodes take
the ROOT sink, and a node-local box there pools a cut that is invalid
outside the plunge.
