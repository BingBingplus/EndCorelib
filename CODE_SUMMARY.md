# EndCorelib — structure of the code

> Paper: B. Zhang and C. Yap, *End Cover for Initial Value Problem: Complete
> Validated Algorithm with Complexity Analysis* (arXiv:2502.00503 /
> arXiv:2602.00162).  This document walks through the headers in dependency
> order and gives, for every struct and function, what it does and which part
> of the paper it implements.

**The problem.**  Given an autonomous ODE `x' = f(x)`, an initial box `B0`, a
horizon `H` and an error bound `ε > 0`, compute a finite set of boxes `C` with

```
End(B0,H)  ⊆  ⋃ C  ⊆  End(B0,H) + [-ε,ε]^n
```

where `End(B0,H) = { x(H) : x(0) ∈ B0 }`.  `C` is an **ε-cover** of the
reachable set.

---

## 📁 Layout

```
EndCorelib/
├── src/
│   ├── core/                  # the validated arithmetic, no outside library
│   │   ├── interval.h         # intervals with outward rounding, IVec, IMat
│   │   ├── expr.h             # the right-hand side f, parsed into a tape
│   │   ├── taylor.h           # the Taylor coefficients f^[i] (and their Jacobians)
│   │   └── lohner.h           # Lohner's method on a doubleton; the logNorm bound
│   │
│   ├── stepAB.h               # Engine: StepA, admissibility, full enclosures,
│   │                          #   the tightening of StepB (Lemma 2.1), h_euler
│   ├── types.h                # the Scaffold / MiniScaffold structs, Init
│   ├── progress.h             # the progress reports selected by `debug`
│   ├── symparse.h             # right-hand-side string pre-processing (optional SymEngine)
│   │
│   ├── extend.h               # S.Extend(H, ε₀) — append one stage; StepB along a stage
│   ├── refine.h               # S.Refine(ε₀) — Bisect / EulerTube / Split /
│   │                          #   StageFreeze / NeedSplit / CanTerminate
│   ├── endcover.h             # EndCover — the queue of scaffolds
│   ├── boundary.h             # the Boundary mode; 2-D convex hull for the plots
│   │
│   ├── EndCorelib.cpp         # command line, output levels, output files
│   │
│   ├── examples/              # the problems of Table 1 as .mk files
│   ├── repro/                 # the tables and figures of the paper; the checks
│   ├── tools/                 # EndCoretraj, EndCoreaudit, plotting scripts
│   └── doc/                   # the scripts behind the user guide
│
├── bin/                       # prebuilt Windows executables
├── doc/                       # userguide.tex / .pdf and the outputs it shows
├── repro/                     # table2_paper.txt, competitors/README.md
├── Makefile, CMakeLists.txt, config.mk.example
└── README.md, CODE_SUMMARY.md, CHANGES.md
```

`EndCorelib` and `EndCoretraj` need only a C++17 compiler (SymEngine is
optional).  CAPD is used by two separate programs only: `EndCoreaudit`, the
box-by-box check of `make audit`, and `capdref`, the reference integrator of
`repro/competitors/`.

---

## 📚 File by file

### ⭐ Layer 1: the validated arithmetic (`src/core/`, namespace `ec`)

## 📄 **core/interval.h** — intervals with outward rounding

An `Interval{lo, hi}` encloses a real number.  Every operation computes its
bounds in round-to-nearest and moves the lower bound one unit in the last
place down and the upper bound one unit up (`nextDown`, `nextUp`); IEEE 754
`+ − × ÷ √` are correctly rounded, so the moved bounds enclose the exact
result.  Nothing depends on the rounding mode of the processor.

| function | what |
|---|---|
| `nextUp`, `nextDown` | the neighbouring double (subnormals are stepped over) |
| `+ − × ÷`, `mulD`, `divD`, `sqr`, `powi`, `sqrt` | interval arithmetic |
| `exp`, `log`, `sin`, `cos` | Taylor series with a bound on the remainder, after an argument reduction done in interval arithmetic, so the enclosures do not depend on the C library |
| `piI`, `ln2I` | enclosures of π and ln 2 |
| `timeDiff(t1, t0)` | an enclosure of the exact difference `t1 − t0` (error-free TwoSum); every step length and every dense-output time goes through it |
| `hull`, `intersect`, `subset`, `subsetInterior`, `width`, `mid`, `mag`, `mig` | the usual set operations |
| `IVec`, `IMat` | interval vectors and matrices (`std::vector<Interval>`, row-major matrix) with their products |
| `wmax(B)` | `wmax(B) = max_i w(B)_i` (Subsection 2.1) |
| `midVec`, `ballRadius`, `radiusAbout(B, p)` | midpoint; upper bound on `max_{x∈B} ‖x − p‖₂` |

## 📄 **core/expr.h** — the vector field

`VectorField(vars, funs)` parses `f_1 … f_n` with a recursive-descent parser
into one **tape**: a list of nodes in evaluation order (`CONST VAR ADD SUB NEG
MUL DIV ADDC MULC SQR SQRT EXP LOG SIN COS`).  Equal subexpressions share one
node, subexpressions without variables are evaluated once in interval
arithmetic, and nodes that no `f_i` uses are pruned.  `x^p` with an integer
`p` is a product (binary powering), other powers are `exp(p log x)`.  A
decimal constant such as `0.056` is enclosed by the two doubles next to it,
so the cover is rigorous for the exact decimal value.  Functions: `sin cos
tan exp log` (or `ln`) `sqrt sqr`, and the constant `pi`.

## 📄 **core/taylor.h** — the Taylor coefficients `f^[i]`

`TaylorSeries(f)`; `compute(x0, K, withDer)` runs series arithmetic on the
tape: with `x_[0] = x0` and `x_[i+1] = (f(x))_[i] / (i+1)` it produces the
normalised Taylor coefficients `x_[i] = f^[i](x0)` (Subsection 2.2), `x0` a
point or a box.  With `withDer` every coefficient also carries its `n`
partial derivatives with respect to `x0` (first-order forward mode), i.e.
the Jacobians `J_{f^[i]}(x0)` that Lohner's method needs.
`coef(v, i)`, `dcoef(v, i, j)` read the results; `evalField(x, fx, J)` gives
`f(x)` and, optionally, `J_f(x)`.

## 📄 **core/lohner.h** — Lohner's method and the logNorm bound

| item | what |
|---|---|
| `logNormBound(A)` | an upper bound on `μ₂(A)` for every matrix in the interval matrix `A`, i.e. on the largest eigenvalue of `(A + Aᵀ)/2` (Subsection 2.4).  `n ≤ 2`: closed form in interval arithmetic.  `n ≥ 3`: the symmetric midpoint is diagonalised (Jacobi), the interval matrix is transformed with that basis (inverse enclosed rigorously), and Gershgorin's theorem bounds the eigenvalues |
| `normBound(v)` | upper bound on `‖v‖₂` |
| `struct Doubleton` | the set `X = x + C r0 + B r` (`x` a point, `C` a point matrix, `r0 = E0 − m(E0)`, `B` near-orthogonal with `Binv` enclosing `B⁻¹`, `r` an interval vector), its time `t`, and its box hull `hull`.  `init(E0)` |
| `struct StepData` | what dense output needs from one step |
| `struct LohnerParams` | the order `k` (20), the step tolerance (`1e-21`), the reorganisation factor (20) |
| `Lohner::step(D, tMax, sd)` | one step of Lohner's method, to at most `tMax` |
| `Lohner::denseAt(sd, t)` | the enclosure at a time `t` inside the last step, from the same expansion |
| `Lohner::enclose(xx, h, K, F, rem)` | a full enclosure of a step: `F` with `Σ_{i<K} [0,h]^i f^[i](xx) + [0,h]^K f^[K](F) ⊆ F` (the admissibility test (2.2)), found by iteration from a predicted remainder |
| `Lohner::boxSeries()` | the Taylor series object for boxes, used by `Engine::fullEnclosure` |

One step: the Taylor polynomial of order `k` is expanded around a point `xc`
of the hull, `φ(h, z) = T(xc) + J (z − xc) + Rem`, `J` the Jacobian of the
polynomial over the hull, and

```
X' = [T(xc) + Rem + J(x − xc)] + (J C) r0 + (J B) r .
```

The interval parts of the bracket and of `J C` go into `r`; the new `B` is
the Q of a QR decomposition of `J B` (columns ordered by size, Gram–Schmidt in
interval arithmetic, so `Bᵀ` encloses `B⁻¹`).  When `r` has grown 20 times
wider than `r0`, `B r` is folded into `C r0`.  The step size is the one of
the classical step control: the last term of the expansion, of the solution
and of its Jacobian, stays below the tolerance.

---

### ⭐ Layer 2: the one-step algorithms of the paper

## 📄 **stepAB.h** — `class Engine` and `hEuler`

`Engine(f, k)` holds the vector field, the order `k` (the command-line
`order`, 20 in the paper), one `ec::Lohner` and two `ec::TaylorSeries`.

| member | paper | what |
|---|---|---|
| `stepA(E0, H, δ, Fwide)` | Subsection 4.1, Lemma 4.1 | the while-loop of StepA: `F₁ ← Σ_{i<k} [0,H]^i f^[i](E0) + Box(δ)`, `M ← (‖f^[k](F₁)_j‖)_j`, `h ← min{H, min_j (δ/M_j)^{1/k}}`, `H ← H/2`, and the final `F₁ ← Σ_{i<k} [0,h]^i f^[i](E0) + [0,h]^k f^[k](F₁)`; `D_i = f^[i](E0)` is computed once and the sums use Horner's rule.  Returns `(h, F₁)`; `Fwide` receives `F₁` before the last line |
| `admissible(E0, h, F₁, F)` | eq. (2.2) | is `(E0, h, F₁)` admissible?  `F` receives the contracted enclosure |
| `fullEnclosure(E, h, F)` | eq. (2.2) | an admissible full enclosure of the step `(E, h)` |
| `tighten(E0, h, F₁, μ, E1)` | Subsection 4.2, Lemma 2.1 | `E1 ∩ Box(B)`, `Box(B) = Box_{q0}(r0) + h^k f^[k](F₁)`, `q0 = Σ_{i<k} h^i f^[i](m(E0))`, `r0 = max_{x∈E0}‖x − m(E0)‖₂ e^{μh}` |
| `logNorm(B)` | Subsection 2.4 | upper bound on `μ₂(J_f(B))` |
| `normF2(B)` | Lemma 2.2 | upper bound on `‖f^[2](B)‖ = ‖J_f(B) f(B)‖/2` |
| `field(B)`, `jacobian(B)` | | `f(B)`, `J_f(B)` |
| `lohner()` | Subsection 4.2 | the `ec::Lohner` used as StepB |

`hEuler(H, M, μ, δ)` is the tube threshold `h_euler` of equation (2.6)
(Lemma 2.2), with the three cases `μ > 0`, `μ = 0`, `μ < 0`.

## 📄 **types.h** — the scaffold

| item | paper | what |
|---|---|---|
| `halveLongestSide(B, lower, upper)` | Subsection 5.3 | the two halves of `B` along a longest side; `false` when no side can be halved in double precision |
| `ballBox(q, r)` | | the box `q ± r` |
| `boxString(B)` | | `{[a, b],[c, d],...}` |
| `struct MiniScaffold` | Subsection 5.1, [G1]–[G5] | `G[i] = ((ℓ_i, E^i, F^i), μ^i, (δ_i, h^i_euler))`: `ell`, `E` (`2^ℓ+1` boxes), `F`, `mu` (entries `1..2^ℓ`), `delta`, `hEuler`, and `tubed` |
| `struct Scaffold` | Subsection 3.2 | `S = (t, E, F, G)` indexed `0..m` as in the paper; `m()`, `T()`.  `D[i]` is the Lohner set at `t_i`, from which StepB continues; `stale` says that `E[0]` changed since the stages were computed |
| `Init(B)` | Subsection 3.3 | the 0-stage scaffold with `S.E[0] = B` |
| `struct CoverResult` | | `E0` (the initial sub-boxes), `C` (the cover), `hull` (`B1 = Box(C)`) |

## 📄 **progress.h** — progress reports

`debug = 1`: one line per scaffold taken from the queue (number, depth of
its initial box, `wmax(B)`, `wmax(E_m)`, queue length, share of `B0`
covered, outcome).  `debug = 2`: also one line per phase of Refine and a
summary of the work at the end.  `debug = 3`: also one line per stage
appended by Extend.  All reports go to standard error, each line starting
with the wall-clock time.

## 📄 **symparse.h** — right-hand-side pre-processing

`expand_expression(s)`: constants in scientific notation become quotients
(`2e-1 → (2/10^1)`); without SymEngine, white space is removed and implicit
products are made explicit (`2x → 2*x`, `(x+1)(y-1) → (x+1)*(y-1)`); with
SymEngine (`-DHAVE_SYMENGINE`) every `f_i` is multiplied out into monomials.

---

### ⭐ Layer 3: the two scaffold methods

## 📄 **extend.h** — `S.Extend(H, ε₀)` (Section 4)

```
(h, F_{m+1})  ← StepA(S.E[m], H − S.T, ε₀)
E_{m+1}       ← StepB(S.E[m], h, F_{m+1})  ∩ F_{m+1},  tightened by Lemma 2.1
G_{m+1}       ← ((0, (S.E[m], E_{m+1}), (F_{m+1})), μ, (ε₀, h_euler))
```

StepB is Lohner's method.  It continues from the Lohner set `S.D[m]` stored
at `t_m` (not from the box `S.E[m]`), so the propagation from `E_0` to `t_m`
is one chain of Lohner steps; the new set is stored as `S.D[m+1]`.  The stage
ends at `min(T + h, H)`; when rounding makes the stage a little longer than
`h`, its full enclosure is certified again for the exact length.

| item | what |
|---|---|
| `stepB(eng, D, tEnd, pts, at)` | Lohner steps from `D` to `tEnd`, with the enclosures at the times `pts` by dense output |
| `Extend(eng, S, H, ε₀, debug)` | the subroutine above |
| `failedAt(...)` | the message of a failure: what failed and at which time |
| `Stats`, `stats()` | work counters (Lohner steps, stage walks, phases, splits, bisections, EulerTube calls), printed at `debug ≥ 2` |

## 📄 **refine.h** — `S.Refine(ε₀)` (Section 5, **the main algorithm**)

```
Qout ← {};  FreezeFlag[i] ← False for all i
While (S is not ε₀-small)
  A.  For i = 1..m
        If not FreezeFlag[i]
          If (the mini-step size < S.G[i].h_euler)
                S.EulerTube(i);  FreezeFlag[i] ← StageFreeze(i)
          Else  S.Bisect(i)
  B.  If NeedSplit()      Qout.push(S.Split())
  C.  If CanTerminate()
        For i = 1..m:  δ_i ← 2δ_i;  S.EulerTube(i)
        Return Qout
Return Qout
```

| item | paper | what |
|---|---|---|
| `ELL_MAX = 3` | | the largest level of a stage; a stage that would be bisected beyond it is frozen |
| `muMaxOf(S)` | [G4] | `μ_max`, the largest `μ^i[j]` |
| `StageFreeze(S, i, ε₀)` | (5.4) | `e^{μ⁺_max T} δ_i m < ε₀/8` |
| `NeedSplit(S, ε₀, n)` | (5.5) | `e^{μ_max T} wmax(E_0) > ε₀/(2√n)` |
| `CanTerminate(flags, needSplit)` | (5.6) | all stages frozen and no split needed |
| `walkStage(...)` | Subsection 5.1 | stage `i` computed again from the Lohner set at `t_{i−1}`: Lohner steps with dense output at the mini-step ends; the old boxes at the same times are intersected in; a refined stage gets a new full enclosure (2.2), `μ` and the tightening of Lemma 2.1 for every mini-step |
| `EulerTube(eng, S, i)` | Subsection 5.2, Theorem 5.1 | on every mini-step, `(a)` the end-enclosure `Ball_{q_j}(r0 e^{μ j h1} + γ_j)`, `γ_j = M h1² Σ_{l<j} e^{μ l h1}`, and `(b)` the full enclosure `Box(Ball_{q_{j−1}}(r′), Ball_{q_j}(r′))`, `r′ = δ + max(r0 e^{μ(j−1)h1}, r0 e^{μ j h1})`, along the Euler polygon from the midpoint of `E^i[0]`; when `q_j` leaves `E^i[j]` (condition (2.7)) the tube restarts from the midpoint of `E^i[j]`.  Then `δ_i` is halved and `h^i_euler` updated ([G5]) |
| `Split(S)` | Subsection 5.3 | halves `S.E[0]` along a longest side; `S` keeps one half, a clone of `S` gets the other and is returned |
| `Refine(eng, S, ε₀, method, debug, Qout)` | Section 5 | the loop above; `method` 1 switches EulerTube off, `method` 2 leaves only Split.  The scaffolds split off are appended to `Qout` as they are made.  When `CanTerminate()` holds but `S` is still not `ε₀`-small, `S.E[0]` is split once more.  A scaffold whose `E[0]` was split is computed again from the new `E[0]` before Refine returns |
| `endcover::PrecisionLimit` | | raised when a box has to be halved and none of its sides can be halved in double precision |

**Propagation.**  Stage `i` starts from `E_{i−1}`, so after a split every
stage is computed again in the order `1..m` from the new `E_0`; otherwise
only the stages that Part A refines.  Each walk continues the Lohner set
stored at `t_{i−1}`.

---

### ⭐ Layer 4: the covering algorithm

## 📄 **endcover.h** — `EndCover_f(B0, H, ε₀) → C` (Subsection 3.3)

```
C ← {};  Q0 ← {Init(B0)}
While Q0 ≠ {}
    S ← Q0.pop();  Q0.push(S.Refine(ε₀))
    While S.T < H:  S.Extend(H, ε₀);  Q0.push(S.Refine(ε₀))
    C.push(S.E[m])
Return C
```

`EndCover(eng, B0, H, ε₀, method, debug)` returns `{cover, initBoxes}`; the
queue is worked depth first.  When a stage cannot be added or computed again
(StepA or StepB fails), the scaffolds that Refine had split off go into the
queue, the initial box of the scaffold is halved, and both halves start
again as new scaffolds; when it cannot be halved, `PrecisionLimit` stops
the run.  `shareOf` gives the share of `B0` covered so far for the progress
report.

## 📄 **boundary.h** — Boundary mode and the 2-D convex hull

`BoundaryCover(...)` (`mode = 1`) runs EndCover on each of the `2n` faces of
`B0`; the flow maps the boundary of `B0` onto the boundary of the end set, so
the bounding box of this cover encloses `End(B0, H)`.  `convexHull2D` and
`saveConvexHull2D` write `convex_hull.txt` for the plots.

---

### ⭐ Layer 5: the driver

## 📄 **EndCorelib.cpp** — command line and output

```
./EndCorelib output_mode mode method stepB tubedegree n
             var_1 .. var_n  f_1 .. f_n  eps order T debug  lo_1 hi_1 .. lo_n hi_n
```

`main` reads the arguments (exit status 2 on an error), builds the vector
field (`expand_expression`, then `ec::VectorField`) and the `Engine`, runs
EndCover (`mode = 0`) or `BoundaryCover` (`mode = 1`), and prints the
results by output level:

| level | prints / writes |
|---|---|
| 0 | `time(ms)=` |
| 1 | the header, `Hull(T=…)=`, `B1=(mid) +- (half-width)`, `wmax(B1)=` |
| 2 | `#(C)=`, `#E0=`, the largest `wmax` among the boxes of `C` |
| 3 | `E0.txt`, `E1.txt`, and in 2-D `convex_hull.txt` |
| 4 | `E_0.txt`, `E_1.txt`: also the images of every sub-box at `t = 0.1, 0.4, 0.7` (`imageAt`) and, in 2-D, the trajectories of the corners of `B0` |

Every run appends one row to `out.txt` (`appendLog`).  A computation that
stops (double precision exhausted) ends with exit status 3.

---

### ⭐ Supporting directories

## 📁 **src/repro/** — the tables and figures of the paper; the checks

| script | description |
|---|---|
| `table2.sh` | the `Ours(ε)` rows of Table 2 (`make table2`) → `repro/out/table2.txt`, `.tex` |
| `compare.py` | that run next to `repro/table2_paper.txt` (`make compare`) |
| `figure1.sh` | the data of Figure 1: the Eijgenraam covers and the pendulum trajectories (`EndCoretraj`) |
| `figure4.sh` | the data of Figure 4: `E0.txt`/`E1.txt` of the six cases |
| `check.sh` | the self-test, 18 assertions (`make check`); `BASELINE=1` prints the current values |
| `verify_cover.sh` | sample points of `B0`, each integrated separately with `EndCoretraj`; every image must lie in a box of `C` (`make verify`) |
| `audit_cover.sh` | every box of `C` must meet the images of the centre and the corners of its own sub-box, computed with CAPD by `EndCoreaudit` (`make audit`) |
| `competitors/capd_compare.cpp` | `capdref`, CAPD's `CnRect2Set` with `r = 3` (`make capdref`) |

## 📁 **src/tools/**

| file | description |
|---|---|
| `trajectory.cpp` → `EndCoretraj` | validated trajectory printer: Lohner's method of `src/core/` from a box, enclosures on a time grid |
| `audit_cover.cpp` → `EndCoreaudit` | the box-by-box check; built on CAPD (`capd_util.h`) |
| `run.sh` | runs EndCorelib for the Makefile; splits `var`/`ff` on commas |
| `boxio.py`, `plot_boxes.py`, `plot_eijgenraam.py`, `plot_pendulum.py`, `pendulum_ode45.m` | reading and drawing the box files |

## 📁 **src/doc/** — the user guide

`run_examples.sh` (the program output shown in the guide), `compare_options.sh`
and `make_tables.py` (the tables of its Section 6), `make_figures.py` (its
figures).

---

## 📊 Data flow

```
command line / src/examples/*.mk
    ↓
symparse.h (optional SymEngine) → ec::VectorField (core/expr.h) → Engine (stepAB.h)
    ↓
┌───────────────────────────────────────────────────────────────┐
│ mode = 0: EndCover (endcover.h)                               │
│   queue Q0 of scaffolds, Init(B0) first                       │
│   for each S:                                                 │
│     Refine (refine.h)                                         │
│     While S.T < H                                             │
│       Extend (extend.h)                                       │
│         ├ StepA  (stepAB.h)          → h, F_{m+1}             │
│         ├ StepB  (core/lohner.h)     ← continues S.D[m]       │
│         └ tighten, logNorm, h_euler  (stepAB.h)               │
│       Refine (refine.h)                                       │
│         ├ Part A: Bisect / EulerTube, walkStage per stage     │
│         ├ Part B: NeedSplit → Split (clone → Q0)              │
│         └ Part C: CanTerminate → EulerTube on every stage     │
│     C.push(S.E[m])                                            │
└───────────────────────────────────────────────────────────────┘
    ↓
CoverResult { E0, C, hull }  →  time / Hull / B1 / #(C) / E0.txt / E1.txt / …
```

### Where each enclosure comes from

```
E_i (stage end)       ← the Lohner set at t_i (hull) ∩ F_i, tightened by Lemma 2.1,
                        ∩ the previous E_i
E^i[j] (mini-step)    ← dense output of the same Lohner steps ∩ F^i[j] ∩ the old box,
                        tightened by Lemma 2.1, and by Theorem 5.1(a) after EulerTube
F_i (stage)           ← StepA, certified for the stage length actually taken
F^i[j] (mini-step)    ← fullEnclosure (2.2), then Theorem 5.1(b) after EulerTube
μ^i[j]                ← logNorm(J_f(F^i[j]))
```

---

## 📌 Conventions

1. **Indices follow the paper.**  `S.t`, `S.E`, `S.F`, `S.G`, `S.D` run over
   `0..m`; `F[0]` and `G[0]` are unused.  In a mini-scaffold `E` runs over
   `0..2^ℓ` and `F`, `mu` over `1..2^ℓ`.
2. **Time.**  Stage ends are doubles; every length and every dense-output
   time is enclosed with `timeDiff`, so no rounding of `t` is lost.
3. **Rounding.**  Every bound is moved outward after the operation; the code
   must be compiled without `-ffast-math` and with `-ffp-contract=off`, which
   the Makefile and CMakeLists.txt pass.
4. **Intersections.**  Boxes that enclose the same solutions are intersected;
   `ec::intersect` keeps the first argument if the intersection is empty.
5. **`#(C)`.**  One box per scaffold that reached the horizon `ε₀`-small;
   their initial boxes tile `B0`.

---

## 🔤 Notation (paper ↔ code)

| paper | code |
|---|---|
| `B`, `B₀` | `IVec` |
| `wmax(B)`, `m(B)`, `Box(S)` | `ec::wmax(B)`, `ec::midVec(B)`, `ec::hull(A, B)` |
| `μ(A) = μ₂(A)` | `ec::logNormBound(A)`, `Engine::logNorm(B)` |
| `f^[i](E)` | `TaylorSeries::coef(v, i)` after `compute(E, …)` |
| `S = (t, E, F, G)` | `struct Scaffold { t, E, F, G, D }`, `S.m()`, `S.T()` |
| `G[i] = ((ℓ_i, E^i, F^i), μ^i, (δ_i, h^i_euler))` | `struct MiniScaffold { ell, E, F, mu, delta, hEuler }` |
| `StepA(E₀, H, δ)` | `Engine::stepA` |
| `StepB(E₀, h, F₁)` | `stepB` (Lohner's method) + `Engine::tighten` |
| `S.Extend(H, ε₀)`, `S.Refine(ε₀)` | `Extend(…)`, `Refine(…)` |
| `Init(B)` | `Init(B)` |
| `S.Bisect(i)`, `S.EulerTube(i)`, `S.Split()` | `++G.ell` + `walkStage`, `EulerTube`, `Split` |
| `StageFreeze(i)` (5.4), `NeedSplit()` (5.5), `CanTerminate()` (5.6) | `StageFreeze`, `NeedSplit`, `CanTerminate` |
| admissibility test (2.2) | `Engine::admissible`, `Engine::fullEnclosure` |
| `h_euler(H, M, μ, δ)` (2.6) | `hEuler(H, M, mu, delta)` |
| `EndCover_f(B₀, H, ε₀) → C` | `endcover::EndCover(…)` |
| `ε₀` | `eps0` (`eps` on the command line) |
| `C`, `B₁ = Box(C)` | `CoverResult::C`, `CoverResult::hull` |

---

## 📝 The options

| argument | values |
|---|---|
| `method` | `0` `tube`: Bisect + EulerTube + Split, Refine as in Section 5 (the default) · `1` `bisect`: EulerTube switched off · `2` `splitonly`: Split alone |
| `stepB` | `0`: Lohner's method, the StepB of Subsection 4.2 (the only value) |
| `tubedegree` | `0` or `1`: the Euler tube of Section 5.2 with the threshold (2.6) |
| `order` | the Taylor order `k` of StepA and StepB (the paper uses 20) |
| `eps`, `T` | `ε` and the horizon `H` |
| `mode` | `0` EndCover, `1` Boundary |
| `output_mode`, `debug` | see the tables above |

Everything runs in IEEE double precision.
