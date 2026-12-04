# EndCover for the Initial Value Problem

Reference implementation of the algorithm in

> B. Zhang and C. Yap.
> **End Cover for Initial Value Problem: Complete Validated Algorithm with
> Complexity Analysis.**
> Condensed from arXiv [2502.00503](https://arxiv.org/abs/2502.00503) and
> [2602.00162](http://arxiv.org/abs/2602.00162).

Given an autonomous ODE `x' = f(x)`, a box `B0 ⊆ R^n`, a horizon `H > 0` and
an error bound `ε > 0`, the program computes a finite set `C` of boxes with

```
End(B0,H)  ⊆  ⋃ C  ⊆  End(B0,H) + [-ε,ε]^n
```

where `End(B0,H) = { x(H) : x(0) ∈ B0 }`.  `C` is called an **ε-cover** of the
reachable set.  Unlike the usual validated IVP solvers, the accuracy is a
*user-specified input*, not an outcome, and the algorithm does not need any tuning
parameters such as a minimum step size or an internal failure tolerance.

The program follows the paper step by step: the scaffolds, `StepA` and
`StepB` (Lohner's method), `Extend`, `Refine` with `Bisect`, `EulerTube` and
`Split`, and the queue of `EndCover`.  Interval arithmetic, the Taylor
coefficients and Lohner's method are implemented in `src/core/`; the solver
needs only a C++17 compiler.

The tables and figures of the paper are regenerated from this directory:

```bash
make            # build
make check      # self-test
make table2     # Table 2   (the Ours(ε) rows)
make figure1    # Figure 1  (pendulum + Eijgenraam's example)
make figure4    # Figure 4  (geometry of end-covers)
make verify     # sample-point check of the computed covers
make audit      # box-by-box check of the computed covers (needs CAPD)
```

The **user guide**, [doc/userguide.pdf](doc/userguide.pdf), walks through
installation, a first run, writing your own problem, following a long run,
choosing the options and reading the error messages, with the real output of
every command it shows.  [CHANGES.md](CHANGES.md) lists what changed since the
first public version.

**On Windows you do not have to build anything.**  Ready-to-run executables
are shipped in [`bin/`](bin/); see section 2.1.

---

## 1. Requirements

| | |
|---|---|
| C++17 compiler | g++ ≥ 9, clang++ ≥ 10 |
| GNU make, bash | for the build and the scripts in `src/repro/` and `src/doc/` |
| Python 3 + matplotlib | *optional*, for the plots |
| [SymEngine](https://github.com/symengine/symengine) | *optional*, for algebraic expansion of the right-hand side |
| [CAPD](http://capd.ii.uj.edu.pl/) | *optional*, only for `EndCoreaudit` (`make audit`) and `capdref` (`repro/competitors/`) |
| MATLAB | *optional*, only for `src/tools/pendulum_ode45.m` |

---

## 2. Installing and building

### 2.1 Ready-to-run Windows binaries

`bin/` holds prebuilt 64-bit Windows executables, so the program can be run
without installing a compiler:

| file | what it is |
|---|---|
| `bin/EndCorelib.exe` | the solver — everything described in section 3 below |
| `bin/EndCoretraj.exe` | prints validated trajectories (Figure 1, top row, and `make verify`) |
| `bin/EndCoreaudit.exe` | the box-by-box check of a cover (`make audit`) |
| `bin/capdref.exe` | the CAPD reference integrator of `repro/competitors/` |
| `bin/*.dll` | the runtime libraries the executables need |

Keep the `.dll` files next to the `.exe` files and run them straight from the
repository root, from Command Prompt, PowerShell or Git Bash (in Git Bash
write `bin/EndCorelib.exe`):
Input:
```bash
bin\EndCorelib.exe 2 0 0 0 0 2 x y 2*x-2*x*y -y+x*y 1.0 20 4 0  0.9 1.1  2.9 3.1
```
Output:
```
EndCorelib  mode=EndCover  method=tube  stepB=lohner  tubedegree=1  order=20  n=2
         f  = (2*x-2*x*y, -y+x*y)
         B0 = {[0.9, 1.1],[2.9, 3.1]}   H=4   eps=1
time(ms)=21
Hull(T=4.000000)={[1.107176, 1.833616],[0.148386, 0.239691]}
B1=(1.470396, 0.194039) +- (0.363220, 0.045652)
wmax(B1)=0.726440
#(C)=4  #E0=4  max_{B in C} wmax(B)=0.512749
```

The following shell scripts are used to build the rows of Table 2 called
`Ours(ε)`.  Run from Git Bash, they use `bin/EndCorelib.exe` when no program
has been built:
```bash
bash src/repro/check.sh          # the self-test
bash src/repro/table2.sh         # Table 2
```

To build from source instead continue with 2.2.

### 2.2 Build

```bash
make
```

prints

```
SymEngine: /usr/local
...
Built EndCorelib
```

(or `SymEngine: not found`; SymEngine is optional, see section 3.5) and
produces `./EndCorelib`.  Nothing has to be configured.  On Windows, run
`make` inside [Cygwin](https://www.cygwin.com/) with the packages `gcc-g++`
and `make`.

`make EndCoretraj` builds the validated trajectory printer used by
`make figure1` and `make verify`; it needs nothing else either.

A CMake build is also provided:

```bash
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release && cmake --build . --parallel
ctest                                   # runs src/repro/check.sh
```

Both build systems pass `-ffp-contract=off`, which is required: the interval
arithmetic of `src/core/` needs every floating-point operation as written.

### 2.3 The CAPD-based tools (optional)

Two programs are built on [CAPD](http://capd.ii.uj.edu.pl/), independently of
the solver: `EndCoreaudit`, the box-by-box check of `make audit`, and
`capdref`, the reference integrator behind the CAPD rows of Table 2.  To build
them, build CAPD first:

```bash
cd ~                                     # or any directory you prefer
git clone https://github.com/CAPDGroup/CAPD.git
cd CAPD && mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release -DCAPD_BUILD_EXAMPLES=OFF -DCAPD_BUILD_TESTS=OFF
make -j4
```

and tell the Makefile where it is, in a file `config.mk` (git-ignored):

```bash
cp config.mk.example config.mk
# in config.mk:
CAPD_MASTER := /home/yourname/CAPD               # the directory that contains build/
```

Then

```bash
make EndCoreaudit capdref                # or: make tools
```

prints the CAPD it uses (`CAPD source tree: ...`).  Instead of `config.mk`
you can write `make tools CAPD_MASTER=/path/to/CAPD`, or
`make tools CAPD_CONFIG=/usr/local/bin/capd-config` for an installed CAPD; a
`capd-config` on the `PATH` is found by itself.  With CMake, add
`-DBUILD_CAPD_TOOLS=ON` (it uses `capd-config`, or downloads and builds CAPD).

### 2.4 Check the build

```bash
make check
```

18 assertions; all of them should say `ok`.

---

## 3. Running

### 3.1 Command line

```
./EndCorelib  output_mode mode method stepB tubedegree n \
           var_1 ... var_n  f_1 ... f_n \
           eps order T debug \
           lo_1 hi_1 ... lo_n hi_n
```

| argument | values |
|---|---|
| `output_mode` | `0` time only · `1` +enclosure · `2` +counts · `3` +`E0/E1` files · `4` +plot files |
| `mode` | `0` EndCover (cover all of `B0`) · `1` Boundary (cover `∂B0` only) |
| `method` | which refinement operators Refine may use: `0` tube (default) · `1` bisect · `2` splitonly |
| `stepB` | `0`: Lohner's method, the StepB of Subsection 4.2 (the only value) |
| `tubedegree` | `0` or `1`: the Euler tube of Section 5.2 (no other degree is accepted) |
| `n` | dimension |
| `var_i`, `f_i` | variable names and right-hand sides, as strings |
| `eps` | the error bound `ε` |
| `order` | Taylor order `k` of StepA and StepB (the paper uses `20`) |
| `T` | the horizon `H` |
| `debug` | progress on standard error: `0` silent · `1` one line per scaffold taken from the queue · `2` + every phase of Refine · `3` + every stage (section 3.6) |
| `lo_i hi_i` | the initial box `B0` |

Example — Lotka–Volterra, `B0 = Box(1,3)(0.1)`, `H = 4`, `ε = 1`:

```bash
./EndCorelib 2 0 0 0 0 2 x y 2*x-2*x*y -y+x*y 1.0 20 4 0  0.9 1.1  2.9 3.1
```

```
EndCorelib  mode=EndCover  method=tube  stepB=lohner  tubedegree=1  order=20  n=2
         f  = (2*x-2*x*y, -y+x*y)
         B0 = {[0.9, 1.1],[2.9, 3.1]}   H=4   eps=1
time(ms)=21
Hull(T=4.000000)={[1.107176, 1.833616],[0.148386, 0.239691]}
B1=(1.470396, 0.194039) +- (0.363220, 0.045652)
wmax(B1)=0.726440
#(C)=4  #E0=4  max_{B in C} wmax(B)=0.512749
```

`B1` is the `B1` column of Table 2 and `#(C)` its `#(C)` column.

### 3.2 The options

**`mode` — what gets covered.**
`mode=0` is EndCover proper: `Split` halves the initial box until every piece
has an `ε`-small end-enclosure (Subsection 3.3 of the paper).
`mode=1` runs EndCover on the boundary of `B0` only — the four edges in 2D,
the `2n` faces in `nD`.

**`method` — which refinement operators Refine may use.**

Section 5 gives Refine three operators: `Bisect`, `EulerTube` and `Split`.
`method` says which of them are switched on.

| value | name | operators |
|---|---|---|
| `0` | `tube` | `Bisect` + `EulerTube` + `Split`, driven by `StageFreeze()` (5.4), `NeedSplit()` (5.5) and `CanTerminate()` (5.6). This is `Refine` as described in Section 5, and the default. |
| `1` | `bisect` | the same loop with `EulerTube` switched off; stages are refined by `Bisect` alone. |
| `2` | `splitonly` | `Split` is the only operator; the accuracy comes from splitting `E_0`. |

**`stepB` — the end-enclosure step.**  StepB is Lohner's method: the set is
kept in the doubleton form `x + C r0 + B r` with a QR-preconditioned frame
`B`, and its box hull is tightened with the logarithmic-norm estimate of
Lemma 2.1.  The scaffold stores the Lohner set at every `t_i` next to the box
`E_i`, and StepB continues from it.  `0` is the only value.

**`tubedegree` — the tube of Subsection 5.2.**
`EulerTube` follows the Euler polygon (2.5), and its step-size threshold is
`h_euler` of equation (2.6).  `0` and `1` both select it; other values are
rejected, because a degree-`p` threshold is valid only for a degree-`p`
Taylor polygon, which is not implemented.

**`order`** is the Taylor order `k` of StepA and StepB, and **`eps`** is the
error bound `ε` of the cover.  There is nothing else to tune.

### 3.3 Output levels

Output is progressive — level `k` prints everything below `k` as well.

| level | adds |
|---|---|
| `0` | `time(ms)=` |
| `1` | `Hull(T)=`, `B1=(mid) +- (half-width)`, `wmax(B1)=`, and a header echoing the problem |
| `2` | `#(C)=`, `#E0=`, and the largest `wmax` over the individual boxes of `C` |
| `3` | writes `E0.txt`, `E1.txt` and (in 2D) `convex_hull.txt` |
| `4` | writes `E_0.txt`, `E_1.txt` for plotting |

| output file | contents |
|---|---|
| `out.txt` | a cumulative log, one tab-separated row per run, appended |
| `E0.txt` | the initial sub-boxes that were integrated, one per box of `C` |
| `E1.txt` | the cover `C` at time `H` |
| `convex_hull.txt` | the 2D convex hull of `C`, as a closed polygon |
| `E_0.txt`, `E_1.txt` | as above plus the images of every `E0` box at times 0.1 / 0.4 / 0.7 and, in 2D, the trajectories of the four corners of `B0` |

### 3.4 Example files

`src/examples/*.mk` hold the problems of Table 1; `src/examples/_template.txt` lists
every field.  Run one with:

```bash
make run-eg1Volterra                       # Eg1 with the defaults in the file
make run EG=src/examples/eg5Lorenz.mk          # the same, spelled out
make run EG=src/examples/eg5Lorenz.mk eps=0.1 T=4 method=0 output_mode=4
make run-boundary-eg1Volterra              # force mode=1
make show-args EG=src/examples/eg5Lorenz.mk    # print the command without running it
```

Any field can be overridden on the command line.

| file | Table 1 entry |
|---|---|
| `src/examples/eg1Volterra.mk` | Eg1 Lotka–Volterra, `(a,b)=(2,1)`, `Box(1,3)(0.1)`, `H ∈ {4, 5.5}` |
| `src/examples/eg2VanDerPol.mk` | Eg2 Van der Pol, `c=1`, `Box(-3,3)(0.1)`, `H ∈ {1, 2}` |
| `src/examples/eg3Quadratic.mk` | Eg3 `(y, x²)`, `Box(1,-1)(0.05)`, `H ∈ {1, 4}` |
| `src/examples/eg4FitzHughNagumo.mk` | Eg4 FitzHugh–Nagumo, `(a,b,ε,I)=(0.7,0.8,0.08,0.5)`, `Box(1,0)(0.1)`, `H ∈ {1, 4}` |
| `src/examples/eg5Lorenz.mk` | Eg5 Lorenz, `(σ,ρ,β)=(10,28,8/3)`, `Box(15,15,36)(0.001)`, `H ∈ {1, 4}` |
| `src/examples/eg6Rossler.mk` | Eg6 Rössler, `(a,b,c)=(0.2,0.2,5.7)`, `Box(1,2,3)(0.1)`, `H ∈ {1, 4}` |
| `src/examples/fig1Eijgenraam.mk` | Figure 1 (bottom), `x'=0, y'=x²` |
| `src/examples/fig1Pendulum.mk` | Figure 1 (top), `x'=y, y'=-sin x` |
| `src/examples/dampedPendulum.mk` | not in the paper: `x'=y, y'=-sin x - 0.2y`, used in the user guide |
| `src/examples/extra/` | Eijgenraam's example and Moore's rotation example `x'=y, y'=-x` |

### 3.5 Writing the right-hand side

An `f_i` may use `+ - * / ^`, parentheses, the functions `sin cos tan exp log
sqrt sqr` and the constant `pi`.  `2x` means `2*x` and `(x+1)(y-1)` means
`(x+1)*(y-1)`; digits inside a name (`x1`) belong to the name.  In a `.mk`
file commas separate the `f_i`, so an `f_i` cannot contain one.

A decimal constant such as `0.2` is enclosed by an interval that contains
the exact decimal value, so the cover is rigorous for the system with
exactly that coefficient.  A quotient such as `1/5` or `8/3` is evaluated in
interval arithmetic and encloses the exact value, and scientific notation is
turned into such a quotient (`2e-1` becomes `(2/10^1)`).

Interval evaluation depends on how an expression is written.  When SymEngine
is found at build time every `f_i` is first multiplied out into monomials;
otherwise it is evaluated as written.  The `f =` line of the output shows the
form used.  Lorenz to `H = 5` with `ε = 1`, evaluated as written in the form
`10*(y-x), x*(28-z)-y, x*y-8*z/3`, gave 256 boxes with `wmax(B1) = 0.576`,
and multiplied out 256 boxes with `wmax(B1) = 0.581`.  The files in
`src/examples/` and the scripts in `src/repro/` use the multiplied-out form,
which is also the form the paper's numbers come from, and give the same
results with and without SymEngine.

### 3.6 Following a long run

The `debug` argument switches on progress reports, written to standard error
so that the results on standard output stay clean.  `debug=1` prints one line
per scaffold taken from the queue, under a header:

```
$ ./EndCorelib 2 0 0 0 0 2 x y 2*x-2*x*y -y+x*y 0.5 20 4 1  0.9 1.1  2.9 3.1
     time    run depth  wmax(B) wmax(E_m) queue    done  outcome
     0.0s      1     0  2.0e-01   1.8e-01     4    6.3%  resolved, m=13, E_0 -> 5.0e-02, 4 split off
     0.0s      2     4  5.0e-02   1.8e-01     3   12.5%  resolved, m=13
     0.0s      3     3  1.0e-01   1.7e-01     3   18.8%  resolved, m=13, E_0 -> 5.0e-02, 1 split off
     0.0s      4     4  5.0e-02   1.7e-01     2   25.0%  resolved, m=13
     0.0s      5     2  1.0e-01   4.9e-01     1   50.0%  resolved, m=13
     0.0s      6     1  2.0e-01   4.5e-01     1   75.0%  resolved, m=13, E_0 -> 1.0e-01, 1 split off
     0.0s      7     2  1.0e-01   4.3e-01     0  100.0%  resolved, m=13
     0.0s  EndCover finished: 7 scaffolds processed, deepest level 4, #(C)=7
```

`depth` says how often `B0` was split to get the initial box of the
scaffold, `m` how many stages the scaffold has at `H`, `queue` how many
scaffolds are still waiting and `done` how much of `B0` (by volume) is
covered.  `split off` counts the halves that `Split` gave to new scaffolds.
`debug=2` adds one line per phase of Refine and a summary of the work, and
`debug=3` one line per stage (`t`, the stage length, the enclosure).
`2> progress.log` keeps the reports in a file you can follow with `tail -f`.

### 3.7 When a run stops

A scaffold that cannot be carried to `H` has its initial box split in two,
and the halves are tried; with `debug=1` it shows up as `split:` with the
time reached.  The run stops only when double precision is exhausted, that
is, when a box would have to be halved and none of its sides can be halved
in double precision, and the message says so:

```
$ make run EG=src/examples/eg5Lorenz.mk T=100 debug=1
     time    run depth  wmax(B) wmax(E_m) queue    done  outcome
     7.5s      1     0  2.0e-03         -    97    0.0%  split: Refine: StepB cannot advance at t=24.0536
    10.0s      2    96  4.7e-13         -   113    0.0%  split: Refine: StepB cannot advance at t=24.9053
[EndCover stopped] double precision exhausted
E_0 cannot be halved in double precision
Try a smaller T.
```

Here Refine kept the first scaffold `ε`-small up to `t = 24.05` by splitting
its `E_0` 95 times; every 3 splits, which halve each side once, gained about
0.76 time units, close to `ln 2 / 0.906 ≈ 0.765` with `0.906` the largest
Lyapunov exponent of the Lorenz system.  The scaffolds after it got to about
the same time, where `E_0` would have had to be halved below double
precision.
Arguments that are out of range and right-hand sides that cannot be read
end with exit status 2; computations that stop end with exit status 3.

### 3.8 Which options to use

Measured on the six problems of the paper (user guide, section 6):

- `eps` and `T` decide the result and most of the cost.  From `ε = 0.5` to
  `ε = 0.1` the number of boxes grew 7 to 32 times on Lotka–Volterra, Van der
  Pol, the quadratic system and Lorenz, and from 1 box to 20 and 300 on
  FitzHugh–Nagumo and Rössler.
- `debug=1` is worth switching on for anything that runs longer than a minute.
- `method=2` was the fastest strategy, 1.4 to 2.9 times faster than
  `method=0` on every run that took more than a tenth of a second, with
  fewer boxes; its `B1` was within 0.7% of that of `method=0` at `ε = 0.1`,
  and up to 50% wider at `ε = 0.5`.  `method=1` returned the cover of
  `method=0` in every run.
- `order=20` or `15` was the fastest; `30` gave a narrower hull on
  Lotka–Volterra at 1.8 times the time.
- `mode=1` is for when only the bounding box `B1` is needed: it was 2 to 9.5
  times faster, with a `B1` within 1.4% of that of `mode=0`.
- The example files keep the settings of the paper's experiments
  (`method=0 order=20`), which are also the ones `make table2` uses.

---

## 4. The tables and figures of the paper

### Table 2

```bash
make table2                                  # the Ours(ε) rows
make compare                                 # diff that run against the paper
bash src/repro/table2.sh eg2 eg4 eg6             # a subset of the examples
EPS="1.0 0.5 0.1 0.02" bash src/repro/table2.sh eg5
METHOD=2 bash src/repro/table2.sh                # a different refinement strategy
```

`make table2` writes `repro/out/table2.txt` and `repro/out/table2.tex`.
`make compare` (`src/repro/compare.py`) prints that run cell by cell next to
`repro/table2_paper.txt`, which holds Table 2 as printed.

Timings depend on the machine; the paper used a 13th Gen Intel Core
i7-13700HX (2.10 GHz) with 16 GB RAM.

The three competing solvers of Table 2 (INTLAB Taylor-model, VNODE-LP, CAPD)
are not part of this repository.  `repro/competitors/` records how each was
driven and contains a ready-to-build reference integrator (section 2.3):

```bash
make capdref
./capdref 2 x y 2*x-2*x*y -y+x*y 20 4  0.9 1.1  2.9 3.1
```

### Figure 1

```bash
make figure1
python src/tools/plot_eijgenraam.py repro/out/fig1/eijgenraam --save fig1_bottom.png
python src/tools/plot_pendulum.py   repro/out/fig1/pendulum   --save fig1_top.png
```

*Bottom row* — Eijgenraam's example `x'=0, y'=x²`, `x(0) ∈ [-1,1]`, `y(0)=0`.
At `T=1` the exact end set is the parabola `y = x²`.  Any convex enclosure of
it must contain the midpoint `(0,1)` of its two endpoints although `(0,1)` is
not in the set; an ε-cover does not.  `ε = 0.3, 0.1, 0.02` give covers of 20,
56 and 266 boxes.

*Top row* — the undamped pendulum, `x' = y, y' = -sin x`, started at
`(0, y0)`: `EndCoretraj` encloses the solutions for `y0 = 2.5, 2.0, 1.5,
-2.5` up to `t_f = 4, 30, 30, 2`.  The MATLAB panel of the paper is produced
by `src/tools/pendulum_ode45.m`; `src/tools/plot_pendulum.py` draws the same
panel with SciPy.

### Figure 4

```bash
make figure4
python src/tools/plot_boxes.py repro/out/fig4/eg1 --save fig4_eg1.png
python src/tools/plot_boxes.py repro/out/fig4/eg5 --save fig4_eg5.png
```

The six cases of the figure, each with the `H` and `ε` of the figure; the
numbers of boxes are those of Table 2.  For `n = 2` this draws the
subdivision of `B0` and the corresponding end-cover, one panel each; for
`n = 3` the xy-, xz- and yz-projections of the cover.  Boxes coming from the
same initial sub-box share a colour.

### Checking the covers

```bash
make verify                                       # all examples, all methods
GRID=7 EPS=0.05 bash src/repro/verify_cover.sh eg2    # a finer test
```

`src/repro/verify_cover.sh` tests `End(B0,H) ⊆ ⋃ C`: for every example it
takes a grid of sample points of `B0`, integrates each of them separately
with `./EndCoretraj`, and checks that each resulting enclosure lies inside
some box of `C`.  It tests the left inclusion only: a box of `C` that lies
far from the end set would pass.

```
ok    eg1  method=0  #(C)=20     all 16 sample images covered
ok    eg1  method=1  #(C)=20     all 16 sample images covered
ok    eg1  method=2  #(C)=12     all 16 sample images covered
...
```

`make audit` (`src/repro/audit_cover.sh`, `src/tools/audit_cover.cpp`) checks the
cover box by box, with CAPD: every box of `C` must meet the validated images
of the centre and the corners of its own sub-box of `B0`, which `E0.txt` and
`E1.txt` pair line by line.

```
$ make audit
eps=0.1 order=20
eij  H=1   method=0  ok    56 boxes, 280 images: 0 boxes miss an image of their sub-box
eij  H=1   method=1  ok    56 boxes, 280 images: 0 boxes miss an image of their sub-box
eij  H=1   method=2  ok    40 boxes, 200 images: 0 boxes miss an image of their sub-box
eg1  H=4   method=0  ok    108 boxes, 540 images: 0 boxes miss an image of their sub-box
...
```

---

## 5. Code map

A file-by-file walkthrough is in **[CODE_SUMMARY.md](CODE_SUMMARY.md)**: it
covers every struct and function and the paper equation each one implements.

| file | contents | paper |
|---|---|---|
| `src/core/interval.h` | interval arithmetic with outward rounding, `IVec`, `IMat` | Sec. 2.1 |
| `src/core/expr.h` | the right-hand side `f`, parsed into an evaluation tape | — |
| `src/core/taylor.h` | the Taylor coefficients `f^[i]` and their Jacobians | Sec. 2.2 |
| `src/core/lohner.h` | Lohner's method on a doubleton; the logNorm bound | Sec. 2.4, 4.2 |
| `src/stepAB.h` | `StepA`, admissibility, full enclosures, the tightening of StepB, `h_euler` | Sec. 4.1, 4.2, eq. (2.2), (2.6) |
| `src/types.h` | `Scaffold`, `MiniScaffold`, `Init` | Sec. 3.2, 5.1 |
| `src/extend.h` | `Extend` — append one stage to the scaffold | Sec. 4 |
| `src/refine.h` | `Bisect`, `EulerTube`, `Split`, `StageFreeze`, `NeedSplit`, `CanTerminate`, `Refine` | Sec. 5 |
| `src/endcover.h` | `EndCover` — the queue of scaffolds | Sec. 3.3 |
| `src/boundary.h` | the Boundary mode | — |
| `src/progress.h` | the progress reports selected by `debug` | — |
| `src/symparse.h` | right-hand-side string pre-processing | — |
| `src/EndCorelib.cpp` | command line, reporting, output files | Sec. 7 |

### Notation

| paper | code |
|---|---|
| `B`, `B0` | `IVec` |
| `wmax(B)`, `m(B)`, `Box(S)` | `ec::wmax(B)`, `ec::midVec(B)`, `ec::hull(A,B)` |
| `μ(A) = μ₂(A)` | `ec::logNormBound(A)`, `Engine::logNorm(B)` |
| `S = (t, E, F, G)` | `struct Scaffold { t, E, F, G, D }`, `S.m()`, `S.T()` |
| `G[i] = ((ℓᵢ, Eⁱ, Fⁱ), μⁱ, (δᵢ, h^i_euler))` | `struct MiniScaffold { ell, E, F, mu, delta, hEuler }` |
| `StepA(E0,H,δ)`, `StepB(E0,h,F1)` | `Engine::stepA`, `stepB` + `Engine::tighten` |
| `S.Extend(H,ε₀)`, `S.Refine(ε₀)` | `Extend(...)`, `Refine(...)` |
| `Init(B)` | `Init(B)` |
| `S.Bisect(i)`, `S.EulerTube(i)`, `S.Split()` | `++G.ell` + `walkStage`, `EulerTube`, `Split` |
| `StageFreeze(i)` — eq. (5.4) | `StageFreeze(S, i, eps0)` |
| `NeedSplit()` — eq. (5.5) | `NeedSplit(S, eps0, n)` |
| `CanTerminate()` — eq. (5.6) | `CanTerminate(freezeFlag, needSplit)` |
| `μ_max` | `muMaxOf(S)` |
| admissibility test — eq. (2.2) | `Engine::admissible`, `Engine::fullEnclosure` |
| `h_euler(H,M,μ,δ)` — eq. (2.6) | `hEuler(H,M,mu,delta)` |
| `EndCover_f(B0,H,ε₀) → C` | `endcover::EndCover(...)` |
| `ε₀` | `eps0` (CLI `eps`) |
| `C`, `B1 = Box(C)` | `CoverResult::C`, `CoverResult::hull` |

Everything runs in IEEE double precision.

---

## 6. Citing

```bibtex
@misc{zhang-yap-endcover,
  author = {Bingwei Zhang and Chee Yap},
  title  = {End Cover for Initial Value Problem: Complete Validated
            Algorithm with Complexity Analysis},
  note   = {arXiv:2502.00503, arXiv:2602.00162}
}
```

---

## 7. Acknowledgements

The doubleton form of Lohner's method in `src/core/lohner.h` follows the
one of **[CAPD](http://capd.ii.uj.edu.pl/)** (the CAPD Group, Jagiellonian
University), and the box-by-box check `EndCoreaudit` and the reference
integrator `capdref` are built on CAPD.  We are grateful for it.

This work was funded by NSF Grant #CCF-2212462.
