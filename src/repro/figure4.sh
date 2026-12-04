#!/usr/bin/env bash
# ===========================================================================
#  src/repro/figure4.sh  --  data for Figure 4 ("Geometry of EndCovers")
#
#  For the six cases of Figure 4 this runs EndCover at output level 3,
#  which writes
#       E0.txt   the initial sub-boxes that were integrated
#       E1.txt   the eps-cover C at time H          (one box per E0 box)
#  into repro/out/fig4/<tag>/.  The cases are those of the figure:
#
#       eg1  Lotka-Volterra   H = 5.5  eps = 0.5
#       eg2  Van der Pol      H = 2    eps = 0.5
#       eg3  quadratic        H = 4    eps = 0.5
#       eg4  FitzHugh-Nagumo  H = 1    eps = 0.1
#       eg5  Lorenz           H = 4    eps = 0.5
#       eg6  Roessler         H = 1    eps = 0.1
#
#  and #(C) of each is the corresponding entry of Table 2.
#
#  Draw them with
#       python src/tools/plot_boxes.py repro/out/fig4/eg1 --title "Eg1, H=5.5"
#
#  In 2D the script produces the two panels of Figure 4 (subdivision of B0
#  on top, the end-cover below); in 3D it produces the xy-, xz- and
#  yz-projections.
#
#  Usage
#      bash src/repro/figure4.sh                 all six cases
#      bash src/repro/figure4.sh eg1 eg5         only those
#      EPS=0.05 bash src/repro/figure4.sh eg1    another eps
# ===========================================================================
set -u

cd "$(dirname "$0")/../.." || exit 1
BIN=./EndCorelib
[ -x "$BIN" ] || BIN=./EndCorelib.exe
[ -x "$BIN" ] || BIN=./bin/EndCorelib.exe
if [ ! -x "$BIN" ]; then echo "build first (or use bin/):  make" >&2; exit 1; fi

METHOD=${METHOD:-0}

#      tag | n | vars | rhs | box | H | eps
eg1="eg1|2|x y|2*x-2*x*y -y+x*y|0.9 1.1 2.9 3.1|5.5|0.5"
eg2="eg2|2|x y|y -x+y-x^2*y|-3.1 -2.9 2.9 3.1|2|0.5"
eg3="eg3|2|x y|y x^2|0.95 1.05 -1.05 -0.95|4|0.5"
eg4="eg4|2|x y|0.5+x-y+(-1/3)*x^3 0.056+0.08*x-0.064*y|0.9 1.1 -0.1 0.1|1|0.1"
eg5="eg5|3|x y z|-10*x+10*y 28*x-y-x*z (-8/3)*z+x*y|14.999 15.001 14.999 15.001 35.999 36.001|4|0.5"
eg6="eg6|3|x y z|-y-z x+0.2*y 0.2-5.7*z+x*z|0.9 1.1 1.9 2.1 2.9 3.1|1|0.1"

WANT=${*:-"eg1 eg2 eg3 eg4 eg5 eg6"}

for key in $WANT; do
  spec=$(eval "printf '%s' \"\${$key:-}\"")
  if [ -z "$spec" ]; then echo "unknown example: $key" >&2; continue; fi
  IFS='|' read -r tag dim vars rhs box H eps <<EOF
$spec
EOF
  eps=${EPS:-$eps}
  dir=repro/out/fig4/$tag
  mkdir -p "$dir"
  echo "== $tag  (n=$dim, H=$H, eps=$eps) =="
  ( cd "$dir" && "../../../../$BIN" 3 0 "$METHOD" 0 0 "$dim" $vars $rhs \
       "$eps" 20 "$H" 0 $box ) || echo "  FAILED"
  printf 'example=%s n=%s H=%s eps=%s method=%s\nvars=%s\nrhs=%s\nB0=%s\n' \
         "$tag" "$dim" "$H" "$eps" "$METHOD" "$vars" "$rhs" "$box" > "$dir/run.info"
done

echo
echo "data written under repro/out/fig4/"
echo "plot with:  python src/tools/plot_boxes.py repro/out/fig4/eg1"
