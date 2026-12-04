#!/usr/bin/env bash
# ===========================================================================
#  src/repro/figure1.sh  --  data for Figure 1
#
#  BOTTOM ROW -- Eijgenraam's example [9, Ex. 6.4.2, p.127]
#
#      x' = 0,  y' = x^2,   x(0) in [-1,1],  y(0) = 0
#
#  At T = 1 the exact end set is the parabola {(x, x^2) : |x| <= 1}.  Any
#  single convex enclosure of it must contain the midpoint (0,1) of the two
#  endpoints (-1,1) and (1,1), although (0,1) is not in the set -- panel (a).
#  Panels (b),(c),(d) are the eps-covers for eps = 0.3, 0.1, 0.02.
#
#  TOP ROW -- undamped pendulum  x' = y, y' = -sin x
#
#      Validated trajectories (./EndCoretraj, Lohner's method as in
#      EndCorelib) from (0, y0), y0 in {2.5, 2.0, 1.5, -2.5}, to the final
#      times t_f = 4, 30, 30, 2 of the figure.
#      MATLAB's ode45 gets the y0 = 2.0 orbit qualitatively wrong; run
#      src/tools/pendulum_ode45.m (MATLAB) or src/tools/plot_pendulum.py (Python)
#      for the left-hand panel.
#
#  Output:  repro/out/fig1/eijgenraam/eps<value>/{E0,E1}.txt
#           repro/out/fig1/pendulum/traj_y<value>.txt
# ===========================================================================
set -u

cd "$(dirname "$0")/../.." || exit 1
BIN=./EndCorelib
[ -x "$BIN" ] || BIN=./EndCorelib.exe
[ -x "$BIN" ] || BIN=./bin/EndCorelib.exe
if [ ! -x "$BIN" ]; then echo "build first (or use bin/):  make" >&2; exit 1; fi

# --- bottom row: Eijgenraam ------------------------------------------------
for e in 0.3 0.1 0.02; do
  dir=repro/out/fig1/eijgenraam/eps$e
  mkdir -p "$dir"
  echo "== Eijgenraam, eps=$e =="
  ( cd "$dir" && "../../../../../$BIN" 3 0 0 0 0 2 x y 0 "x^2" "$e" 20 1 0 -1 1 0 0 )
done

# --- top row: pendulum -----------------------------------------------------
TRAJ=./EndCoretraj
[ -x "$TRAJ" ] || TRAJ=./EndCoretraj.exe
if [ -x "$TRAJ" ]; then
  dir=repro/out/fig1/pendulum
  mkdir -p "$dir"
  # y(0) and the final time t_f of Figure 1
  for run in "2.5 4" "2.0 30" "1.5 30" "-2.5 2"; do
    set -- $run
    echo "== pendulum, y0=$1, t_f=$2 =="
    "$TRAJ" 2 x y y "-sin(x)" 20 "$2" 0.02  0 0  "$1" "$1" > "$dir/traj_y$1.txt"
  done
  echo "trajectories in $dir"
else
  echo
  echo "note: ./EndCoretraj was not built, skipping the pendulum panel."
  echo "      build it with:  make EndCoretraj"
fi

echo
echo "data written under repro/out/fig1/"
echo "plot with:  python src/tools/plot_eijgenraam.py repro/out/fig1/eijgenraam"
echo "            python src/tools/plot_pendulum.py   repro/out/fig1/pendulum"
