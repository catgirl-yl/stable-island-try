#!/usr/bin/env bash
set -euo pipefail

DIR="$(cd "$(dirname "$0")" && pwd)"
export CONDA_PREFIX="/Users/blackfruithouse/miniforge3/envs/g4"
set +u
for f in "$CONDA_PREFIX"/etc/conda/activate.d/*.sh; do
  [ -r "$f" ] && source "$f"
done
set -u
export DYLD_LIBRARY_PATH="$CONDA_PREFIX/lib:${DYLD_LIBRARY_PATH:-}"

BIN="$DIR/build/she_sim"
OUT="$DIR/results"
mkdir -p "$OUT"

echo "=== 1. Beam benchmark: 50Ti + natTi(2.1um) + 244PuO2(0.45 mg/cm2) + He(0.6 Torr) ==="
"$BIN" --mode beam --target 244Pu --beam-energy 285.0 --ti-um 2.1 --target-mgcm2 0.45 --he-torr 0.6 --events 3000 --seed 101 --out "$OUT/beam_50Ti_244Pu.csv"

echo "=== 2. Beam target E120: 50Ti + natTi(2.1um) + 249Cf2O3(0.45 mg/cm2) + He(0.6 Torr) ==="
"$BIN" --mode beam --target 249Cf --beam-energy 300.0 --ti-um 2.1 --target-mgcm2 0.45 --he-torr 0.6 --events 3000 --seed 202 --out "$OUT/beam_50Ti_249Cf.csv"

echo "=== 3. Recoil implantation: 296_120 (45 MeV) into Si DSSD ==="
"$BIN" --mode recoil --target 249Cf --recoil-energy 45.0 --dead-layer-um 0.05 --events 3000 --seed 303 --out "$OUT/recoil_296_120.csv"

echo "=== 4. Alpha detection (11.4 MeV) at 5.0 um depth in DSSD + Box array ==="
"$BIN" --mode alpha --alpha-energy 11.4 --impl-depth-um 5.0 --dead-layer-um 0.05 --events 20000 --seed 404 --out "$OUT/alpha_11p4MeV_dssd.csv"

echo "=== 5. Calibration: Real G4RadioactiveDecayPhysics of 241Am inside DSSD ==="
"$BIN" --mode calib --impl-depth-um 5.0 --dead-layer-um 0.05 --events 5000 --seed 505 --out "$OUT/calib_241Am.csv"
