#!/bin/bash
# run_validation.sh
#
# factorized_baryon_2pt on real tensors: the LEFT / RIGHT files written by
# tests/factorized_baryon_tensor/run_validation.sh (4^3 x 16, clover, overlapping factorization,
# momenta 0 0 0 and 1 0 0). Run that script first; this one only reads its tensor files.
#
#   1. Reference: lap_sym (all spins, unpacked) with exchange_mode = explicit, i.e. the checker's
#      CORRELATOR contraction (which the tensor validation compared with tau~ from the
#      intermediates) with the built-in nucleon (rows 1, 2) and a custom upper-component
#      operator, all channel pairs.
#   2. Same tensors with the folded kernel.
#   3. lap_pkall (all spins, packed), lap_up (dp_upper, unpacked) and lap_pk (dp_upper, packed,
#      Bo = 4) with the folded kernel against the reference. The dp_upper cases check requirement
#      R1 numerically with chroma's DiracToDRMat: the nucleon and the custom operator use only upper
#      Dirac-Pauli components, so the reduced tensors must give the same correlators.
#   4. sv_pk (singular-vector projectors, dp_upper, packed): folded against explicit.
#   5. .dat export of the reference channel set.
#
# Usage:
#   CHROMA_BUILD=/path/to/chroma/build ./tests/factorized_baryon_2pt/run_validation.sh \
#     [tensor_dir] [run_dir]
# tensor_dir defaults to cfgs/factorized_baryon_tensor (the tensor validation's run directory).
# Set MPIRUN (for example "mpirun -np 1") if the executables need an MPI launcher.

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
CHROMA_BUILD="${CHROMA_BUILD:?set CHROMA_BUILD to the chroma CMake build directory}"
BIN="${BIN:-$CHROMA_BUILD/mainprogs/main/factorized_baryon_2pt}"
MPIRUN="${MPIRUN:-}"
TENSOR_DIR="$(cd "${1:-$REPO_ROOT/cfgs/factorized_baryon_tensor}" && pwd)"
RUN_DIR="${2:-$REPO_ROOT/cfgs/factorized_baryon_2pt_validation}"
source "$SCRIPT_DIR/common.sh"

for f in left_tensor_lap_sym right_tensor_lap_sym left_tensor_lap_pkall right_tensor_lap_pkall \
	 left_tensor_lap_up right_tensor_lap_up left_tensor_lap_pk right_tensor_lap_pk \
	 left_tensor_sv_pk right_tensor_sv_pk; do
  [[ -f "$TENSOR_DIR/$f.sdb" ]] ||
    { echo "missing $TENSOR_DIR/$f.sdb: run tests/factorized_baryon_tensor/run_validation.sh first"; exit 1; }
done

mkdir -p "$RUN_DIR"
cd "$RUN_DIR"
rm -rf ./*.sdb ./dat_*

MOMENTA='    <elem><mom>0 0 0</mom></elem>
    <elem><mom>1 0 0</mom></elem>'
T="$TENSOR_DIR"

contract_xml c_ref.xml "$T/left_tensor_lap_sym.sdb" "$T/right_tensor_lap_sym.sdb" corr_ref.sdb explicit
run_bin c_ref.xml c_ref
for v in lap_sym lap_pkall lap_up lap_pk; do
  contract_xml c_$v.xml "$T/left_tensor_$v.sdb" "$T/right_tensor_$v.sdb" corr_$v.sdb folded
  run_bin c_$v.xml c_$v
  compare $v corr_ref.sdb corr_$v.sdb
done

contract_xml c_sv_explicit.xml "$T/left_tensor_sv_pk.sdb" "$T/right_tensor_sv_pk.sdb" corr_sv_explicit.sdb explicit
run_bin c_sv_explicit.xml c_sv_explicit
contract_xml c_sv.xml "$T/left_tensor_sv_pk.sdb" "$T/right_tensor_sv_pk.sdb" corr_sv.sdb folded
run_bin c_sv.xml c_sv
compare sv corr_sv_explicit.sdb corr_sv.sdb

contract_xml c_dat.xml "$T/left_tensor_lap_pk.sdb" "$T/right_tensor_lap_pk.sdb" corr_dat.sdb folded \
  "  <dat_mode>both</dat_mode><dat_dir>dat_validation</dat_dir>"
run_bin c_dat.xml c_dat
ls dat_validation/NucleonMG1g1MxD0J0S_r1__NucleonMG1g1MxD0J0S_r1/ | head -20

echo "run_validation.sh: all checks passed"
