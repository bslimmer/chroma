#!/bin/bash
# run_synthetic.sh
#
# Lattice-free tests of factorized_baryon_2pt (specs/hier/factorized_baryon_2pt_contraction.md):
#
#   0. t_factorized_baryon_2pt_kernel: packing round trip, folded vs explicit kernel, R1 mapping
#   1. SYNTHETIC_TENSORS writes random totally antisymmetric LEFT / RIGHT files with the tensor
#      measurement's layout and metadata, from the same random full-spin tensors in five layouts:
#      all spins unpacked (Bo = M), all spins packed (Bo = 2, Bo = 1), dp_upper unpacked and
#      dp_upper packed (Bo = 2). A displaced entry is stored before the undisplaced one.
#   2. Reference: all spins, unpacked, exchange_mode = explicit (direct minus exchange, as the
#      checker's CORRELATOR). Every other layout with the folded kernel must agree (and dp_upper
#      explicit, and a run forced into many chunks by a tiny memory budget). Operators: the
#      built-in nucleon (rows 1, 2) and a custom upper-component operator, all channel pairs,
#      momenta 0 0 0, 0 0 1 and 1 0 0 (with a helicity rotation table entry).
#   3. .dat export (per_source and source_avg), checked for the header and the zero pattern.
#   4. Negative tests: an operator with a lower component on dp_upper tensors, a LEFT/RIGHT pair
#      with different spin components, and a momentum without a rotation table entry must abort.
#
# Usage:
#   CHROMA_BUILD=/path/to/chroma/build ./tests/factorized_baryon_2pt/run_synthetic.sh [run_dir]
# Set MPIRUN (for example "mpirun -np 1") if the executables need an MPI launcher.

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
CHROMA_BUILD="${CHROMA_BUILD:?set CHROMA_BUILD to the chroma CMake build directory}"
BIN="${BIN:-$CHROMA_BUILD/mainprogs/main/factorized_baryon_2pt}"
KERNEL_BIN="${KERNEL_BIN:-$CHROMA_BUILD/mainprogs/tests/t_factorized_baryon_2pt_kernel}"
MPIRUN="${MPIRUN:-}"
RUN_DIR="${1:-$REPO_ROOT/cfgs/factorized_baryon_2pt_synthetic}"
source "$SCRIPT_DIR/common.sh"

mkdir -p "$RUN_DIR"
cd "$RUN_DIR"
rm -rf ./*.sdb ./dat_*

echo "== t_factorized_baryon_2pt_kernel"
$MPIRUN "$KERNEL_BIN" > kernel.stdout 2>&1 || { cat kernel.stdout; exit 1; }
tail -1 kernel.stdout

M=4
LT=16
SINK="9 10 11 12 13"
SOURCE="2 3 4 5 6"
MOMENTA='    <elem><mom>0 0 0</mom></elem>
    <elem><mom>0 0 1</mom></elem>
    <elem><mom>1 0 0</mom></elem>'

synthetic() { # $1 tag, $2 spin_components, $3 packing block size
  cat > syn_$1.xml <<XML
<?xml version="1.0"?>
<FactorizedBaryon2pt>
  <Mode>SYNTHETIC_TENSORS</Mode>
  <left_file>left_$1.sdb</left_file>
  <right_file>right_$1.sdb</right_file>
  <M>$M</M>
  <Lt>$LT</Lt>
  <packing_block_size>$3</packing_block_size>
  <spin_components>$2</spin_components>
  <seed>11</seed>
  <sink_slices>$SINK</sink_slices>
  <source_slices>$SOURCE</source_slices>
  <moms><elem>0 0 0</elem><elem>1 0 0</elem><elem>0 0 1</elem></moms>
</FactorizedBaryon2pt>
XML
  run_bin syn_$1.xml syn_$1
}

synthetic all all $M
synthetic all_b2 all 2
synthetic all_b1 all 1
synthetic up dp_upper $M
synthetic up_b2 dp_upper 2

contract_xml c_ref.xml left_all.sdb right_all.sdb corr_ref.sdb explicit
run_bin c_ref.xml c_ref
for v in all all_b2 all_b1 up up_b2; do
  contract_xml c_$v.xml left_$v.sdb right_$v.sdb corr_$v.sdb folded
  run_bin c_$v.xml c_$v
  compare $v corr_ref.sdb corr_$v.sdb
done
contract_xml c_up_b2_explicit.xml left_up_b2.sdb right_up_b2.sdb corr_up_b2_explicit.sdb explicit
run_bin c_up_b2_explicit.xml c_up_b2_explicit
compare up_b2_explicit corr_ref.sdb corr_up_b2_explicit.sdb
contract_xml c_chunks.xml left_all_b1.sdb right_all_b1.sdb corr_chunks.sdb folded \
  "  <max_memory_gb>0.00001</max_memory_gb>"
run_bin c_chunks.xml c_chunks
grep -q "chunk(s) of up to 1 block" c_chunks.stdout || { echo "chunking not exercised"; exit 1; }
compare chunks corr_ref.sdb corr_chunks.sdb

# .dat export
contract_xml c_dat.xml left_all_b2.sdb right_all_b2.sdb corr_dat.sdb folded \
  "  <dat_mode>both</dat_mode><dat_dir>dat_test</dat_dir><source_slices>3 5</source_slices>"
run_bin c_dat.xml c_dat
f=dat_test/NucleonMG1g1MxD0J0S_r1__NucleonMG1g1MxD0J0S_r1/tsrc3/corr~0~0~0~0~0~0~0~0~1~0~0~1_1.dat
[[ -f $f ]] || { echo "missing $f"; exit 1; }
head -1 $f | grep -qx "1 $LT 1 0 1" || { echo "bad header in $f"; exit 1; }
# tsrc 3, sink slices 9..13 -> separations 6..10 nonzero, everything else exactly zero
awk -v s=6 -v e=10 'NR>1 { nz = ($2 != 0 || $3 != 0); inside = ($1 >= s && $1 <= e);
     if (nz != inside) { print "bad zero pattern at " $1; exit 1 } }' $f
avg=dat_test/NucleonMG1g1MxD0J0S_r1__NucleonMG1g1MxD0J0S_r1/src_avg/corr~0~0~0~0~0~0~0~0~1~0~0~1_1.dat
cnt=dat_test/NucleonMG1g1MxD0J0S_r1__NucleonMG1g1MxD0J0S_r1/src_avg/counts~0~0~0~0~0~0~0~0~1~0~0~1_1.txt
[[ -f $avg && -f $cnt ]] || { echo "missing source-averaged output"; exit 1; }
# separation 6 is reached by both sources (3 -> 9, 5 -> 11)
awk '$1 == 6 && $2 != 2 { print "expected two sources at separation 6"; exit 1 }' $cnt
echo "   .dat export: header, zero pattern and source counts as expected"

# Negative tests
OPS="$OPERATORS_LOWER" contract_xml c_neg_r1.xml left_up.sdb right_up.sdb corr_neg.sdb folded
run_bin_fail c_neg_r1.xml c_neg_r1 "outside the stored basis"
contract_xml c_neg_pair.xml left_all.sdb right_up.sdb corr_neg.sdb folded
run_bin_fail c_neg_pair.xml c_neg_pair "LEFT/RIGHT mismatch"
MOMENTA='    <elem><mom>0 0 -1</mom></elem>' contract_xml c_neg_rot.xml left_all.sdb right_all.sdb corr_neg.sdb folded
run_bin_fail c_neg_rot.xml c_neg_rot "needs a helicity_rotations entry"

echo "run_synthetic.sh: all checks passed"
