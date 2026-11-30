#!/bin/bash
# run_validation.sh
#
# End-to-end validation of FACTORIZED_BARYON_TENSOR_DISTILLATION_SUPERB, overlapping
# factorization (specs/hier/factorized_baryon_tensors.md, version 2), on a 4^3 x 16 lattice.
# The reference is the overlapping path of the parent-lattice prototype
# PROP_AND_MATELEM_DISTILLATION_SUPERB (specs/hier/factorized_prop_overlapping.md).
#
#   1. Parent: weak-field config, Laplacian colorvecs (fingerprint s3t plus a full-vector
#      expansion), a canonical-basis colorvec file, and an edge-SVD basis
#      (EDGE_SVD_PROJECTORS_SUPERB, overlapping, full rank 6 V3 = 384).
#   2. Split with cut0 = 0, cut1 = CUT1 (default 7), frozen_width = FROZEN_WIDTH (default 3).
#      child1 contains the parent's antiperiodic link 15 -> 0. With an odd cut1, child1's
#      local time differs from parent time by an odd amount, which exercises the even-odd
#      conversion of the edge-SVD basis (and gives odd child extents). Child colorvec files are
#      exact remaps of the parent files, so child and parent runs use the same V.
#   3. Full rank (CHECK_PERAM): distillation projectors on the canonical basis
#      (Nproj = 192 per spin) and singular vectors (R = 384). Both make D_{w1<-w2} Pi equal
#      to D_{w1<-w2}, so sum_o L~ R~ must equal the prototype without projector.
#   4. Partial rank (CHECK_PERAM): Laplacian projectors (Nproj = 2, projector phase 0 1 0)
#      and singular vectors (R = 8) must equal the prototype with the same projectors.
#   5. Tensor assembly (CHECK_TENSOR) and the LEFT x RIGHT correlator (CORRELATOR) for both
#      projector types, with child BARYON_MATELEM_COLORVEC_SUPERB elementals.
#   6. Fingerprint projector file (COMPARE_INTERMEDIATES): Laplacian projectors read from
#      the fingerprint file (recomputed on the child's frozen slices) against the expanded
#      full-vector file.
#   7. Output reductions (spec version 3): spin_components = dp_upper and
#      antisymmetric_packing, checked against host recomputation (CHECK_TENSOR), against the
#      unreduced tensor (COMPARE_TENSORS, including the antisymmetry of the unreduced tensor
#      for symmetric displacements), and through the correlator (CORRELATOR, operators mapped
#      to the DeGrand-Rossi basis for the full-spin reference). A packed run with an
#      asymmetric displacement entry must abort.
#
# Only s3t colorvec files are written: writing FILEDB (MOD) colorvec files aborts with SIGFPE
# in MapObjectDisk::convertToPrivate with the tested QDPXX localbinarydb branch where
# std::streamoff is 64 bit.
#
# Usage:
#   CHROMA_BUILD=/path/to/chroma/build [FROZEN_WIDTH=3] [CUT1=7] \
#     ./tests/factorized_baryon_tensor/run_validation.sh [run_dir]
#
# The default run directory is cfgs/factorized_baryon_tensor under the repository root.
# Set MPIRUN (for example "mpirun -np 1") if the executables need an MPI launcher.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
CHROMA_BUILD="${CHROMA_BUILD:?set CHROMA_BUILD to the chroma CMake build directory}"
CHROMA_BIN="${CHROMA_BIN:-$CHROMA_BUILD/mainprogs/main/chroma}"
SPLIT_BIN="${SPLIT_BIN:-$CHROMA_BUILD/mainprogs/main/gauge_subdomain_split}"
CHECK_BIN="${CHECK_BIN:-$CHROMA_BUILD/mainprogs/tests/t_factorized_baryon_tensor}"
MPIRUN="${MPIRUN:-}"
FROZEN_WIDTH="${FROZEN_WIDTH:-3}"
CUT1="${CUT1:-7}"
CHILD_LT0=$((CUT1 + FROZEN_WIDTH))      # 2 fw + (cut1 - fw)
CHILD_LT1=$((16 - CUT1 + FROZEN_WIDTH)) # 2 fw + (16 - cut1 - fw)
T_SOURCE=5                              # in the source active region [fw, cut1-1]
RUN_DIR="${1:-$REPO_ROOT/cfgs/factorized_baryon_tensor}"

if (( FROZEN_WIDTH < 3 || T_SOURCE < FROZEN_WIDTH || T_SOURCE > CUT1 - 1 ||
      CUT1 + 2 * FROZEN_WIDTH > 15 )); then
  echo "need FROZEN_WIDTH >= 3, FROZEN_WIDTH <= $T_SOURCE < CUT1 and CUT1 + 2 FROZEN_WIDTH <= 15"
  exit 1
fi
child_lt() { if [[ $1 == 0 ]]; then echo $CHILD_LT0; else echo $CHILD_LT1; fi; }

mkdir -p "$RUN_DIR"
cd "$RUN_DIR"
rm -rf ./*.sdb ./*.mod ./*.s3t ./*.lime

run_chroma() { # $1 = input xml, $2 = log stem
  echo "== chroma $1"
  $MPIRUN "$CHROMA_BIN" -i "$1" -o "$2.out.xml" -l "$2.log.xml" > "$2.stdout" 2>&1 ||
    { echo "chroma failed, see $RUN_DIR/$2.stdout"; tail -20 "$2.stdout"; exit 1; }
}
run_check() { # $1 = input xml, $2 = log stem
  echo "== t_factorized_baryon_tensor $1"
  $MPIRUN "$CHECK_BIN" -i "$1" -o "$2.out.xml" > "$2.stdout" 2>&1 ||
    { echo "check failed, see $RUN_DIR/$2.stdout"; tail -20 "$2.stdout"; exit 1; }
  grep -E "PASS|FAIL|rel=" "$2.stdout" | head -20
}

# Shared fermion action / solver (clover, no link smearing, antiperiodic in time)
FERMACT='
          <FermionAction>
            <FermAct>CLOVER</FermAct>
            <Mass>0.1</Mass>
            <clovCoeff>1.0</clovCoeff>
            <FermState>
              <Name>SIMPLE_FERM_STATE</Name>
              <FermionBC>
                <FermBC>SIMPLE_FERMBC</FermBC>
                <boundary>1 1 1 -1</boundary>
              </FermionBC>
            </FermState>
          </FermionAction>
          <InvertParam>
            <invType>BICGSTAB_INVERTER</invType>
            <RsdBiCGStab>1.0e-12</RsdBiCGStab>
            <MaxBiCGStab>10000</MaxBiCGStab>
          </InvertParam>'

PROPAGATOR="
        <Propagator>
          <version>10</version>
          <quarkSpinType>FULL</quarkSpinType>
          <obsvP>false</obsvP>
          <numRetries>1</numRetries>
$FERMACT
        </Propagator>"

LINKSMEAR='
          <LinkSmearing>
            <LinkSmearingType>STOUT_SMEAR</LinkSmearingType>
            <link_smear_fact>0.08</link_smear_fact>
            <link_smear_num>2</link_smear_num>
            <no_smear_dir>3</no_smear_dir>
          </LinkSmearing>'

TRAILER_RNG='
<RNG><Seed><elem>11</elem><elem>11</elem><elem>11</elem><elem>0</elem></Seed></RNG>'

colorvec_elem() { # $1 = out file, $2 = num_vecs, $3 = fingerprint
  cat <<XML
    <elem>
      <Name>CREATE_COLORVECS_SUPERB</Name>
      <Frequency>1</Frequency>
      <Param>
        <num_vecs>$2</num_vecs>
        <decay_dir>3</decay_dir>
        <write_fingerprint>$3</write_fingerprint>
$LINKSMEAR
      </Param>
      <NamedObject>
        <gauge_id>default_gauge_field</gauge_id>
        <colorvec_out>$1</colorvec_out>
      </NamedObject>
    </elem>
XML
}

check_xml() { # $1 = file, $2 = mode, $3 = nrow, $4 = body
  cat > "$1" <<XML
<?xml version="1.0"?>
<FactorizedBaryonTensorCheck>
  <Mode>$2</Mode>
  <nrow>$3</nrow>
$4
</FactorizedBaryonTensorCheck>
XML
}

#---------------------------------------------------------------------------------------------
# 1. Parent config, colorvecs and edge-SVD basis
cat > parent.ini.xml <<XML
<?xml version="1.0"?>
<chroma>
<Param>
  <InlineMeasurements>
    <elem>
      <Name>QIO_WRITE_NAMED_OBJECT</Name>
      <Frequency>1</Frequency>
      <NamedObject>
        <object_id>default_gauge_field</object_id>
        <object_type>Multi1dLatticeColorMatrix</object_type>
      </NamedObject>
      <File>
        <file_name>parent.lime</file_name>
        <file_volfmt>SINGLEFILE</file_volfmt>
      </File>
    </elem>
$(colorvec_elem parent_eigs_fp.s3t 8 true)
  </InlineMeasurements>
  <nrow>4 4 4 16</nrow>
</Param>
$TRAILER_RNG
<Cfg><cfg_type>WEAK_FIELD</cfg_type><cfg_file>dummy</cfg_file></Cfg>
</chroma>
XML
run_chroma parent.ini.xml parent

check_xml basis.ini.xml MAKE_BASIS_COLORVECS "4 4 4 16" \
  "  <colorvec_file>parent_basis.s3t</colorvec_file>"
run_check basis.ini.xml basis

check_xml expand.ini.xml EXPAND_COLORVECS "4 4 4 16" "
  <colorvec_file>parent_eigs_fp.s3t</colorvec_file>
  <expanded_colorvec_file>parent_eigs_full.s3t</expanded_colorvec_file>
  <num_vecs>8</num_vecs>
  <Cfg><cfg_type>SCIDAC</cfg_type><cfg_file>parent.lime</cfg_file></Cfg>"
run_check expand.ini.xml expand

#---------------------------------------------------------------------------------------------
# 2. Split and child colorvec remaps
cat > split.ini.xml <<XML
<?xml version="1.0"?>
<gauge_subdomain_split>
  <Parent>
    <nrow>4 4 4 16</nrow>
    <Cfg><cfg_type>SCIDAC</cfg_type><cfg_file>parent.lime</cfg_file></Cfg>
  </Parent>
  <Param>
    <t_dir>3</t_dir>
    <cut0>0</cut0>
    <cut1>$CUT1</cut1>
    <frozen_width>$FROZEN_WIDTH</frozen_width>
  </Param>
  <Child0><cfg_file>child0.lime</cfg_file><volfmt>SINGLEFILE</volfmt></Child0>
  <Child1><cfg_file>child1.lime</cfg_file><volfmt>SINGLEFILE</volfmt></Child1>
  <Sidecar><file>split.sidecar.xml</file></Sidecar>
</gauge_subdomain_split>
XML
echo "== gauge_subdomain_split"
$MPIRUN "$SPLIT_BIN" -i split.ini.xml -o split.out.xml > split.stdout 2>&1 ||
  { echo "split failed"; tail -20 split.stdout; exit 1; }

for c in 0 1; do
  for kind in basis:parent_basis.s3t lap:parent_eigs_full.s3t; do
    k=${kind%%:*}; src=${kind#*:}
    check_xml remap_${k}$c.ini.xml REMAP_COLORVECS "4 4 4 $(child_lt $c)" "
  <parent_colorvec_file>$src</parent_colorvec_file>
  <child_colorvec_file>child${c}_${k}.s3t</child_colorvec_file>
  <sidecar_file>split.sidecar.xml</sidecar_file>
  <child_id>$c</child_id>"
    run_check remap_${k}$c.ini.xml remap_${k}$c
  done
done

#---------------------------------------------------------------------------------------------
# Edge-SVD basis on the parent (overlapping path, full rank)
cat > edge_svd.ini.xml <<XML
<?xml version="1.0"?>
<chroma>
<Param>
  <InlineMeasurements>
    <elem>
      <Name>EDGE_SVD_PROJECTORS_SUPERB</Name>
      <Frequency>1</Frequency>
      <Param>
        <rank>384</rank>
        <oversampling>16</oversampling>
        <power_iterations>2</power_iterations>
        <seed>11</seed>
        <overlapping_factorization>true</overlapping_factorization>
        <max_rhs>16</max_rhs>
        <decay_dir>3</decay_dir>
$PROPAGATOR
      </Param>
      <NamedObject>
        <gauge_id>default_gauge_field</gauge_id>
        <frozen_boundary_sidecar_file>split.sidecar.xml</frozen_boundary_sidecar_file>
        <frozen_boundary_child_id>0</frozen_boundary_child_id>
        <svd_basis_file>parent_edge_svd.sdb</svd_basis_file>
      </NamedObject>
    </elem>
  </InlineMeasurements>
  <nrow>4 4 4 16</nrow>
</Param>
$TRAILER_RNG
<Cfg><cfg_type>SCIDAC</cfg_type><cfg_file>parent.lime</cfg_file></Cfg>
</chroma>
XML
run_chroma edge_svd.ini.xml edge_svd

#---------------------------------------------------------------------------------------------
# Prototype (parent lattice, overlapping path) references
proto_xml() { # $1 file, $2 colorvec file, $3 nproj, $4 extra NamedObject xml, $5 peram out
  cat > "$1" <<XML
<?xml version="1.0"?>
<chroma>
<Param>
  <InlineMeasurements>
    <elem>
      <Name>PROP_AND_MATELEM_DISTILLATION_SUPERB</Name>
      <Frequency>1</Frequency>
      <Param>
        <Contractions>
          <mass_label>U0.1</mass_label>
          <num_vecs>8</num_vecs>
          <t_sources>$T_SOURCE</t_sources>
          <Nt_forward>16</Nt_forward>
          <Nt_backward>0</Nt_backward>
          <decay_dir>3</decay_dir>
          <max_rhs>8</max_rhs>
          <use_superb_format>true</use_superb_format>
          <use_device_for_contractions>false</use_device_for_contractions>
        </Contractions>
$PROPAGATOR
      </Param>
      <NamedObject>
        <gauge_id>default_gauge_field</gauge_id>
        <colorvec_files><elem>$2</elem></colorvec_files>
        <prop_op_file>$5</prop_op_file>
        <frozen_boundary_sidecar_file>split.sidecar.xml</frozen_boundary_sidecar_file>
        <frozen_boundary_child_id>0</frozen_boundary_child_id>
        <overlapping_factorization>true</overlapping_factorization>
        <num_intermediate_projectors>$3</num_intermediate_projectors>
$4
      </NamedObject>
    </elem>
  </InlineMeasurements>
  <nrow>4 4 4 16</nrow>
</Param>
$TRAILER_RNG
<Cfg><cfg_type>SCIDAC</cfg_type><cfg_file>parent.lime</cfg_file></Cfg>
</chroma>
XML
}

proto_xml proto_none.ini.xml parent_basis.s3t -1 "" proto_none.sdb
run_chroma proto_none.ini.xml proto_none
proto_xml proto_lap.ini.xml parent_eigs_full.s3t 2 \
  "        <intermediate_projector_phase>0 1 0</intermediate_projector_phase>" proto_lap.sdb
run_chroma proto_lap.ini.xml proto_lap
proto_xml proto_sv.ini.xml parent_eigs_full.s3t 8 \
  "        <projector_type>singular_vectors</projector_type>
        <svd_basis_file>parent_edge_svd.sdb</svd_basis_file>" proto_sv.sdb
run_chroma proto_sv.ini.xml proto_sv

#---------------------------------------------------------------------------------------------
# Child runs
DISPS_ASYM='
            <elem><left>0</left><middle>0</middle><right>0</right></elem>
            <elem><left>0</left><middle>1</middle><right>0</right></elem>'
DISPS_SYM='
            <elem><left>0</left><middle>0</middle><right>0</right></elem>
            <elem><left>1</left><middle>1</middle><right>1</right></elem>'

fact_elem() { # $1 side, $2 child, $3 projector_type, $4 nproj, $5 colorvec file,
              # $6 projector file, $7 tensor file ("" for none), $8 intermediate file,
              # $9 projector phase
              # optional environment: FT_SPIN (all), FT_PACK (false), FT_BLOCK (0),
              # FT_DISPS (asym | sym)
  local write_tensor=true tensor_xml="" proj_xml=""
  local disps="$DISPS_ASYM"; [[ "${FT_DISPS:-asym}" == sym ]] && disps="$DISPS_SYM"
  if [[ -z "$7" ]]; then write_tensor=false; else tensor_xml="<factorized_tensor_file>$7</factorized_tensor_file>"; fi
  if [[ "$3" == singular_vectors ]]; then
    proj_xml="<svd_basis_file>$6</svd_basis_file>"
  else
    proj_xml="<projector_colorvec_files><elem>$6</elem></projector_colorvec_files>"
  fi
  cat <<XML
    <elem>
      <Name>FACTORIZED_BARYON_TENSOR_DISTILLATION_SUPERB</Name>
      <Frequency>1</Frequency>
      <Param>
        <Contractions>
          <mass_label>U0.1</mass_label>
          <num_vecs>8</num_vecs>
          <decay_dir>3</decay_dir>
          <max_rhs>16</max_rhs>
          <use_superb_format>true</use_superb_format>
          <use_device_for_contractions>false</use_device_for_contractions>
        </Contractions>
$PROPAGATOR
        <BaryonElemental>
          <use_derivP>false</use_derivP>
          <mom_list><elem>0 0 0</elem><elem>1 0 0</elem></mom_list>
          <displacement_list>$disps
          </displacement_list>
$LINKSMEAR
        </BaryonElemental>
        <FactorizedTensor>
          <side>$1</side>
          <projector_type>$3</projector_type>
          <num_intermediate_projectors>$4</num_intermediate_projectors>
          <projector_phase>$9</projector_phase>
          <write_baryon_tensor>$write_tensor</write_baryon_tensor>
          <max_output_gb>2</max_output_gb>
          <spin_components>${FT_SPIN:-all}</spin_components>
          <antisymmetric_packing>${FT_PACK:-false}</antisymmetric_packing>
          <packing_block_size>${FT_BLOCK:-0}</packing_block_size>
        </FactorizedTensor>
      </Param>
      <NamedObject>
        <gauge_id>default_gauge_field</gauge_id>
        <colorvec_files><elem>$5</elem></colorvec_files>
        $proj_xml
        <frozen_boundary_sidecar_file>split.sidecar.xml</frozen_boundary_sidecar_file>
        <frozen_boundary_child_id>$2</frozen_boundary_child_id>
        $tensor_xml
        <factorized_intermediate_file>$8</factorized_intermediate_file>
      </NamedObject>
    </elem>
XML
}

elemental_elem() { # $1 colorvec file, $2 out file, $3 displacements (asym | sym, default asym)
  local disps="$DISPS_ASYM"; [[ "${3:-asym}" == sym ]] && disps="$DISPS_SYM"
  cat <<XML
    <elem>
      <Name>BARYON_MATELEM_COLORVEC_SUPERB</Name>
      <Frequency>1</Frequency>
      <Param>
        <use_derivP>false</use_derivP>
        <num_vecs>8</num_vecs>
        <decay_dir>3</decay_dir>
        <mom_list><elem>0 0 0</elem><elem>1 0 0</elem></mom_list>
        <displacement_list>$disps
        </displacement_list>
        <use_superb_format>true</use_superb_format>
$LINKSMEAR
      </Param>
      <NamedObject>
        <gauge_id>default_gauge_field</gauge_id>
        <colorvec_files><elem>$1</elem></colorvec_files>
        <baryon_op_file>$2</baryon_op_file>
      </NamedObject>
    </elem>
XML
}

child_run() { # $1 child id, $2 stem, $3.. inline elems (already rendered)
  local c=$1 stem=$2; shift 2
  cat > $stem.ini.xml <<XML
<?xml version="1.0"?>
<chroma>
<Param>
  <InlineMeasurements>
$*
  </InlineMeasurements>
  <nrow>4 4 4 $(child_lt $c)</nrow>
</Param>
$TRAILER_RNG
<Cfg><cfg_type>SCIDAC</cfg_type><cfg_file>child$c.lime</cfg_file></Cfg>
</chroma>
XML
  run_chroma $stem.ini.xml $stem
}

for c in 0 1; do
  side=RIGHT; [[ $c == 1 ]] && side=LEFT
  s=$(echo $side | tr A-Z a-z)
  child_run $c full_$s$c \
    "$(fact_elem $side $c distillation_vecs 192 child${c}_basis.s3t parent_basis.s3t "" ${s}_full_dist.sdb "0 0 0")" \
    "$(fact_elem $side $c singular_vectors 384 child${c}_basis.s3t parent_edge_svd.sdb "" ${s}_full_sv.sdb "0 0 0")"
  child_run $c part_$s$c \
    "$(elemental_elem child${c}_lap.s3t child${c}_baryon.sdb)" \
    "$(fact_elem $side $c distillation_vecs 2 child${c}_lap.s3t parent_eigs_full.s3t ${s}_tensor_lap.sdb ${s}_inter_lap.sdb "0 1 0")" \
    "$(fact_elem $side $c distillation_vecs 2 child${c}_lap.s3t parent_eigs_fp.s3t "" ${s}_inter_lap_fp.sdb "0 1 0")" \
    "$(fact_elem $side $c singular_vectors 8 child${c}_lap.s3t parent_edge_svd.sdb ${s}_tensor_sv.sdb ${s}_inter_sv.sdb "0 0 0")"
  # Output reductions (M = 16 for both projector types)
  child_run $c red_$s$c \
    "$(elemental_elem child${c}_lap.s3t child${c}_baryon_sym.sdb sym)" \
    "$(FT_SPIN=dp_upper fact_elem $side $c distillation_vecs 2 child${c}_lap.s3t parent_eigs_full.s3t ${s}_tensor_lap_up.sdb ${s}_inter_lap_up.sdb "0 1 0")" \
    "$(FT_DISPS=sym fact_elem $side $c distillation_vecs 2 child${c}_lap.s3t parent_eigs_full.s3t ${s}_tensor_lap_sym.sdb ${s}_inter_lap_sym.sdb "0 1 0")" \
    "$(FT_DISPS=sym FT_SPIN=dp_upper FT_PACK=true FT_BLOCK=4 fact_elem $side $c distillation_vecs 2 child${c}_lap.s3t parent_eigs_full.s3t ${s}_tensor_lap_pk.sdb ${s}_inter_lap_pk.sdb "0 1 0")" \
    "$(FT_DISPS=sym FT_PACK=true fact_elem $side $c distillation_vecs 2 child${c}_lap.s3t parent_eigs_full.s3t ${s}_tensor_lap_pkall.sdb ${s}_inter_lap_pkall.sdb "0 1 0")" \
    "$(FT_DISPS=sym FT_SPIN=dp_upper FT_PACK=true FT_BLOCK=4 fact_elem $side $c singular_vectors 8 child${c}_lap.s3t parent_edge_svd.sdb ${s}_tensor_sv_pk.sdb ${s}_inter_sv_pk.sdb "0 0 0")"
done

# Enforcement of requirement R2: packing with an asymmetric displacement entry must abort
cat > neg_pack.ini.xml <<XML
<?xml version="1.0"?>
<chroma>
<Param>
  <InlineMeasurements>
$(FT_SPIN=dp_upper FT_PACK=true fact_elem LEFT 1 distillation_vecs 2 child1_lap.s3t parent_eigs_full.s3t left_tensor_neg.sdb left_inter_neg.sdb "0 1 0")
  </InlineMeasurements>
  <nrow>4 4 4 $(child_lt 1)</nrow>
</Param>
$TRAILER_RNG
<Cfg><cfg_type>SCIDAC</cfg_type><cfg_file>child1.lime</cfg_file></Cfg>
</chroma>
XML
echo "== chroma neg_pack.ini.xml (must abort)"
if $MPIRUN "$CHROMA_BIN" -i neg_pack.ini.xml -o neg_pack.out.xml -l neg_pack.log.xml \
     > neg_pack.stdout 2>&1; then
  echo "packed run with an asymmetric displacement did not abort"; exit 1
fi
grep -q "antisymmetric_packing needs left = middle = right" neg_pack.stdout ||
  { echo "packed run aborted for an unexpected reason, see $RUN_DIR/neg_pack.stdout"; exit 1; }
echo "   aborted as required: $(grep -o 'antisymmetric_packing needs[^;]*' neg_pack.stdout | head -1)"

#---------------------------------------------------------------------------------------------
# Checks
peram_check() { # $1 stem, $2 left, $3 right, $4 reference, $5 tolerance
  check_xml $1.ini.xml CHECK_PERAM "4 4 4 $CHILD_LT1" "
  <left_intermediate_file>$2</left_intermediate_file>
  <right_intermediate_file>$3</right_intermediate_file>
  <reference_peram_file>$4</reference_peram_file>
  <t_sources>$T_SOURCE</t_sources>
  <tolerance>$5</tolerance>"
  run_check $1.ini.xml $1
}
peram_check check_full_dist left_full_dist.sdb right_full_dist.sdb proto_none.sdb 1e-8
peram_check check_full_sv left_full_sv.sdb right_full_sv.sdb proto_none.sdb 1e-8
peram_check check_part_lap left_inter_lap.sdb right_inter_lap.sdb proto_lap.sdb 1e-8
peram_check check_part_sv left_inter_sv.sdb right_inter_sv.sdb proto_sv.sdb 1e-8

for p in lap sv; do
  for s in left right; do
    c=0; [[ $s == left ]] && c=1
    check_xml check_tensor_${s}_$p.ini.xml CHECK_TENSOR "4 4 4 $CHILD_LT1" "
  <intermediate_file>${s}_inter_$p.sdb</intermediate_file>
  <elemental_file>child${c}_baryon.sdb</elemental_file>
  <tensor_file>${s}_tensor_$p.sdb</tensor_file>
  <tolerance>1e-10</tolerance>"
    run_check check_tensor_${s}_$p.ini.xml check_tensor_${s}_$p
  done
  check_xml check_corr_$p.ini.xml CORRELATOR "4 4 4 $CHILD_LT1" "
  <left_tensor_file>left_tensor_$p.sdb</left_tensor_file>
  <right_tensor_file>right_tensor_$p.sdb</right_tensor_file>
  <left_intermediate_file>left_inter_$p.sdb</left_intermediate_file>
  <right_intermediate_file>right_inter_$p.sdb</right_intermediate_file>
  <left_elemental_file>child1_baryon.sdb</left_elemental_file>
  <right_elemental_file>child0_baryon.sdb</right_elemental_file>
  <tolerance>1e-10</tolerance>"
  run_check check_corr_$p.ini.xml check_corr_$p
done

# Output reductions
for s in left right; do
  c=0; [[ $s == left ]] && c=1
  for v in lap_up:child${c}_baryon.sdb lap_sym:child${c}_baryon_sym.sdb \
           lap_pk:child${c}_baryon_sym.sdb lap_pkall:child${c}_baryon_sym.sdb \
           sv_pk:child${c}_baryon_sym.sdb; do
    p=${v%%:*}; elem=${v#*:}
    check_xml check_tensor_${s}_$p.ini.xml CHECK_TENSOR "4 4 4 $CHILD_LT1" "
  <intermediate_file>${s}_inter_$p.sdb</intermediate_file>
  <elemental_file>$elem</elemental_file>
  <tensor_file>${s}_tensor_$p.sdb</tensor_file>
  <tolerance>1e-10</tolerance>"
    run_check check_tensor_${s}_$p.ini.xml check_tensor_${s}_$p
  done
  for v in lap:lap_up:false lap_sym:lap_pk:true lap_sym:lap_pkall:false; do
    a=${v%%:*}; rest=${v#*:}; b=${rest%%:*}; anti=${rest#*:}
    check_xml cmp_${s}_${a}_$b.ini.xml COMPARE_TENSORS "4 4 4 $CHILD_LT1" "
  <file_a>${s}_tensor_$a.sdb</file_a>
  <file_b>${s}_tensor_$b.sdb</file_b>
  <check_antisymmetry>$anti</check_antisymmetry>
  <tolerance>1e-10</tolerance>"
    run_check cmp_${s}_${a}_$b.ini.xml cmp_${s}_${a}_$b
  done
done
for v in lap_up:child1_baryon.sdb:child0_baryon.sdb lap_pk:child1_baryon_sym.sdb:child0_baryon_sym.sdb \
         lap_pkall:child1_baryon_sym.sdb:child0_baryon_sym.sdb sv_pk:child1_baryon_sym.sdb:child0_baryon_sym.sdb; do
  p=${v%%:*}; rest=${v#*:}; el=${rest%%:*}; er=${rest#*:}
  check_xml check_corr_$p.ini.xml CORRELATOR "4 4 4 $CHILD_LT1" "
  <left_tensor_file>left_tensor_$p.sdb</left_tensor_file>
  <right_tensor_file>right_tensor_$p.sdb</right_tensor_file>
  <left_intermediate_file>left_inter_$p.sdb</left_intermediate_file>
  <right_intermediate_file>right_inter_$p.sdb</right_intermediate_file>
  <left_elemental_file>$el</left_elemental_file>
  <right_elemental_file>$er</right_elemental_file>
  <tolerance>1e-10</tolerance>"
  run_check check_corr_$p.ini.xml check_corr_$p
done
echo "== tensor file sizes (LEFT): unreduced vs reduced"
ls -l left_tensor_lap_sym.sdb left_tensor_lap_up.sdb left_tensor_lap_pkall.sdb left_tensor_lap_pk.sdb |
  awk '{print "   " $5 "  " $9}'

for s in left right; do
  check_xml check_fp_$s.ini.xml COMPARE_INTERMEDIATES "4 4 4 $CHILD_LT1" "
  <file_a>${s}_inter_lap.sdb</file_a>
  <file_b>${s}_inter_lap_fp.sdb</file_b>
  <tolerance>1e-5</tolerance>"
  run_check check_fp_$s.ini.xml check_fp_$s
done

echo "All factorized baryon tensor validation steps passed (outputs in $RUN_DIR)"
