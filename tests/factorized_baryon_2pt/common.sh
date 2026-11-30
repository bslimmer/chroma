# Shared XML snippets for the factorized_baryon_2pt tests (sourced by the run_*.sh scripts)

# Built-in nucleon (rows 1, 2) and a random upper-component custom operator (row 1)
OPERATORS_UPPER='
  <operators>
    <elem>
      <name>NucleonMG1g1MxD0J0S</name>
      <rows>1 2</rows>
    </elem>
    <elem>
      <name>test_upper</name>
      <rows>1</rows>
      <norm_re>0.5</norm_re><norm_im>0.25</norm_im>
      <spin_tensor>
        <elem>
          <row>1</row>
          <entries>
            <elem>0 0 1 0.3 -0.7</elem>
            <elem>1 0 1 1.1 0.2</elem>
            <elem>0 1 0 -0.4 0.9</elem>
            <elem>1 1 0 0.6 0.5</elem>
            <elem>1 0 0 -1.3 0.1</elem>
          </entries>
        </elem>
      </spin_tensor>
    </elem>
  </operators>'

# An operator with a lower Dirac-Pauli component (index 2): must abort on dp_upper tensors
OPERATORS_LOWER='
  <operators>
    <elem>
      <name>test_lower</name>
      <rows>1</rows>
      <spin_tensor>
        <elem><row>1</row><entries><elem>0 1 2 1.0 0.0</elem></entries></elem>
      </spin_tensor>
    </elem>
  </operators>'

# Reference rotation for momentum 1 0 0 (any unitary works for the self-consistency checks;
# production values must come from redstar/adat)
ROTATIONS='
  <helicity_rotations>
    <elem>
      <mom>1 0 0</mom>
      <D_re>0.7071067811865476 -0.7071067811865476 0.7071067811865476 0.7071067811865476</D_re>
      <D_im>0 0 0 0</D_im>
    </elem>
  </helicity_rotations>'

# contract_xml OUT_XML LEFT RIGHT OUTPUT MODE [extra xml]
contract_xml() {
  cat > "$1" <<XML
<?xml version="1.0"?>
<FactorizedBaryon2pt>
  <Mode>CONTRACT</Mode>
  <left_file>$2</left_file>
  <right_file>$3</right_file>
  <output_file>$4</output_file>
  <cfg>1</cfg>
  <ensemble>test</ensemble>
  <exchange_mode>$5</exchange_mode>
  <operator_pairs>all</operator_pairs>
  <momenta>
$MOMENTA
  </momenta>
$ROTATIONS
${OPS:-$OPERATORS_UPPER}
${6:-}
</FactorizedBaryon2pt>
XML
}

# compare_xml OUT_XML FILE_A FILE_B
compare_xml() {
  cat > "$1" <<XML
<?xml version="1.0"?>
<FactorizedBaryon2pt>
  <Mode>COMPARE</Mode>
  <file_a>$2</file_a>
  <file_b>$3</file_b>
  <tolerance>${TOL:-1e-10}</tolerance>
</FactorizedBaryon2pt>
XML
}

run_bin() { # $1 = input xml, $2 = log stem; fails the script on a nonzero exit
  echo "== factorized_baryon_2pt $1"
  $MPIRUN "$BIN" -i "$1" -o "$2.out.xml" > "$2.stdout" 2>&1 ||
    { echo "FAILED, see $PWD/$2.stdout"; tail -20 "$2.stdout"; exit 1; }
  grep -E "COMPARE|PASS|FAIL|R1 residual" "$2.stdout" | grep -v "^factorized_baryon_2pt: PASS" | head -5 || true
}

run_bin_fail() { # $1 = input xml, $2 = log stem, $3 = expected message: must fail with it
  echo "== factorized_baryon_2pt $1 (must fail)"
  if $MPIRUN "$BIN" -i "$1" -o "$2.out.xml" > "$2.stdout" 2>&1; then
    echo "did not fail as required"; exit 1
  fi
  grep -q "$3" "$2.stdout" || { echo "failed without the expected message '$3'"; tail -5 "$2.stdout"; exit 1; }
  echo "   failed as required: $(grep -o "$3[^;]*" "$2.stdout" | head -1)"
}

compare() { # $1 = name, $2 = file a, $3 = file b
  compare_xml "cmp_$1.xml" "$2" "$3"
  run_bin "cmp_$1.xml" "cmp_$1"
}
