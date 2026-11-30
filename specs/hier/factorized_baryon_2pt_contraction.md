# Factorized Baryon Two-Point Contraction Spec

Status: version 1, 2026-11-27 (revision 3: implemented; output order `psoc`
with explicit channels). Implementation: `mainprogs/main/factorized_baryon_2pt.cc`,
kernel `lib/util/ferm/factorized_baryon_2pt.h`, see "Implementation Status". Items marked
**[DECIDED]** are settled; items marked **[PROVISIONAL]** are first-version
choices that can still change; **[TO VERIFY]** marks facts read off one example
file or derived on paper that the implementation must confirm.

References:
- tensor measurement: `specs/hier/factorized_baryon_tensors.md` (version 3;
  format, spin reduction `B`, requirements R1/R2, block layout)
- checker: `mainprogs/tests/t_factorized_baryon_tensor.cc` (`CORRELATOR` mode,
  tensor reader and unpacker `FactorizedDistillation::BlockPacking`)
- Edwards et al., arXiv:1104.5152 (operator naming Eq. 13, App. A, Tables V,
  VI, VIII)
- Chen, Edwards, Mao, PASC'23 (redstar / Hadron library)
- example redstar output (stitched factorized prototype, parent 32^3x64,
  `t_origin = 20`, `mom 0 0 1`, operator `NucleonMG1g1MxD0J0S_J1o2_H1o2D4E1`)
  and its `dbutil get` output `corr000000001001_parent_1090_c0-70_c1-50.dat`

## Resolved Decisions

1. **Scope [DECIDED].** One program contracts one LEFT tensor file with one
   RIGHT tensor file into nucleon two-point correlators. It does not know or
   care whether either file is a single-child tensor or an average over
   children; averaging is a separate tool. Because the correlator is linear in
   LEFT and in RIGHT, the result for averaged inputs is the average of the
   correlators.
2. **Form [DECIDED].** A Chroma mainprog next to `t_factorized_baryon_tensor`,
   reusing its reader, metadata parsing and `BlockPacking`.
3. **Operators [DECIDED].** Operator spin tensors come from the input XML.
   `NucleonMG1g1MxD0J0S` (rest frame and helicity-1/2 in flight) is built in.
   The run aborts if an operator needs spin components the files dropped.
4. **Momenta [DECIDED].** Version 1 covers zero and nonzero momentum, with
   displacement 0 only. Both rows of each irrep are written separately.
5. **Time output [DECIDED, revision 2].** The full matrix `C(t', t)` over all
   written sink slices of LEFT and all written source slices of RIGHT, instead
   of one fixed source. The tensors already cover every active slice, and the
   GEMM evaluation makes all pairs cost about as much as one source.
   Fixed-source and source-averaged correlators are derived views of the
   matrix (see "Output Format").
6. **Algorithm [DECIDED].** Contract directly on the packed blocks, with the
   exchange term and the slot permutations folded into a small spin kernel
   (see "Contraction"). Single node first.
7. **Output [DECIDED, revision 2].** Our own format, not redstar keys: one
   SUPERB storage tensor with the full matrix, plus optional direct export of
   ensem `.dat` files in the layout `dbutil get` produces, so the analysis
   scripts work without redstar keys, adat or `dbutil`.

## Goal

Given LEFT (sink side, `t'`) and RIGHT (source side, `t`) from the tensor
measurement, compute for each operator pair, row, momentum and phasing

```text
C(t', t) = sum_{ijk} Lc_{ijk}(t') [ Rc_{ijk}(t) - Rc_{ikj}(t) ]
Lc_{ijk}(t') = sum_{PQR} S^snk_{PQR} LEFT_{(i,P)(j,Q)(k,R)}(t')
Rc_{ijk}(t)  = sum_{PQR} conj(S^src_{PQR}) RIGHT_{(i,P)(j,Q)(k,R)}(t)
```

(tensor spec, "Downstream Contraction") for all `(t', t)`, with redstar's normalization and
phase after a one-time calibration.

## Operators

### Slot and flavor convention [DECIDED]

The tensor files treat the three quark slots identically (mass-degenerate
quarks, one elemental). Flavor enters only through the spin tensor and the
exchange term. Convention: slot 1 is the `d` quark, slots 2 and 3 are the two
`u` quarks; the exchange term swaps slots 2 and 3 (as in the checker's
`CORRELATOR` mode).

### Stored spin basis

For `spin_components = dp_upper` the stored spin index `a = 0, 1` is the
Dirac-Pauli upper component (DP index 1 = `(rho+, s+)`, 2 = `(rho+, s-)`,
1104.5152 Table V), via `B = columns 0, 1 of DiracToDRMat()` (tensor spec,
"Spin components"). Operator tensors are therefore written directly in the
two-component DP spin basis. For `spin_components = all` the stored basis is
DR, and the program maps a DP tensor to DR with `U = DiracToDRMat()`:

```text
S^DR_{P'Q'R'} = sum_{PQR} S^DP_{PQR} conj(U[P'][P]) conj(U[Q'][Q]) conj(U[R'][R])
```

The program reads `B` from each file's metadata, never assumes it.

### `NucleonMG1g1MxD0J0S` at rest (`G1g`)

Name decoding (1104.5152 Eq. 13): flavor `N_M`, Dirac spin `(1/2+)` embedding 1
with mixed symmetry, no derivative, overall symmetric. Embedding 1 has all three
quarks in rho-spin `+`, i.e. Dirac-Pauli upper components only, so R1 holds for
`dp_upper`; no derivative means displacement 0 only, so R2 holds and packed
tensors are valid.

With upper components only, the octet spin-1/2 overall-symmetric combination
has a single embedding (Table VIII, `(8,2)`, `N_nonrel = 1`): colour `eps` and
Grassmann signs make the two `u` spins symmetric (spin 1), and `1 x 1/2`
contains `1/2` once. The operator is therefore, up to one complex factor,
`eps_abc (u_a^T i sigma_2 d_b) u_c^{m}`. In slot order (d, u, u):

```text
S^{G1g, row r}_{PQR} = c_op (i sigma_2)_{QP} delta_{R, m(r)}        P, Q, R in {0 = s+, 1 = s-}
m(1) = s+,  m(2) = s-                                               [TO VERIFY row mapping]
(i sigma_2) = [[0, 1], [-1, 0]]
```

Reordering `u d u -> d u u` costs no sign (Grassmann `-1` times `eps` `-1`).
Only the part symmetric in slots 2 and 3 contributes. `c_op` is the overall
factor fixed by the calibration. Expected redstar name
`NucleonMG1g1MxD0J0S_J1o2_G1g1` **[TO VERIFY]** (no rest-frame file seen yet).

Source operator: `psibar` on upper DP components with `gamma_4 = +1` there, so
`S^src = S^snk` as a tensor; the contraction formula applies the conjugate.

### `NucleonMG1g1MxD0J0S` in flight (helicity 1/2)

For momentum `p != 0` redstar uses helicity operators subduced into the
little-group irrep, e.g. `NucleonMG1g1MxD0J0S_J1o2_H1o2D4E1` for
`mom_class 1 0 0` (seen in the example file). With no derivatives, the only
spatial structure is the distillation smearing (scalar), so the helicity
operator is the rest-frame spin structure rotated:

```text
S^{lambda}_{PQR}(p) = c_op (i sigma_2)_{QP} [D^{1/2}(R_p)]_{R, lambda}
```

where `R_p` is redstar's reference rotation for the direction of `p`. Rotating
only the free spin is exact because the `(Q,P)` pair is a spin singlet. The
subduction of `|lambda| = 1/2` into the two-dimensional irrep maps row 1 to
`lambda = +1/2` and row 2 to `lambda = -1/2` up to phases **[TO VERIFY]**.

- `p` along `+z` (the example, `mom 0 0 1`): `R_p` = identity, so the tensor
  equals the rest-frame one with `m = lambda`. **[TO VERIFY]** against the
  example file.
- Other directions: `R_p` (Euler angles) and the subduction phases come from
  redstar/adat's helicity tables **[PROVISIONAL]**: given as a small table in
  the input XML (copied once from adat), so the program does not link adat.
  Each momentum class gets its own redstar check.
- For diagonal correlators (same operator and row at sink and source) phases of
  `S` cancel; only `|c_op|` and the choice of axis matter, and for the
  nucleon ground state even the axis drops out (both helicities have equal
  overlap by parity). Exact agreement with redstar at every `t'` still needs
  the right `R_p`, because excited and opposite-parity contributions in flight
  can depend on the helicity.

### Custom operators

An operator can also be given explicitly as a list of nonzero entries
`(P, Q, R, re, im)` in the DP basis, slot order (d, u, u), per row. The program
checks R1: an entry with any lower component (DP index 3 or 4) requires
`spin_components = all` in both files, else abort.

## Inputs and Checks

Two tensor files, `format_version` 3, `factorization = overlapping`:
`side = LEFT` for the sink, `side = RIGHT` for the source. Abort unless

- `merged_projector_size`, `projector_type`, `num_intermediate_projectors`,
  `projector_checksums`, `spin_components`, `spin_projection_matrix_re/im`,
  `mass_label` and the split plan agree;
- `packing_block_size` agrees **[PROVISIONAL]** (version 1 contracts blocks
  one to one; files with different block sizes are repacked by the averaging
  tool or a later version);
- displacement 0 (left = middle = right = no displacement) is present in both
  files, and every requested momentum and phasing is present in both;
- the requested sink slices are written slices of LEFT and the source slices
  written slices of RIGHT (parent-global times from `local_to_global_t`);
- for packed files: `antisymmetric_packing = true` already guarantees R2; for
  unpacked files R2 holds for displacement 0 by construction (the elemental is
  `eps` over three identical colour vectors).

Momentum and phasing: both legs of a redstar 2-pt key carry the same `mom` and
`phasings`. LEFT and RIGHT are read at the same momentum index `m` and phasing
index `h` (RIGHT already contains `conj(Phi)`). **[TO VERIFY]** in the
calibration that redstar's source momentum convention matches; if it is `-p`,
RIGHT is read at the index of `-p`.

## Contraction

### Folding exchange and permutations into a spin kernel

LEFT and RIGHT are totally antisymmetric in the composite indices
`a = (i, P)` (R2). Swapping the projector indices of slots 2 and 3 in RIGHT
equals minus RIGHT with the spins of slots 2 and 3 swapped, so

```text
Rc_{ijk} - Rc_{ikj} = sum_{PQR} conj( S~^src_{PQR} ) RIGHT_{(i,P)(j,Q)(k,R)}
S~^src_{PQR} = S^src_{PQR} + S^src_{PRQ}
```

Write `C = sum_{ijk} sum_{PQR, P'Q'R'} LEFT_{(iP)(jQ)(kR)} K_{PQR, P'Q'R'}
RIGHT_{(iP')(jQ')(kR')}` with `K = S^snk (x) conj(S~^src)`. The full tensor is
the union of the slot permutations `pi` of the stored blocks `(alpha <= beta <=
gamma)`; under `pi` both tensors pick up `sgn(pi)`, which cancels. Hence

```text
C(t', t) = sum_{stored blocks b} w_b sum_{(i,j,k) in b} sum_{PQR, P'Q'R'}
           LEFT_b[i,j,k,P,Q,R](t') Ksym_{PQR,P'Q'R'} RIGHT_b[i,j,k,P',Q',R'](t)

Ksym_{PQR,P'Q'R'} = sum_{pi in S_3} S^snk_{pi(PQR)} conj( S~^src_{pi(P'Q'R')} )
w_b = 1 / |Stab(alpha, beta, gamma)| = 1 (all distinct), 1/2 (two equal), 1/6 (all equal)
```

(`pi` permutes the slot positions of both spin triples together.) Diagonal
blocks store every ordering inside the block, which is exactly what the
stabilizer weight accounts for. An unpacked file is the case of one block
with `w = 1/6`, where `Ksym / 6 = K` by antisymmetry. `Ksym` is
`Ns_r^3 x Ns_r^3` (8 x 8 for `dp_upper`, 64 x 64 for `all`) per operator pair
and row.

A debug path (`exchange_mode = explicit`, unpacked files only) evaluates
direct and exchange terms separately with `K` and no permutation sum; it
needs no antisymmetry and is the reference in the validation.

### Evaluation as one GEMM per chunk

Define `RHat_b[e](t) = w_b sum_{P'Q'R'} Ksym[PQR, P'Q'R'] RIGHT_b[e', P'Q'R'](t)`
with `e = (i, j, k, P, Q, R)` running over the stored elements. Then

```text
C(t', t) = sum_e LEFT[e](t') RHat[e](t)        (bilinear, no conjugation)
```

is a matrix product `(#t' x E) (E x #t)` per (operator pair, row, `m`, `h`).
The program loops over chunks of stored blocks, reads each chunk for all
requested `t'` (LEFT) and `t` (RIGHT), forms `RHat` for every operator row,
and accumulates the GEMM. Each file is read once.

Memory per chunk: `chunk_elements x (#t' + #t x #rows)` complex doubles; the
chunk size is chosen from `max_memory_gb`. Example: R = 256 (M = 512),
`dp_upper`, packed, 3.4 GB per `(t, d, m, h)` slice: with 20 sink and 20 source
slices and a 16 GB budget, about 40 chunks; total I/O = one pass over both
files. Flops are negligible (`~ 2 x 8 x E` per row for `RHat` plus the GEMM).

## Output Format

### Correlator matrix (primary output)

One SUPERB `SB::StorageTensor` per run:

```text
order = "psoc"
  p : sink time t'   (parent-global, Lt_parent; only computed sink slices are written)
  s : source time t  (parent-global, Lt_parent; only computed source slices are written)
  o : channel        (sink operator and row, source operator and row; listed in metadata)
  c : momentum/phasing pair (listed in metadata)
value: complex double C(t', t)
```

Channels: `operator_pairs = diagonal` gives (op, row, op, row) for every operator
and row; `all` gives every combination. Unwritten `(t', t)` blocks are absent
(sparse storage), so a reader can tell "not computed" from "zero". Metadata
(`DBMetaData`): `id` = `factorizedBaryon2pt`, `format_version` = 1,
`tensorOrder`, `lattSize` (from LEFT), `Lt`, `ensemble`, `cfg`,
`exchange_mode`, `sink_slices`, `source_slices`, `channels` (label, operators,
rows, normalizations), `momenta` (mom, phasing, built-in irrep label),
`max_R1_residual`, and per input file (`left_input`, `right_input`): path,
`merged_projector_size`, `spin_components`, `packing_block_size`,
`displacement_index`, `child_id`, `projector_type`,
`num_intermediate_projectors`, `mass_label`, `projector_checksums`.

### `.dat` export (optional)

The program can also write ensem text files in exactly the layout `dbutil get`
produces for redstar (example file, first lines):

```text
1 36 1 0 1                     <- ncfg, number of time entries, 1 (complex), 0, 1
0 0 0                          <- index, re, im
...
13 1.301944568153245e-06 2.626053816369251e-07
```

The example has 36 entries for `t_origin = 20`; entries 0..12 are exactly zero
and the signal starts at 13, i.e. index `= t' - t_origin` with `t' = 20..55`,
zero where `t'` is outside the sink region (`t' = 33..55` here). The redstar
length 36 comes from that run's settings; our export uses a configurable
length (default `Lt_parent`), index `(t' - t) mod Lt_parent`, and zero where
`t'` is not a written sink slice, as redstar does. Analysis scripts that read
the header handle either length.

Two kinds of export, per (operator pair, row, momentum, phasing):

1. **Fixed source** (`dat_mode = per_source`): one file per source time `t`,
   named with the pattern of `corr_convert_otf.sh`
   (`corr~<ph_snk>~<ph_src>~<mom_snk>~<mom_src>_<cfg>.dat`, with the source time
   and operator/row added to the directory or name pattern). Directly
   comparable to a redstar run with `t_origin = t`.
2. **Source averaged** (`dat_mode = source_avg`): for each separation
   `dt = (t' - t) mod Lt_parent`, the mean of `C(t', t)` over the source times
   that have a written sink slice at that separation. Because the sink and
   source regions are fixed, the set of contributing sources changes with
   `dt`; the metadata/companion file lists the count per `dt`, and an option
   `common_sources = true` restricts the average to sources available at every
   exported `dt` (consistent ensemble across `dt`, fewer sources).

Correlations between source times are strong, so the averaged file is not a
substitute for keeping the matrix: error analysis that needs the source
dependence (e.g. sources near the cut vs far from it) uses the matrix.

### Remarks on the matrix

- With two frozen intervals the source child connects to the sink child across
  both boundaries; the merged projector index already includes both, so
  `C(t', t)` contains forward and wrapped propagation and the separation is
  `(t' - t) mod Lt_parent`, as on the unfactorized lattice.
- The factorization error is not uniform in `(t', t)`: it depends on how far
  `t` and `t'` are from the projector slices. The matrix makes this visible
  (compare sources at different distances from the cut at fixed `dt`), which a
  fixed-source run cannot.

## XML Input

```xml
<FactorizedBaryon2pt>
  <Mode>CONTRACT</Mode>                <!-- CONTRACT | COMPARE | SYNTHETIC_TENSORS -->
  <left_file>left.sdb</left_file>
  <right_file>right.sdb</right_file>
  <output_file>nuc_fact_2pt.sdb1090</output_file>
  <cfg>1090</cfg>                       <!-- used in .dat names -->
  <ensemble>parent_cfg</ensemble>
  <sink_slices></sink_slices>          <!-- parent-global; empty/absent = all written -->
  <source_slices></source_slices>
  <momenta>                            <!-- each must exist in both files -->
    <elem><mom>0 0 0</mom><phasing>0 0 0</phasing></elem>
    <elem><mom>0 0 1</mom></elem>      <!-- phasing defaults to 0 0 0 -->
  </momenta>
  <helicity_rotations>                 <!-- built-in operator, momenta not 0 and not along +z -->
    <elem><mom>1 0 0</mom><D_re>a b c d</D_re><D_im>e f g h</D_im></elem>  <!-- D^{1/2}(R_p), row-major, (s+, s-) -->
  </helicity_rotations>
  <operators>
    <elem>
      <name>NucleonMG1g1MxD0J0S</name>  <!-- built in -->
      <rows>1 2</rows>
      <norm_re>1.0</norm_re><norm_im>0.0</norm_im>   <!-- c_op, from calibration -->
    </elem>
    <elem>                                         <!-- custom -->
      <name>my_op</name>
      <rows>1</rows>
      <spin_tensor>
        <elem><row>1</row><entries><elem>P Q R re im</elem>...</entries></elem>   <!-- DP indices 0..3, slots (d,u,u) -->
      </spin_tensor>
    </elem>
  </operators>
  <operator_pairs>diagonal</operator_pairs>   <!-- diagonal | all -->
  <exchange_mode>folded</exchange_mode>       <!-- folded | explicit (dense reference, small tensors) -->
  <max_memory_gb>16</max_memory_gb>
  <r1_tolerance>1e-10</r1_tolerance>
  <displacement_index>-1</displacement_index> <!-- optional override; default: the undisplaced entry -->
  <dat_mode>none</dat_mode>          <!-- none | per_source | source_avg | both -->
  <dat_dir>dat</dat_dir>
  <dat_length>0</dat_length>         <!-- 0 = Lt_parent -->
  <common_sources>false</common_sources>
  <nrow>4 4 4 4</nrow>               <!-- optional: QDP layout only, not the tensor lattice -->
</FactorizedBaryon2pt>
```

`.dat` paths: `<dat_dir>/<channel>/tsrc<t>/corr~<ph>~<ph>~<mom>~<mom>_<cfg>.dat`
(per source) and `<dat_dir>/<channel>/src_avg/` with the averaged `.dat` and a
`counts~..._<cfg>.txt` listing the sources per separation. `<channel>` is
`<snk op>_r<row>__<src op>_r<row>`.

`COMPARE` takes `file_a`, `file_b`, `tolerance` and compares two outputs with
identical channels, momenta and slices. `SYNTHETIC_TENSORS` writes random
antisymmetric LEFT/RIGHT files with the tensor measurement's layout and
metadata (`left_file`, `right_file`, `M`, `Lt`, `packing_block_size`,
`spin_components`, `seed`, `sink_slices`, `source_slices`, `moms`) for testing.

## Validation

1. **Folded vs explicit.** Unpacked `all` tensors from the tensor validation
   (4^3x16): random spin tensors, folded kernel vs `exchange_mode = explicit`,
   and vs the checker's `CORRELATOR` result. Agreement ~1e-14.
2. **Packed vs unpacked.** Same config, `dp_upper` packed with `Bo = 4` and
   automatic `Bo`, vs the unpacked `dp_upper` tensor: ~1e-14. Covers `w_b`
   and the block permutations.
3. **R1 for the nucleon operator.** Built-in `NucleonMG1g1MxD0J0S` on `all`
   vs `dp_upper` tensors of the same config: ~1e-14. Confirms the
   upper-component reading numerically.
4. **Against intermediates.** Built-in operator vs the `tau~` reference built
   from the intermediates and elementals (checker reference path), at
   `mom 0 0 0` and `0 0 1`.
5. **Redstar calibration** (row `t = 20` of the matrix, or the `per_source`
   export for `t = 20`, vs the example `.dat`). Tensors from the same parent config, cuts,
   projector and `nvec` as the example (`tsrc 20`, `mom 0 0 1`, row as in the
   example key) vs the example file: the ratio must be one constant over all
   `t'` with signal; that constant sets `c_op`. After setting it, relative
   agreement at the level of the prototype-vs-tensor check (~1e-10). Repeat at
   rest once a rest-frame redstar file exists, and for each further momentum
   class.
6. **Export.** The `per_source` `.dat` for `t = 20` has the same header,
   indexing and zero pattern as the redstar example (given matching sink
   slices); the `source_avg` export equals a direct average of the matrix
   entries; reading the matrix back reproduces the `.dat` values.
7. **Linearity.** Contraction of an averaged pair equals the average of the
   individual contractions (checks that nothing depends on the inputs being
   single-child files).

## Out Of Scope

- averaging tensors over children (separate tool), two-level estimators
- operators with derivatives or displacements (need `d != 0`; packed files
  are invalid for them, unpacked support can come later)
- operators with lower spin components on `dp_upper` files (aborts)
- non-degenerate quarks, other baryons, three-point functions
- multi-node parallelism

## Open Questions

1. Redstar's reference rotations `R_p` and subduction phases for momentum
   classes other than `p || +z`, and the row-to-helicity mapping (needed only
   for exact agreement with redstar, not for diagonal ground-state physics).
2. Source-momentum sign convention between redstar and the tensor files'
   momentum index.
3. Rest-frame operator name string (`..._J1o2_G1g1` expected; only relevant
   for labelling and the rest-frame calibration).
4. Calibration data: no tensor run exists for the example's parent config. A
   new pair (prototype -> redstar at `t_origin = 20`, and tensor runs on the
   two children with the same projector and `nvec`) is needed; a small
   projector keeps the tensors small. Only the `.dat` outputs need to leave
   the machine.

## Implementation Status

Implemented 2026-11-27:

- `lib/util/ferm/factorized_baryon_2pt.h`: header-only kernel without QDP
  (`foldExchange`, `symmetrizedKernel`, `stabilizerSize`, `applyKernel`,
  `nucleonSpinTensorDP`, `toStoredBasis` with the R1 residual, dense
  `unpack` / `contractExplicit` reference).
- `mainprogs/main/factorized_baryon_2pt.cc` (CMake and Makefile.am): modes
  `CONTRACT`, `COMPARE`, `SYNTHETIC_TENSORS`. Reads format 3 (`ijkPQRbtdmh`)
  and format 2 (`ijkPQRtdmh`) tensors; all ranks do the file I/O, the master
  node computes (OpenMP).
- `mainprogs/tests/t_factorized_baryon_2pt_kernel.cc`: standalone kernel test.
- `tests/factorized_baryon_2pt/run_synthetic.sh` (no lattice needed) and
  `run_validation.sh` (on the tensors of
  `tests/factorized_baryon_tensor/run_validation.sh`).

Validation status: see the project notes; the redstar calibration (Validation 5)
is outstanding.
