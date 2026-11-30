# Child-Local Factorized Baryon Tensors Spec (Overlapping Factorization)

Status: version 3, 2026-11-27. Version 3 adds two exact, operator-independent
reductions of the tensor size (spin components and antisymmetric block packing,
see "Output Size Reductions") and the output format version 3. Version 2
(2026-10-29) replaced the non-overlapping (Schur-complement) version of this
spec. Items marked **[DECIDED]** are settled; items marked **[PROVISIONAL]** are
first-version choices that can still change.

References:
- overlapping parent-lattice prototype: `specs/hier/factorized_prop_overlapping.md`
- edge-SVD boundary projectors: `specs/hier/factorized_prop_svd_projectors.md`
- Ce, Giusti, Schaefer, arXiv:1601.04587, Sec. 2 and 5 (Eqs. 2.4, 5.1-5.3)
- split geometry and sidecar: `specs/hier/gauge_subdomain_split.md`
- notes: B. Slimmer, "Notes on Peardon et al. & factorized perambulators" (Eq. 18)

## Resolved Decisions

1. **Factorization.** Only the overlapping-domain (Giusti) factorization is
   implemented. The non-overlapping chain (`D11^-1 D10 D00^-1 D01 D11^-1`) of
   version 1 is removed from this measurement. The parent-lattice prototype keeps
   both paths for comparison.
2. **Projector types.** `projector_type = distillation_vecs` (default) uses
   per-spin Laplacian eigenvectors read from a parent-lattice colorvec file, as in
   version 1. `projector_type = singular_vectors` uses the spin-colour edge-SVD
   basis written by `EDGE_SVD_PROJECTORS_SUPERB` on the parent lattice
   (overlapping mode). Both children read the same parent file, remapped to
   child-local time.
3. **Projector index.** One merged projector index per quark slot. For
   distillation vectors it combines (boundary, vector, spin); for singular
   vectors (boundary, vector). The output order is `ijkPQRtdmh` for both types;
   the projector-spin dimensions `p, q, r` of version 1 are gone.
4. **Fermion state.** `SIMPLE_FERM_STATE` only (no link smearing in the Dirac
   operator), as in the overlapping prototype and the edge-SVD job.
5. **Solve strategy (unchanged).** Both sides are solved from the projector
   sources, one solve stage per side, covering every active time slice.
6. **Unchanged from version 1:** all XML times are parent-global; the parent
   temporal boundary phase goes onto the child-internal link that crosses parent
   `Lt-1 -> 0`; the operator-side spins stay open (not contracted with an
   operator) with a size guard; the baryon elementals are computed in the
   measurement; the quarks are mass-degenerate.
7. **Spin components [DECIDED, version 3].** `spin_components = all` (default)
   keeps the four operator-side spin components of each quark slot.
   `dp_upper` / `dp_lower` keep only the two upper / lower Dirac-Pauli
   components (the range of `(1 +/- gamma_4)/2`), 8x smaller. Exact only under
   requirement **R1** below.
8. **Antisymmetric block packing [DECIDED, version 3].**
   `antisymmetric_packing = true` stores only the block triples
   `alpha <= beta <= gamma` of the merged projector index, about 5x smaller
   with the default block size. Exact only under requirement **R2** below,
   which the measurement enforces. Default `false`.
9. **One output layout [DECIDED, version 3].** The tensor order is always
   `ijkPQRbtdmh`; an unpacked tensor is the special case of one block
   (`b` has size 1 and `i, j, k` run over all `M`).

## Goal

One inline measurement that runs on a single child sublattice and computes one
of the two bracketed tensors of the factorized baryon two-point function
(notes Eq. 18):

```text
C~_B(t',t) = [ Phi^{ijk} L~^{i,l} L~^{j,m} L~^{k,n} ](t') [ R~^{l,i'} R~^{m,j'} R~^{n,k'} Phi^{i'j'k'*} ](t)
           - [ Phi^{ijk} L~^{i,l} L~^{j,m} L~^{k,n} ](t') [ R~^{l,i'} R~^{m,k'} R~^{n,j'} Phi^{i'j'k'*} ](t)
```

- **LEFT** is the sink bracket at `t'`, built on the sink child.
- **RIGHT** is the source bracket at `t`, built on the source child.

with the overlapping factorized perambulator (prototype, Giusti Eq. 5.3)

```text
tau_ov(t',t) = - V^dag(t') D_snk^-1 D_{w1<-w2} Pi_{w2} D_src^-1 V(t) = sum_m L~^{i,m}(t') R~^{m,j}(t)

L~^{i,m}(t') = - V^dag(t') D_snk^-1 D_{w1<-w2} phi_m      (sink child,   LEFT)
R~^{m,j}(t)  =   phi_m^dag D_src^-1 V(t)                  (source child, RIGHT)
Pi_{w2}      =   sum_m phi_m phi_m^dag                    (projector on the w2 slices)
```

The measurement takes one child configuration, the split sidecar, the baryon
elemental input, the propagator input, the projector type and size, and a
`side` selector. Contracting a LEFT file from one child with a RIGHT file from
the other child gives the factorized correlator; that contraction is not part
of the measurement (see "Downstream Contraction").

## Geometry

### Parent frame (as in the prototype)

With `cut_left = 0`, `c1 = cut_right`, frozen width `fw >= 3`:

```text
F0 = [0, fw-1]          F1 = [c1, c1+fw-1]
A  = [fw, c1-1]         (child0 active region)
B  = [c1+fw, Lt-1]      (child1 active region)
```

Each frozen interval is split into one source-only buffer slice (the projector
slice `w2`), `fw-2` overlap slices, and one sink-only buffer slice. For source
child0 (time `t` in `A`, `t'` in `B`):

| interval | source-only `w2` (projector) | overlap | sink-only | hop target `w1` |
|---|---|---|---|---|
| F0 | `fw-1` | `[1, fw-2]` | `0` | `fw-2` |
| F1 | `c1` | `[c1+1, c1+fw-2]` | `c1+fw-1` | `c1+1` |

```text
Omega_src = [1, c1+fw-2]                  (A + F0, F1 without the sink-only slices)
Omega_snk = [c1+1, Lt-1] u [0, fw-2]      (B + F0, F1 without the source-only slices)
```

The two domains overlap on `fw-2` slices per frozen interval.

### Child-local frame

Each child has local ordering `F_first + active + F_second`, frozen intervals
`[0, fw-1]` and `[Lc-fw, Lc-1]`, active region `[fw, Lc-fw-1]`. In local
coordinates both children see the same layout:

| | source child (RIGHT) | sink child (LEFT) |
|---|---|---|
| domain | `Omega_src = [1, Lc-2]` | `Omega_snk = [1, Lc-2]` |
| t links zeroed (rooted on) | `0`, `Lc-2` (and the wrap `Lc-1`) | `0`, `Lc-2` (and the wrap `Lc-1`) |
| projector slices `w2` | `fw-1` and `Lc-fw` | `0` and `Lc-1` |
| hop target slices `w1` | (none) | `1` and `Lc-2` |
| buffer slices outside the domain | sink-only `0`, `Lc-1` | source-only `0`, `Lc-1` |

For the source child the zeroed links cut the sink-only buffer slices off; for
the sink child they are the two hop links `w2 -> w1`. On child0 / child1 with
`cut_left = 0` this reproduces the prototype's `u_src` (links rooted on `0`,
`c1+fw-2`) and `u_snk` (links rooted on `c1`, `fw-2`) on the domain exactly. The
child's own periodic wrap (`Lc-1 -> 0`) is not a parent link and lies outside
the domain; it is cut as well. Cutting it changes nothing inside the domain, but
it is required in practice: with an odd child extent `Lc` a hop across the wrap
connects two sites of the same parity, and the even-odd preconditioned solver
then fails (BiCGStab diverged in the first test before this cut was added).

The projector slices in parent-global time, labelled by frozen block
(`b = 0` is the block starting at `cut_left`, `b = 1` the block starting at
`cut_right`):

| source child | `g_0` (in `F0`) | `g_1` (in `F1`) |
|---|---|---|
| child0 | `cut_left + fw - 1` | `cut_right` |
| child1 | `cut_left` | `cut_right + fw - 1` |

**[PROVISIONAL]** A LEFT run on child `c` takes the source child to be `1 - c`.

### Locality

| piece | links it needs | available on |
|---|---|---|
| `D_src^-1` on `Omega_src` | source active links, frozen links | source child |
| `phi_m` on `w2` | frozen links only (distillation: spatial links on `w2`; SVD: frozen slab) | both children, from one parent file |
| `D_{w1<-w2}` | the frozen hop links rooted on `w2` / `w1` | sink child |
| `D_snk^-1` on `Omega_snk` | sink active links, frozen links | sink child |

The source-only and sink-only buffer slices keep the clover term of each cut
operator on its own side (see the prototype spec).

## Operators

- **Cut field.** `u_cut` = the child field (after the temporal phase below) with
  the t links rooted on local `0`, `Lc-2` and `Lc-1` zeroed. One `SB::ChimeraSolver` on
  `u_cut` gives `D_src^-1` (source child) or `D_snk^-1` (sink child).
- **Hop.** `D_{w1<-w2}` is the full child operator (`genLinOp`, uncut field)
  applied to a field supported on `w2`, restricted to `w1`. Only the temporal hop
  contributes; the wrap hop lands on frozen slices and is discarded.
- **Temporal boundary phase [DECIDED, unchanged].** The t links rooted on the
  child-local slice whose parent-global time is `Lt-1` (with the next slice at
  `0`) are multiplied by the parent's temporal phase, in both the cut and the
  uncut field. For `cut_left = 0` this link (`Lt-1 -> 0`) lies inside
  `Omega_snk` of child1.
- **Fermion state [DECIDED].** `SIMPLE_FERM_STATE` only (a missing `FermState`
  counts as simple). Fermion boundary conditions: `SIMPLE_FERMBC` or
  `PERIODIC_FERMBC`.
- **Known caveat (inherited from the prototype).** The cut operators zero the
  link before the clover term is built, so `D_snk` differs from the exact
  restriction of `D` on `w1` (O(1) local error, not suppressed by the overlap;
  toy ~0.97 per quark, clover only). `D_src` is the approximated piece of the
  factorization; its cut-field error falls like `exp(-M_pi (fw-2))`.

## Projectors

### Merged projector index

For each boundary `b` there are `P_b` projector vectors `eta_{b,l}` on `g_b`:

| `projector_type` | vector `eta_{b,l}` | `l` | `P_b` |
|---|---|---|---|
| `distillation_vecs` | `phi_{b,v} (x) e_mu` | `v * Ns + mu` | `Nproj * Ns` |
| `singular_vectors` | `phi_{b,r}` (spin-colour) | `r` | `R` |

`Nproj` / `R` is `num_intermediate_projectors`. The merged index is
`o = b * P_b + l`, of size `M = 2 P_b`. Both sets are orthonormal on each slice,
so `Pi = sum_o eta_o eta_o^dag`.

### `distillation_vecs`

Read as in version 1 from `projector_colorvec_files` (one parent-lattice colorvec
file, MOD or fingerprint s3t, read slice by slice at parent-global `g_b` and
placed at the child-local slice). Optional `projector_phase` (default `0 0 0`)
phases the vectors exactly like the prototype's `intermediate_projector_phase`.

### `singular_vectors`

Read from `svd_basis_file`, written by `EDGE_SVD_PROJECTORS_SUPERB` on the
parent lattice with `overlapping_factorization = true`. The basis job uses the
prototype's parent frame, so this type requires `cut_left = 0` and source
child0 (RIGHT on child0, LEFT on child1). The file holds the projector slices
`{fw-1, c1}` = `{g_0, g_1}`.

The reader (`readEdgeSVDBasisForChild`):
1. checks the metadata against the run: parent `lattSize` (from the sidecar),
   `decay_dir`, `overlapping_factorization = true`, `frozen_width`, `cut1`,
   projector slices `= {g_0, g_1}`, `rank >= R`, and the `FermionAction` XML
   (whitespace removed);
2. copies the first `R` columns of slice `g_b` into a child slice tensor;
3. converts the even-odd layout: the file stores the parent layout, where the
   parity label is `X = (x+y+z+t) mod 2` with parent-global `t`. If
   `g_b - t_local` is odd, `X = 0` and `X = 1` are swapped;
4. checks orthonormality to `1e-5`, as the prototype's reader does.

`R <= 6 V3` and a zero projector phase are required, as in the prototype.

## Algorithms

All solves use `SB::doInversion(PP, ...)` with the `MultipleLatticeFermions`
overload, batched by `max_rhs`. Sources are processed in blocks of `max_rhs`, so
only one block of lattice fermions is alive at a time. `R_act` restricts to the
child's active slices.

### LEFT (sink child)

For every projector source `eta_o` (`M` sources) on `w2` = local `0` / `Lc-1`:

1. `y = - R_{w1} D eta_o` (full operator, then restrict to local `1`, `Lc-2`)
2. `zeta = R_act D_snk^-1 y`
3. `L~^{(n,S),o}(t') = v_n(t')^dag zeta_S(t')` for every active `t'`

### RIGHT (source child)

`(D_src^-1)^dag = g5 D_src^-1 g5`, so

```text
R~^{o,(n,S)}(t)^* = (v_n(t) e_S)^dag g5 D_src^-1 g5 eta_o
```

For every `eta_o` on `w2` = local `fw-1` / `Lc-fw`:

1. `zeta = R_act g5 D_src^-1 g5 eta_o`
2. `R~^{o,(n,S)}(t) = conj( v_n(t)^dag zeta_S(t) )` for every active `t`

There is no hop on the source side. Each side costs one solve stage of `M`
right-hand sides (`2 Nproj Ns` or `2 R`), independent of the number of time
slices.

### Baryon elementals and tensor assembly

Unchanged apart from the merged index: `Phi^{IJK}(t)` is computed on the child
with `SB::doMomDisp_colorContractions`, and inside its callback

```text
LEFT_{ijk,PQR}(t')  = sum_{IJK} Phi^{IJK}(t') L~^{(I,P),i} L~^{(J,Q),j} L~^{(K,R),k}
RIGHT_{ijk,PQR}(t)  = sum_{IJK} R~^{i,(I,P)} R~^{j,(J,Q)} R~^{k,(K,R)} Phi^{IJK}(t)^*
```

contracted one slot at a time. RIGHT is formed with conjugation flags from
`G = conj(R~)`.

Version 3: the spin reduction is applied to `G` first (`G_red`, `Ns_r` spin
components). The three slots are then contracted block by block, so only the
stored block triples are computed:

```text
for gamma in 0..nb-1:     T1[u,v,R,k]   = sum_w Phi[u,v,w] G_red[w,R,k in gamma]
  for beta <= gamma:      T2[u,Q,j,R,k] = sum_v T1 G_red[v,Q,j in beta]
    for alpha <= beta:    T3[P,i,Q,j,R,k] = sum_u T2 G_red[u,P,i in alpha]  -> block b(alpha,beta,gamma)
```

The first step costs the same as before, the second about half, the last about
a sixth (all with `Ns_r` instead of `Ns`). The largest temporary per chunk of
time slices and momenta is `T2`, `N Ns_r^2 Bo^2` per `(t, m)`, instead of the
full tensor. With `nb = 1` this is the version-2 assembly.

Default time support: all active slices of the child; an optional parent-global
`t_slices` list narrows what is contracted and written.

## Output Size

Per `(t, d, mom, h)` an unreduced tensor (`spin_components = all`, no packing)
holds `M^3 Ns^3` complex doubles. With `Ns_r` kept spin components and `nb`
blocks of size `Bo = M / nb`, the stored size is `C(nb+2, 3) Bo^3 Ns_r^3`
complex doubles (`C` the binomial coefficient). Default block size (at most 16
blocks):

| projector | `M` | `all` | `dp_upper` | `all` + packing | `dp_upper` + packing |
|---|---|---|---|---|---|
| distillation, `Nproj = 4` | 32 | 34 MB | 4 MB | 7 MB | 1 MB |
| distillation, `Nproj = 8`; SVD, `R = 32` | 64 | 268 MB | 34 MB | 53 MB | 7 MB |
| SVD, `R = 64` | 128 | 2.1 GB | 268 MB | 428 MB | 53 MB |
| SVD, `R = 128` | 256 | 17 GB | 2.1 GB | 3.4 GB | 428 MB |
| SVD, `R = 256` | 512 | 137 GB | 17 GB | 27 GB | 3.4 GB |

`dp_upper` + packing is 40x smaller than the unreduced tensor; the ideal
antisymmetric storage `C(Ns_r M, 3)` would be 48x, and the block layout stays
within 1.2x of it at 16 blocks. The run aborts before any solve if the estimate
exceeds `max_output_gb`.

## Output Size Reductions

Both reductions act on the operator-side indices of each quark slot, the
composite index `a = (o, P)` (merged projector index `o`, operator-side spin
`P`). Neither one fixes an operator: the downstream contraction still chooses
the operator spin structure, momenta and displacements. Each is exact only
under the stated requirement; outside it, the stored tensor gives wrong
correlators, so the requirements are part of the contract of the output file.

### Spin components (`spin_components`)

Chroma's spin basis is DeGrand-Rossi (DR). With `U = DiracToDRMat()`
(`lib/util/ferm/diractodr.cc`; real; `psi_DP = U^dag psi_DR`,
`psibar_DP = psibar_DR U`), the kept components are columns `a0, a0 + 1` of
`U` (`a0 = 0` for `dp_upper`, `2` for `dp_lower`):

```text
B[S][a] = U[S][a0 + a]        S = 0..3 (DR spin), a = 0..Ns_r-1, Ns_r = 2
                              (all: B = identity, Ns_r = 4)

LEFT_{..(o,a)..}  = sum_S conj(B[S][a]) LEFT_{..(o,S)..}     each slot (quark field psi at the sink)
RIGHT_{..(o,a)..} = sum_S      B[S][a]  RIGHT_{..(o,S)..}    each slot (antiquark field psibar at the source)
```

In chroma's basis `gamma_4 B = +B` for `dp_upper` and `-B` for `dp_lower`
(checked at run time), i.e. the kept components span the range of
`P_+ = (1 + gamma_4)/2` or `P_- = (1 - gamma_4)/2`. The measurement applies `B`
to the intermediates before the assembly (`G_red[n,a,o] = sum_S conj(B[S][a])
G[n,S,o]`, with `G = L~` or `conj(R~)`), so the assembly itself also runs 8x
cheaper in the last step. The intermediate file keeps all four spins.

**Requirement R1 (exactness of `dp_upper` / `dp_lower`).** In every operator
that the tensors will be contracted with:

- the sink (annihilation) operator contains each quark field only through
  `P_+ psi` (`dp_upper`) or `P_- psi` (`dp_lower`), i.e. its spin coefficients
  in the Dirac-Pauli basis vanish whenever any quark carries a dropped
  component, and
- the source (creation) operator contains each antiquark field only through
  `psibar P_+` (`dp_upper`) or `psibar P_-` (`dp_lower`).

Then for any such operator pair

```text
sum_{PQR in DR} S_{PQR} LEFT_{..(i,P)(j,Q)(k,R)}  =  sum_{abc kept} S~_{abc} LEFT_red_{..(i,a)(j,b)(k,c)}
```

with `S~` the operator coefficients in the kept DP components (same for RIGHT),
so the correlator is unchanged. Notes:

- Only the subspace matters for exactness, not the basis inside it. The
  contraction must, however, express the operator coefficients in the stored
  basis `B`, which is written to the metadata (`spin_projection_matrix_re/im`),
  so it does not depend on chroma's conventions.
- If the sink operator is built from upper components of `psi`, its conjugate
  source operator is built from upper components of `psibar` as well
  (`psi^dag = psibar gamma_4`, and `gamma_4 = diag(1, 1, -1, -1)` in the DP
  basis), so one setting serves both sides of a two-point function. LEFT and
  RIGHT files that are contracted together must use the same setting.
- Nonrelativistic (upper-component) baryon operators satisfy R1 with
  `dp_upper`. Our reading of the redstar names is that the local nucleon
  operators of the current redstar workflow (`NucleonMG1g1MxD0J0S_*`,
  `redstar_op_bases = 1`) are of this kind; this has not been checked against
  redstar's operator definitions and should be confirmed (for example by
  reproducing redstar's correlator from a `dp_upper` tensor) before relying on
  it. Operators that use lower components (relativistic spin structures) need
  `spin_components = all`.

### Antisymmetric block packing (`antisymmetric_packing`)

The child elemental is

```text
Phi^{IJK}(t, d, m, h) = sum_x e^{-i p_m x} eps_{abc} (D_1 v_I)^a (D_2 v_J)^b (D_3 v_K)^c     (vectors phased with h)
```

where `D_1, D_2, D_3` are the left, middle and right displacement (or
derivative) paths of displacement entry `d`. If `Phi` is totally antisymmetric
in `I, J, K`, relabelling the summed indices in

```text
LEFT_{abc} = sum_{IJK} Phi^{IJK} G[I,a] G[J,b] G[K,c]        (a, b, c composite (o, spin) indices)
```

gives `LEFT_{sigma(abc)} = sgn(sigma) LEFT_{abc}` for every permutation
`sigma` of the three slots, and the same for RIGHT. Only one ordering of each
unordered triple has to be stored.

**Requirement R2 (exactness of the packing).** For every stored
`(t, d, m, h)`:

1. `Phi^{IJK}` is totally antisymmetric in `I, J, K`. With the elemental above
   this holds when the three quarks get the same displacement path:
   `left = middle = right` for every entry of `displacement_list` (the
   no-displacement entry included), with the same derivative setting
   (`use_derivP`) for all three. The momentum phase and the colorvec phasing
   `h` are common to the three quarks in this measurement and do not matter.
2. The three slots use the same `G`: the same quark propagator (mass-degenerate
   quarks), the same projector set and the same spin reduction. This always
   holds in this measurement.

R2 does not depend on the operator spin structure, the momentum, the
projector type or `spin_components`. It fails for displacement entries that
displace the quarks differently (for example derivative operators that act on
one or two of the three quarks); runs with such entries must use
`antisymmetric_packing = false`. Packing applies to the whole file, so a run
that mixes symmetric and asymmetric displacement entries cannot pack.

Enforcement in the measurement: (a) with `antisymmetric_packing = true` the run
aborts before any solve unless every displacement entry has
`left = middle = right` (after normalization of a single `0` to "no
displacement"); (b) for the first `(t, m)` slice of every elemental chunk it
checks `max |Phi^{IJK} + Phi^{JIK}|` and `max |Phi^{IJK} + Phi^{IKJ}|` against
`1e4 eps max |Phi|` (`eps` of the contraction precision) and aborts if either
is larger.

**Block layout.** The composite index is ordered `a = o Ns_r + s` (`o` major).
The merged projector index is split into `nb = M / Bo` blocks of size `Bo`
(`packing_block_size`; `0` selects the smallest divisor of `M` with
`nb <= 16`). The file stores one dense block per block triple
`alpha <= beta <= gamma`:

```text
T[i', j', k', P, Q, R, b] = TENSOR_{(alpha Bo + i', P), (beta Bo + j', Q), (gamma Bo + k', R)}
b = index of (alpha, beta, gamma) in the lexicographic enumeration of
    alpha <= beta <= gamma  (alpha outermost), NB = C(nb + 2, 3) triples
```

To read entry `((i,P), (j,Q), (k,R))`: take the blocks `i/Bo, j/Bo, k/Bo`,
stable-sort the three slots by block (the sort permutation is `sigma`), and
read `sgn(sigma) T[...]` at the sorted block triple with the sorted
block offsets and spins. Slots in the same block keep their order (the stored
diagonal blocks hold every ordering), so no sign enters for them. An unpacked
tensor is the case `nb = 1`, `Bo = M`, where every entry is read directly and
R2 is not needed.

The blocks are rectangular in `o` and cover all spin components, so the
assembly computes them directly with ordinary tensor contractions (see
"Algorithms") and never forms the full tensor.

## Output Format

One SUPERB `SB::StorageTensor` per run (format version 3):

```text
order = "ijkPQRbtdmh"
  i, j, k : block-local merged projector index of quark slots 1, 2, 3   (size Bo)
  P, Q, R : operator-side spin of slots 1, 2, 3, in the stored basis B  (size Ns_r)
  b       : block triple (alpha <= beta <= gamma)                       (size NB)
  t       : parent-global time slice                                    (Lt_parent)
  d, m, h : displacement, momentum, phasing (as in the elemental)
```

An unpacked tensor has `Bo = M`, `NB = 1`; with `spin_components = all` it
holds exactly the version-2 values (`ijkPQRtdmh` plus a `b` of size 1).

Metadata (`DBMetaData`), in addition to version 1's (`id`, `side`, child ids,
split plan, `local_to_global_t`, active and written slices, `num_vecs`,
`mass_label`, `Params`, displacements, momenta, phasings, `Config_info`):

- `format_version` = 3, `factorization` = `overlapping`
- `projector_type`, `num_intermediate_projectors`, `projector_size` (`P_b`),
  `projector_index` (text describing `o`), `merged_projector_size` (`M`)
- `projector_global_slices`, `projector_local_slices`, `hop_target_local_slices`
  (LEFT), `zeroed_link_local_slices`
- `projector_file` (colorvec file or SVD basis file) and `projector_checksums`
  (one per boundary; for distillation over the stored natural-order data, for
  SVD over the vectors read; identical on both children)
- `spin_components` (`all`, `dp_upper`, `dp_lower`), `spin_components_size`
  (`Ns_r`), `spin_projection_matrix_re` / `_im` (`B` row-major,
  `B[S * Ns_r + a]`), `spin_basis` (text)
- `antisymmetric_packing`, `packing_block_size` (`Bo`), `packing_num_blocks`
  (`nb`), `packing_num_block_triples` (`NB`), `packing_rule` (text)

LEFT and RIGHT files that are contracted together, and files that are averaged
over children, must agree in `M`, `spin_components` and the projector data;
`packing_block_size` may differ between files (each is unpacked with its own).

The optional `factorized_intermediate_file` writes `L~` or `R~` with order
`"nSoth"`: `n` distillation index, `S` distillation-side spin (all four, DR
basis), `o` merged projector index, `t` parent-global time, `h` phasing. LEFT
value `L~^{(n,S),o}(t)`, RIGHT value `R~^{o,(n,S)}(t)`. This file is unchanged
from version 2 (`format_version` 2). `write_baryon_tensor = false` writes only
this file.

## XML Input

```xml
<elem>
  <Name>FACTORIZED_BARYON_TENSOR_DISTILLATION_SUPERB</Name>
  <Frequency>1</Frequency>
  <Param>
    <Contractions>
      <mass_label>U-0.2050</mass_label>
      <num_vecs>64</num_vecs>
      <decay_dir>3</decay_dir>
      <max_rhs>4</max_rhs>
      <use_superb_format>true</use_superb_format>
      <output_file_is_local>false</output_file_is_local>
    </Contractions>
    <Propagator> ... </Propagator>      <!-- parent action, SIMPLE_FERM_STATE -->
    <BaryonElemental> ... </BaryonElemental>   <!-- as in version 1 -->
    <FactorizedTensor>
      <side>LEFT</side>                                         <!-- LEFT | RIGHT -->
      <projector_type>singular_vectors</projector_type>         <!-- distillation_vecs (default) | singular_vectors -->
      <num_intermediate_projectors>32</num_intermediate_projectors>  <!-- Nproj or R -->
      <projector_phase>0 0 0</projector_phase>                  <!-- distillation_vecs only, optional -->
      <max_output_gb>64</max_output_gb>
      <write_baryon_tensor>true</write_baryon_tensor>
      <spin_components>dp_upper</spin_components>               <!-- all (default) | dp_upper | dp_lower; requirement R1 -->
      <antisymmetric_packing>true</antisymmetric_packing>       <!-- default false; requirement R2 -->
      <packing_block_size>0</packing_block_size>                <!-- Bo, divides M; 0 = auto (nb <= 16) -->
    </FactorizedTensor>
  </Param>
  <NamedObject>
    <gauge_id>default_gauge_field</gauge_id>                    <!-- child config -->
    <colorvec_files><elem>child1_eigs.sdb</elem></colorvec_files>
    <projector_colorvec_files><elem>parent_eigs.sdb</elem></projector_colorvec_files>  <!-- distillation_vecs -->
    <svd_basis_file>parent_edge_svd.sdb</svd_basis_file>        <!-- singular_vectors -->
    <frozen_boundary_sidecar_file>parent.sidecar.xml</frozen_boundary_sidecar_file>
    <frozen_boundary_child_id>1</frozen_boundary_child_id>
    <factorized_tensor_file>left_child1.sdb</factorized_tensor_file>
    <factorized_intermediate_file>Ltilde_child1.sdb</factorized_intermediate_file>  <!-- optional -->
  </NamedObject>
</elem>
```

Input validation, before any solve: lattice = child size from the sidecar;
`decay_dir = Nd-1`; two frozen intervals of equal width `fw >= 3`;
`SIMPLE_FERM_STATE`; `num_intermediate_projectors > 0`; the projector file for
the chosen type is given (and readable at every `g_b`); for `singular_vectors`
also `cut_left = 0`, source child0, zero projector phase, `R <= 6 V3` and the
metadata checks above; `spin_components` is one of the three values; with
`antisymmetric_packing`, `left = middle = right` for every displacement entry
and `packing_block_size` divides `M`; the size guard.

## Downstream Contraction (Reference Only)

With `LEFT_{abc}`, `RIGHT_{abc}` read through the block layout (composite
indices `a = (i, P)` etc., spins in the stored basis `B`):

```text
Lc_{ijk}(t') = sum_{PQR} S^snk_{PQR} LEFT_{(i,P)(j,Q)(k,R)}(t')
Rc_{ijk}(t)  = sum_{PQR} conj(S^src_{PQR}) RIGHT_{(i,P)(j,Q)(k,R)}(t)
C~(t',t)     = sum_{ijk} Lc_{ijk}(t') [ Rc_{ijk}(t) - Rc_{ikj}(t) ]
```

`S^snk` and `S^src` are the operator spin tensors in the stored basis; they
relate to DR-basis tensors by `S^DR_{P'Q'R'} = sum_{PQR} S_{PQR} conj(B[P'][P])
conj(B[Q'][Q]) conj(B[R'][R])` (same map for both sides with the conjugation
conventions above). The exchange term swaps the merged projector indices of
slots 2 and 3 of RIGHT; the operator-side spins stay attached to the elemental
slots. Because `C~` is linear in LEFT and in RIGHT, tensors can be averaged
over children element by element before the contraction (two-level average).

## Validation

`tests/factorized_baryon_tensor/run_validation.sh` runs on a `4^3 x 16` weak-field
parent split with `cut0 = 0`, `cut1 = 8`, `fw = FROZEN_WIDTH` (default 3), with
the clover action and `SIMPLE_FERM_STATE`. The reference is the prototype's
overlapping path on the parent lattice. The checker
`mainprogs/tests/t_factorized_baryon_tensor.cc` compares the results.

1. **Full rank, distillation (`CHECK_PERAM`).** Canonical-basis colorvec file
   (`MAKE_BASIS_COLORVECS`) with `Nproj = Nc V3 = 192`, so `Pi = 1` on `w2`.
   `sum_o L~ R~` must equal the prototype with no projector
   (`num_intermediate_projectors = -1`) to solver precision.
2. **Full rank, singular vectors (`CHECK_PERAM`).** `EDGE_SVD_PROJECTORS_SUPERB`
   with rank `6 V3 = 384`. The right singular vectors span the spin half that
   the hop passes, so `D_{w1<-w2} Pi = D_{w1<-w2}`: must equal the same
   no-projector reference.
3. **Partial rank (`CHECK_PERAM`).** Laplacian projectors (`Nproj = 2`, with a
   nonzero `projector_phase`) and singular vectors (`R = 16`): must equal the
   prototype run with the same projector settings and files. This checks the
   parent-file readers, the even-odd conversion of the SVD basis, and the
   projector phase.
4. **Tensor assembly (`CHECK_TENSOR`)** for both projector types, with child
   colorvecs and the child `BARYON_MATELEM_COLORVEC_SUPERB` elementals.
5. **Fingerprint projector files (`COMPARE_INTERMEDIATES`).**
6. **Correlator (`CORRELATOR`):** LEFT x RIGHT (direct minus exchange) against
   the same correlator built from `tau~ = sum_o L~ R~` and the elementals.

Version 3 adds (Laplacian `Nproj = 2`, `M = 16`, and singular vectors `R = 8`,
`M = 16`):

7. **Spin reduction (`COMPARE_TENSORS`).** A `dp_upper` tensor (unpacked)
   against the `all` tensor of the same inputs, projected with `B` on the host.
8. **Antisymmetry premise (`COMPARE_TENSORS`, `check_antisymmetry`).** An
   unpacked `all` tensor computed with symmetric displacements (`0 0 0` and
   `1 1 1`) is checked for `T_{bac} = T_{acb} = -T_{abc}`.
9. **Packed tensors.** `CHECK_TENSOR` (host recomputation from the
   intermediates and the child elementals, with `B` applied) and
   `COMPARE_TENSORS` against the unpacked `all` tensor, for `dp_upper` with
   `Bo = 4` (`nb = 4`: diagonal, partly diagonal and off-diagonal blocks) and
   `all` with the automatic block size (`Bo = 1`, `nb = 16`), both sides; and
   singular vectors with `dp_upper`, `Bo = 4`.
10. **Correlator from reduced tensors (`CORRELATOR`).** Random operator spin
    tensors in the stored basis, contracted with packed LEFT and RIGHT, against
    the full-spin `tau~` reference with the spin tensors mapped to DR through
    `B`. This checks the spin convention end to end.
11. **Enforcement.** A packed run with the asymmetric displacement entry
    (`left 0, middle 1, right 0`) must abort.

## Later Optimizations

- Distillation projectors: use a spin basis adapted to the hop
  (`(1 +/- gamma_t)`), halving `P_b` (8x smaller tensors).
- Contract the operator-side spins with a fixed operator list at write time
  (64x smaller than `all` per operator row, but fixes the operators and needs
  their exact coefficients).
- Pack per displacement entry, so that runs mixing symmetric and asymmetric
  displacement entries can pack the symmetric ones.
- Exact `D_snk` (clover from the uncut field), once the solver supports it.

## Out Of Scope

- the non-overlapping factorization (version 1)
- the production LEFT x RIGHT contraction and its redstar integration
- singular-vector bases for source child1 or `cut_left != 0` (needs the basis
  job extended to that geometry)
- two-level estimators, more than two children, non-degenerate masses

## Changes From Version 2

| | version 2 | version 3 |
|---|---|---|
| tensor order | `ijkPQRtdmh` | `ijkPQRbtdmh` (`b` = block triple; size 1 when unpacked) |
| operator-side spins | 4 (DR) | 4 (DR), or 2 kept Dirac-Pauli components (`dp_upper` / `dp_lower`) |
| storage | full `M^3` | full, or block triples `alpha <= beta <= gamma` |
| assembly | one contraction per slot | one per slot and block (the same for `nb = 1`) |
| intermediate file | `nSoth`, version 2 | unchanged |
| tensor `format_version` | 2 | 3 |

## Changes From Version 1

| | version 1 | version 2 |
|---|---|---|
| factorization | `D11^-1 D10 D00^-1 D01 D11^-1` | `- D_snk^-1 D_{w1<-w2} Pi D_src^-1` |
| LEFT chain | `D00^-1`, hop, `D11^-1` (two stages) | hop, `D_snk^-1` (one stage) |
| RIGHT chain | `g5`, hop, `D11^-1`, `g5` | `g5 D_src^-1 g5` |
| cut links (local) | `fw-1`, `Lc-fw-1`, `Lc-1` | `0`, `Lc-2` |
| frozen width | `fw >= 1` | `fw >= 3` |
| fermion state | stout with no temporal smearing | `SIMPLE_FERM_STATE` |
| projectors | Laplacian per spin | Laplacian per spin or edge-SVD |
| tensor order | `ijkpqrPQRtdmh` | `ijkPQRtdmh` (merged index) |
| intermediate order | `nSoOth` | `nSoth` |

## Implementation Status

Implemented 2026-11-27 (version 3, on top of version 2):

- `lib/meas/inline/hadron/inline_factorized_baryon_tensor_distillation_superb_w.{h,cc}`:
  `spin_components`, `antisymmetric_packing`, `packing_block_size`; spin
  reduction of the intermediates before the assembly; block-wise assembly and
  writing (`ijkPQRbtdmh`, `format_version` 3); enforcement of R2 (displacement
  check before any solve, numerical antisymmetry check of the elementals,
  reported as `ElementalAntisymmetryCheck`); output-size estimate with the
  reduction factor.
- `lib/util/ferm/factorized_distillation.{h,cc}` (added): `SpinComponents`
  (basis `B` from `DiracToDRMat`, run-time check `gamma_4 B = +/- B`) and
  `BlockPacking` (block-triple enumeration and the unpacking rule).
- `mainprogs/tests/t_factorized_baryon_tensor.cc`: reads format 2 and 3 tensor
  files (unpacking on the host); `CHECK_TENSOR` with the spin reduction;
  new `COMPARE_TENSORS` (with `check_antisymmetry`); `CORRELATOR` with
  operators in the stored basis and a DR-mapped full-spin reference; the
  pairing check also compares `spin_components`.
- `tests/factorized_baryon_tensor/run_validation.sh`: step 7 (reductions) and
  the enforcement test.

Version-3 validation results (same setup as below, `cut1 = 7`, `fw = 3` and
`fw = 4`; Laplacian `Nproj = 2` and singular vectors `R = 8`, both `M = 16`):

| check | relative difference |
|---|---|
| `dp_upper` tensors vs host recomputation (unpacked and packed, both sides, both projector types) | 1e-15 to 1e-14 |
| packed `all` (`Bo = 1`, 16 blocks) vs host recomputation | 2e-14 |
| `dp_upper` unpacked vs `all` reduced on the host | 2e-15 |
| `dp_upper` packed (`Bo = 4`) and `all` packed vs unpacked `all` | 2e-14 |
| antisymmetry of the unpacked `all` tensor, symmetric displacements | 2e-14 |
| correlator from reduced/packed tensors vs full-spin `tau~` reference | 4e-14 |
| elemental antisymmetry check in the measurement | 4e-16 |
| packed run with displacement `0 1 0` | aborts before any solve |

Stored LEFT file sizes on the test lattice (`M = 16`, 2 displacements, 2
momenta, 6 time slices): `all` 101 MB, `dp_upper` 12.6 MB, `all` packed
(16 blocks) 23.8 MB, `dp_upper` packed (4 blocks) 4.0 MB. At this small `M`
the block overhead is larger than at production sizes (see "Output Size").

Implemented 2026-10-29 (version 2):

- `lib/meas/inline/hadron/inline_factorized_baryon_tensor_distillation_superb_w.{h,cc}`:
  overlapping chain for both sides, `projector_type`, `projector_phase`,
  `svd_basis_file`, merged projector index, formats `ijkPQRtdmh` / `nSoth`,
  `SIMPLE_FERM_STATE` check. The non-overlapping chain is removed.
- `lib/util/ferm/factorized_distillation.{h,cc}` (added, nothing existing
  changed): `overlapChildCutField`, `overlapChildCutSlices`,
  `checkEdgeSVDBasisInfoForChild`, `readEdgeSVDBasisForChild` (parent-global to
  child-local slice, even-odd parity swap, orthonormality check,
  layout-independent checksum).
- `mainprogs/tests/t_factorized_baryon_tensor.cc`: version-2 formats in
  `CHECK_PERAM`, `CHECK_TENSOR`, `COMPARE_INTERMEDIATES`, `CORRELATOR`; the pairing
  check also compares `projector_type`.
- `tests/factorized_baryon_tensor/run_validation.sh`: rewritten for version 2
  (`FROZEN_WIDTH`, `CUT1` options); the references are the prototype's
  overlapping path and `EDGE_SVD_PROJECTORS_SUPERB`.

Validation results (CPU build: OpenMPI, QDP++ `eloy/localbinarydb` parscalar,
superbblas, PRIMME; single rank), `4^3 x 16` weak-field parent, clover,
`SIMPLE_FERM_STATE`, antiperiodic time, `t_source = 5`:

| check | relative difference |
|---|---|
| full-rank distillation (`Nproj = 192`) vs prototype, no projector | 5e-12 |
| full-rank singular vectors (`R = 384`) vs prototype, no projector | 5e-12 |
| Laplacian `Nproj = 2`, phase `0 1 0`, vs prototype with the same projector | 2e-11 |
| singular vectors `R = 8` vs prototype with the same basis file | 1e-12 |
| LEFT/RIGHT tensors vs host recomputation (both projector types) | 1e-15 |
| LEFT x RIGHT correlator vs `tau~` + elementals (both types) | 1e-14 |
| fingerprint vs full-vector projector file | 2e-8 |

These were run for `cut1 = 8` (`fw = 3`) and `cut1 = 7` (`fw = 3, 4`; odd
parity offset on child1, odd child extents). The run also exercises the
prototype's overlapping and singular-vector paths and the edge-SVD job inside
Chroma with real solvers, which their specs list as not yet verified.

## Open Questions

None blocking. Provisional: the source child of a LEFT run is the other child;
`projector_phase` is accepted only for distillation vectors.
