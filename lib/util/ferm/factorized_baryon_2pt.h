// -*- C++ -*-
/*! \file
 * \brief Spin kernels and packed-block contraction for factorized baryon two-point functions
 *
 * Contracts a LEFT tensor (sink side, t') with a RIGHT tensor (source side, t) written by
 * FACTORIZED_BARYON_TENSOR_DISTILLATION_SUPERB (specs/hier/factorized_baryon_tensors.md) into
 *
 *   C(t',t) = sum_{ijk} Lc_{ijk}(t') [ Rc_{ijk}(t) - Rc_{ikj}(t) ]
 *   Lc_{ijk} = sum_{PQR} Ssnk_{PQR} LEFT_{(i,P)(j,Q)(k,R)},  Rc_{ijk} = sum_{PQR} conj(Ssrc_{PQR}) RIGHT_{...}
 *
 * (specs/hier/factorized_baryon_2pt_contraction.md). This header has no QDP/Chroma dependency so
 * that the kernel can be unit tested standalone.
 *
 * Conventions
 *  - A spin tensor S over the operator-side spins of the three quark slots is stored flat with
 *    the slot-1 spin fastest: S[P + n (Q + n R)], n = number of spin components.
 *  - A stored tensor element is addressed as in the file order "ijkPQRb": inside one stored block
 *    e = i + Bo (j + Bo (k + Bo s)), s = P + n (Q + n R).
 *  - Packing (as BlockPacking in factorized_distillation.h): the merged projector index is split
 *    into nb = M / Bo blocks; only block triples alpha <= beta <= gamma are stored, enumerated
 *    lexicographically with alpha outermost.
 *  - Slot 1 holds the d quark, slots 2 and 3 the two u quarks; the exchange term swaps slots 2, 3.
 */

#ifndef __factorized_baryon_2pt_h__
#define __factorized_baryon_2pt_h__

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace Chroma
{
  namespace FactorizedBaryon2pt
  {
    using cplx = std::complex<double>;

    //! Flat index of a spin triple, slot-1 spin fastest
    inline int sidx(int P, int Q, int R, int n) { return P + n * (Q + n * R); }

    //! Number of permutations of (a, b, c) that leave it unchanged
    inline int stabilizerSize(int a, int b, int c)
    {
      if (a == b && b == c)
	return 6;
      if (a == b || b == c || a == c)
	return 2;
      return 1;
    }

    //! The six permutations of three slots (pi[n] = slot read into position n)
    inline const std::array<std::array<int, 3>, 6>& slotPermutations()
    {
      static const std::array<std::array<int, 3>, 6> p = {
	{{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}}};
      return p;
    }

    //! S~_{PQR} = S_{PQR} + S_{PRQ}: source tensor with the exchange (slots 2 <-> 3) folded in.
    /*!
     * Valid when RIGHT is antisymmetric under swapping the composite (projector, spin) indices
     * of slots 2 and 3 (requirement R2 of the tensor spec): RIGHT_{a,c,b} = -RIGHT_{a,b,c}.
     */
    inline std::vector<cplx> foldExchange(const std::vector<cplx>& S, int n)
    {
      std::vector<cplx> r(S.size());
      for (int P = 0; P < n; ++P)
	for (int Q = 0; Q < n; ++Q)
	  for (int R = 0; R < n; ++R)
	    r[sidx(P, Q, R, n)] = S[sidx(P, Q, R, n)] + S[sidx(P, R, Q, n)];
      return r;
    }

    //! Symmetrized kernel K[s][s'] = sum_pi Ssnk[pi s] conj(Ssrc_folded[pi s'])  (n^3 x n^3, row-major)
    /*!
     * With w_b = 1/|Stab(block triple)|, C = sum_b w_b sum_{e in b} sum_{s,s'} LEFT[e,s] K[s][s']
     * RIGHT[e,s'] reproduces the direct-minus-exchange contraction over the full tensors when
     * LEFT and RIGHT are totally antisymmetric in the composite indices (R2).
     */
    inline std::vector<cplx> symmetrizedKernel(const std::vector<cplx>& Ssnk,
					       const std::vector<cplx>& Ssrc_folded, int n)
    {
      const int n3 = n * n * n;
      std::vector<cplx> K((std::size_t)n3 * n3, cplx(0));
      for (const auto& pi : slotPermutations())
	for (int P = 0; P < n; ++P)
	  for (int Q = 0; Q < n; ++Q)
	    for (int R = 0; R < n; ++R)
	    {
	      const int a[3] = {P, Q, R};
	      const cplx snk = Ssnk[sidx(a[pi[0]], a[pi[1]], a[pi[2]], n)];
	      if (snk == cplx(0))
		continue;
	      const int s = sidx(P, Q, R, n);
	      for (int P2 = 0; P2 < n; ++P2)
		for (int Q2 = 0; Q2 < n; ++Q2)
		  for (int R2 = 0; R2 < n; ++R2)
		  {
		    const int b[3] = {P2, Q2, R2};
		    K[(std::size_t)s * n3 + sidx(P2, Q2, R2, n)] +=
		      snk * std::conj(Ssrc_folded[sidx(b[pi[0]], b[pi[1]], b[pi[2]], n)]);
		  }
	    }
      return K;
    }

    //! Block triples alpha <= beta <= gamma of nb blocks, in storage order
    inline std::vector<std::array<int, 3>> blockTriples(int nb)
    {
      std::vector<std::array<int, 3>> r;
      for (int a = 0; a < nb; ++a)
	for (int b = a; b < nb; ++b)
	  for (int c = b; c < nb; ++c)
	    r.push_back({a, b, c});
      return r;
    }

    //! RHat[e, s] = w_b sum_s' K[s][s'] RIGHT[e, s'] for a chunk of stored blocks
    /*!
     * \param in      RIGHT values of `nblocks` consecutive stored blocks (layout ijkPQRb)
     * \param out     same layout
     * \param weights w_b of each block of the chunk
     * \param Bo3     Bo^3
     * \param n       number of spin components
     */
    inline void applyKernel(const cplx* in, cplx* out, const std::vector<cplx>& K,
			    const std::vector<double>& weights, std::size_t Bo3, int n)
    {
      const int n3 = n * n * n;
      // Nonzero pattern of K (the nucleon kernel is sparse)
      std::vector<std::vector<std::pair<int, cplx>>> rows(n3);
      for (int s = 0; s < n3; ++s)
	for (int s2 = 0; s2 < n3; ++s2)
	  if (K[(std::size_t)s * n3 + s2] != cplx(0))
	    rows[s].push_back({s2, K[(std::size_t)s * n3 + s2]});
      const std::size_t blk = Bo3 * n3;
      const std::ptrdiff_t nblocks = (std::ptrdiff_t)weights.size();
#pragma omp parallel for collapse(2) schedule(static)
      for (std::ptrdiff_t bb = 0; bb < nblocks; ++bb)
	for (int s = 0; s < n3; ++s)
	{
	  const cplx* ib = in + bb * blk;
	  cplx* ob = out + bb * blk + (std::size_t)s * Bo3;
	  const double w = weights[bb];
	  for (std::size_t e = 0; e < Bo3; ++e)
	    ob[e] = 0;
	  for (const auto& kv : rows[s])
	  {
	    const cplx f = w * kv.second;
	    const cplx* ib_s = ib + (std::size_t)kv.first * Bo3;
	    for (std::size_t e = 0; e < Bo3; ++e)
	      ob[e] += f * ib_s[e];
	  }
	}
    }

    //------------------------------------------------------------------------
    // Operators

    //! Built-in operator name
    inline const std::string& nucleonG1gName()
    {
      static const std::string n("NucleonMG1g1MxD0J0S");
      return n;
    }

    //! NucleonMG1g1MxD0J0S spin tensor in the four-component Dirac-Pauli basis (4^3 entries)
    /*!
     * S_{PQR} = (i sigma_2)_{QP} D_{R, lambda}: slot 1 = d, slots 2, 3 = u, all upper Dirac-Pauli
     * components (DP index 0 = (rho+, s+), 1 = (rho+, s-)). D is the 2x2 spin-1/2 rotation
     * D^{1/2}(R_p) in the (s+, s-) basis (identity at rest and for p along +z) and lambda = 0
     * (row 1) or 1 (row 2). (i sigma_2) = [[0, 1], [-1, 0]].
     */
    inline std::vector<cplx> nucleonSpinTensorDP(const std::array<cplx, 4>& D, int lambda)
    {
      if (lambda < 0 || lambda > 1)
	throw std::runtime_error("NucleonMG1g1MxD0J0S has rows 1 and 2");
      std::vector<cplx> S(64, cplx(0));
      const double isig2[2][2] = {{0, 1}, {-1, 0}};
      for (int P = 0; P < 2; ++P)
	for (int Q = 0; Q < 2; ++Q)
	  for (int R = 0; R < 2; ++R)
	    S[sidx(P, Q, R, 4)] = isig2[Q][P] * D[R * 2 + lambda];
      return S;
    }

    //! Map a DP-basis spin tensor (4^3) into the stored basis of a tensor file.
    /*!
     * \param S_DP  operator tensor in the Dirac-Pauli basis
     * \param U     DiracToDRMat as 4x4 row-major (U[S][a]: DR component S of DP basis vector a)
     * \param B     stored basis, Ns x n row-major (B[S * n + x])
     * \param n     number of stored spin components
     * \param resid (output) relative norm of the part of S outside the stored span (requirement R1)
     *
     * S_DR[P'Q'R'] = sum S_DP[abc] conj(U[P'][a]) conj(U[Q'][b]) conj(U[R'][c]) and
     * S_file[xyz] = sum S_DR[P'Q'R'] B[P'][x] B[Q'][y] B[R'][z], the inverse of the map the tensor
     * spec uses, S_DR = sum S_file conj(B) conj(B) conj(B).
     */
    inline std::vector<cplx> toStoredBasis(const std::vector<cplx>& S_DP,
					   const std::vector<cplx>& U, const std::vector<cplx>& B,
					   int n, double& resid)
    {
      const int Ns = 4;
      auto apply1 = [&](const std::vector<cplx>& in, int nin, int nout, auto&& coef) {
	// Contract each of the three slots: out[x y z] = sum_{abc} in[abc] coef(x,a) coef(y,b) coef(z,c)
	std::vector<cplx> t1((std::size_t)nout * nin * nin, 0), t2((std::size_t)nout * nout * nin, 0),
	  out((std::size_t)nout * nout * nout, 0);
	for (int x = 0; x < nout; ++x)
	  for (int a = 0; a < nin; ++a)
	  {
	    cplx c = coef(x, a);
	    if (c == cplx(0))
	      continue;
	    for (int b = 0; b < nin; ++b)
	      for (int cc = 0; cc < nin; ++cc)
		t1[x + nout * (b + nin * cc)] += c * in[a + nin * (b + nin * cc)];
	  }
	for (int y = 0; y < nout; ++y)
	  for (int b = 0; b < nin; ++b)
	  {
	    cplx c = coef(y, b);
	    if (c == cplx(0))
	      continue;
	    for (int x = 0; x < nout; ++x)
	      for (int cc = 0; cc < nin; ++cc)
		t2[x + nout * (y + nout * cc)] += c * t1[x + nout * (b + nin * cc)];
	  }
	for (int z = 0; z < nout; ++z)
	  for (int cc = 0; cc < nin; ++cc)
	  {
	    cplx c = coef(z, cc);
	    if (c == cplx(0))
	      continue;
	    for (int x = 0; x < nout; ++x)
	      for (int y = 0; y < nout; ++y)
		out[x + nout * (y + nout * z)] += c * t2[x + nout * (y + nout * cc)];
	  }
	return out;
      };
      std::vector<cplx> S_DR =
	apply1(S_DP, Ns, Ns, [&](int P, int a) { return std::conj(U[P * Ns + a]); });
      std::vector<cplx> S_file = apply1(S_DR, Ns, n, [&](int x, int P) { return B[P * n + x]; });
      std::vector<cplx> back =
	apply1(S_file, n, Ns, [&](int P, int x) { return std::conj(B[P * n + x]); });
      double num = 0, den = 0;
      for (std::size_t i = 0; i < S_DR.size(); ++i)
      {
	num += std::norm(S_DR[i] - back[i]);
	den += std::norm(S_DR[i]);
      }
      resid = den > 0 ? std::sqrt(num / den) : 0;
      return S_file;
    }

    //------------------------------------------------------------------------
    // Dense reference (validation and exchange_mode = explicit)

    //! Full (unpacked) tensor value at composite indices; layout i + M (j + M (k + M s))
    struct DenseTensor {
      int M = 0, n = 0;
      std::vector<cplx> data;
      std::size_t idx(int i, int j, int k, int s) const
      {
	return (std::size_t)i + M * ((std::size_t)j + M * ((std::size_t)k + (std::size_t)M * s));
      }
    };

    //! Unpack stored blocks (layout ijkPQRb, all NB triples) into a dense tensor
    inline DenseTensor unpack(const cplx* stored, int M, int Bo, int n)
    {
      DenseTensor r;
      r.M = M;
      r.n = n;
      const int n3 = n * n * n;
      r.data.assign((std::size_t)M * M * M * n3, 0);
      const int nb = M / Bo;
      std::vector<int> table((std::size_t)nb * nb * nb, -1);
      auto triples = blockTriples(nb);
      for (int t = 0; t < (int)triples.size(); ++t)
	table[((std::size_t)triples[t][0] * nb + triples[t][1]) * nb + triples[t][2]] = t;
      const std::size_t Bo3 = (std::size_t)Bo * Bo * Bo;
      for (int i = 0; i < M; ++i)
	for (int j = 0; j < M; ++j)
	  for (int k = 0; k < M; ++k)
	  {
	    const int o[3] = {i, j, k};
	    const int blk[3] = {i / Bo, j / Bo, k / Bo};
	    std::array<int, 3> perm = {0, 1, 2};
	    int sign = 1;
	    for (int a = 1; a < 3; ++a)
	      for (int b = a; b > 0 && blk[perm[b - 1]] > blk[perm[b]]; --b)
	      {
		std::swap(perm[b - 1], perm[b]);
		sign = -sign;
	      }
	    const int tri =
	      table[((std::size_t)blk[perm[0]] * nb + blk[perm[1]]) * nb + blk[perm[2]]];
	    const std::size_t e = (std::size_t)(o[perm[0]] % Bo) +
				  Bo * ((std::size_t)(o[perm[1]] % Bo) + Bo * (o[perm[2]] % Bo));
	    for (int P = 0; P < n; ++P)
	      for (int Q = 0; Q < n; ++Q)
		for (int R = 0; R < n; ++R)
		{
		  const int sp[3] = {P, Q, R};
		  const int s_st = sidx(sp[perm[0]], sp[perm[1]], sp[perm[2]], n);
		  r.data[r.idx(i, j, k, sidx(P, Q, R, n))] =
		    (double)sign * stored[tri * Bo3 * n3 + (std::size_t)s_st * Bo3 + e];
		}
	  }
      return r;
    }

    //! Explicit direct-minus-exchange contraction of dense tensors (as the checker's CORRELATOR)
    inline cplx contractExplicit(const DenseTensor& L, const DenseTensor& R,
				 const std::vector<cplx>& Ssnk, const std::vector<cplx>& Ssrc)
    {
      const int M = L.M, n = L.n, n3 = n * n * n;
      std::vector<cplx> Lc((std::size_t)M * M * M, 0), Rc((std::size_t)M * M * M, 0);
      for (int s = 0; s < n3; ++s)
      {
	const cplx a = Ssnk[s], b = std::conj(Ssrc[s]);
	for (std::size_t x = 0; x < Lc.size(); ++x)
	{
	  if (a != cplx(0))
	    Lc[x] += a * L.data[x + Lc.size() * s];
	  if (b != cplx(0))
	    Rc[x] += b * R.data[x + Rc.size() * s];
	}
      }
      cplx c = 0;
      for (int i = 0; i < M; ++i)
	for (int j = 0; j < M; ++j)
	  for (int k = 0; k < M; ++k)
	    c += Lc[i + (std::size_t)M * (j + (std::size_t)M * k)] *
		 (Rc[i + (std::size_t)M * (j + (std::size_t)M * k)] -
		  Rc[i + (std::size_t)M * (k + (std::size_t)M * j)]);
      return c;
    }
  }
}

#endif
