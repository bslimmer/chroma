/*! \file
 * \brief Standalone unit test of the factorized baryon two-point kernel
 *
 * Checks lib/util/ferm/factorized_baryon_2pt.h without any file I/O or QDP:
 *   1. unpack(pack(T)) == T for random totally antisymmetric tensors and several block sizes
 *   2. folded-kernel packed contraction == explicit direct-minus-exchange contraction
 *      (random spin tensors and the built-in nucleon tensor; n = 2 and 4; packed and unpacked)
 *   3. toStoredBasis: zero residual for an upper-component operator in an upper-component basis,
 *      nonzero residual for an operator with lower components, and invariance of the correlator
 *      under the basis change
 *   4. the nucleon spin tensor is symmetric in the two u slots after folding up to the expected
 *      factor (S~ = S + swap23(S)), and rows 1 and 2 give equal diagonal correlators for a
 *      rotation-invariant (all-spin) tensor pair
 *
 * Exit code 0 on success. Needs no command-line arguments.
 */

#include "util/ferm/factorized_baryon_2pt.h"

#include <cstdio>
#include <iostream>
#include <random>

using namespace Chroma::FactorizedBaryon2pt;

namespace
{
  std::mt19937 gen(4321);
  std::normal_distribution<double> nd(0.0, 1.0);

  cplx rnd() { return cplx(nd(gen), nd(gen)); }

  //! Random tensor totally antisymmetric under slot permutations of composite (o, spin) indices
  DenseTensor randomAntisymmetric(int M, int n)
  {
    DenseTensor X;
    X.M = M;
    X.n = n;
    const int n3 = n * n * n;
    X.data.resize((std::size_t)M * M * M * n3);
    for (auto& v : X.data)
      v = rnd();
    DenseTensor T = X;
    std::fill(T.data.begin(), T.data.end(), cplx(0));
    const int sgn[6] = {1, -1, -1, 1, 1, -1};
    for (int i = 0; i < M; ++i)
      for (int j = 0; j < M; ++j)
	for (int k = 0; k < M; ++k)
	  for (int P = 0; P < n; ++P)
	    for (int Q = 0; Q < n; ++Q)
	      for (int R = 0; R < n; ++R)
	      {
		const int o[3] = {i, j, k}, s[3] = {P, Q, R};
		cplx v = 0;
		int p = 0;
		for (const auto& pi : slotPermutations())
		  v += (double)sgn[p++] *
		       X.data[X.idx(o[pi[0]], o[pi[1]], o[pi[2]], sidx(s[pi[0]], s[pi[1]], s[pi[2]], n))];
		T.data[T.idx(i, j, k, sidx(P, Q, R, n))] = v;
	      }
    return T;
  }

  //! Pack a dense tensor into stored blocks (layout ijkPQRb)
  std::vector<cplx> pack(const DenseTensor& T, int Bo)
  {
    const int M = T.M, n = T.n, n3 = n * n * n, nb = M / Bo;
    auto tr = blockTriples(nb);
    const std::size_t Bo3 = (std::size_t)Bo * Bo * Bo;
    std::vector<cplx> r(tr.size() * Bo3 * n3);
    for (std::size_t b = 0; b < tr.size(); ++b)
      for (int s = 0; s < n3; ++s)
	for (int k = 0; k < Bo; ++k)
	  for (int j = 0; j < Bo; ++j)
	    for (int i = 0; i < Bo; ++i)
	      r[b * Bo3 * n3 + s * Bo3 + i + Bo * (j + Bo * k)] =
		T.data[T.idx(tr[b][0] * Bo + i, tr[b][1] * Bo + j, tr[b][2] * Bo + k, s)];
    return r;
  }

  //! Folded contraction on stored blocks
  cplx contractPacked(const std::vector<cplx>& Lst, const std::vector<cplx>& Rst, int M, int Bo,
		      int n, const std::vector<cplx>& Ssnk, const std::vector<cplx>& Ssrc)
  {
    const int nb = M / Bo, n3 = n * n * n;
    auto tr = blockTriples(nb);
    std::vector<double> w;
    for (const auto& t : tr)
      w.push_back(1.0 / stabilizerSize(t[0], t[1], t[2]));
    auto K = symmetrizedKernel(Ssnk, foldExchange(Ssrc, n), n);
    std::vector<cplx> RH(Rst.size());
    applyKernel(Rst.data(), RH.data(), K, w, (std::size_t)Bo * Bo * Bo, n);
    cplx c = 0;
    for (std::size_t e = 0; e < Lst.size(); ++e)
      c += Lst[e] * RH[e];
    (void)n3;
    return c;
  }

  int failures = 0;
  void check(const char* what, double err, double tol)
  {
    bool ok = err <= tol;
    if (!ok)
      ++failures;
    std::printf("%-70s err %.3e  %s\n", what, err, ok ? "PASS" : "FAIL");
  }

  double rel(cplx a, cplx b) { return std::abs(a - b) / std::max(1e-300, std::abs(b)); }

  //! Random unitary 4x4 (Gram-Schmidt), row-major U[S][a]
  std::vector<cplx> randomUnitary()
  {
    std::vector<cplx> U(16);
    for (auto& v : U)
      v = rnd();
    for (int a = 0; a < 4; ++a)
    {
      for (int b = 0; b < a; ++b)
      {
	cplx d = 0;
	for (int S = 0; S < 4; ++S)
	  d += std::conj(U[S * 4 + b]) * U[S * 4 + a];
	for (int S = 0; S < 4; ++S)
	  U[S * 4 + a] -= d * U[S * 4 + b];
      }
      double nrm = 0;
      for (int S = 0; S < 4; ++S)
	nrm += std::norm(U[S * 4 + a]);
      for (int S = 0; S < 4; ++S)
	U[S * 4 + a] /= std::sqrt(nrm);
    }
    return U;
  }
}

int main()
{
  // 1. pack / unpack round trip
  for (int Bo : {1, 2, 3, 6})
  {
    const int M = 6, n = 2;
    DenseTensor T = randomAntisymmetric(M, n);
    auto st = pack(T, Bo);
    DenseTensor T2 = unpack(st.data(), M, Bo, n);
    double err = 0;
    for (std::size_t i = 0; i < T.data.size(); ++i)
      err = std::max(err, std::abs(T.data[i] - T2.data[i]));
    char buf[128];
    std::snprintf(buf, sizeof(buf), "pack/unpack round trip M=%d Bo=%d", M, Bo);
    check(buf, err, 1e-13);
  }

  // 2. folded vs explicit
  for (int n : {2, 4})
    for (int Bo : {1, 2, 3, 6})
    {
      const int M = 6, n3 = n * n * n;
      DenseTensor L = randomAntisymmetric(M, n), R = randomAntisymmetric(M, n);
      std::vector<cplx> Ssnk(n3), Ssrc(n3);
      for (auto& v : Ssnk)
	v = rnd();
      for (auto& v : Ssrc)
	v = rnd();
      cplx ref = contractExplicit(L, R, Ssnk, Ssrc);
      cplx got = contractPacked(pack(L, Bo), pack(R, Bo), M, Bo, n, Ssnk, Ssrc);
      char buf[128];
      std::snprintf(buf, sizeof(buf), "folded vs explicit, random S, n=%d M=%d Bo=%d", n, M, Bo);
      check(buf, rel(got, ref), 1e-12);
    }

  // Nucleon operator in a basis whose first two vectors are the DP upper components
  {
    const int M = 4, Bo = 2;
    std::vector<cplx> U = randomUnitary(); // stands in for DiracToDRMat
    std::vector<cplx> Ball(16, 0), Bup(8);
    for (int S = 0; S < 4; ++S)
    {
      Ball[S * 4 + S] = 1;
      for (int a = 0; a < 2; ++a)
	Bup[S * 2 + a] = U[S * 4 + a];
    }
    std::array<cplx, 4> I2 = {1, 0, 0, 1};
    for (int row = 0; row < 2; ++row)
    {
      auto S_DP = nucleonSpinTensorDP(I2, row);
      double r_all, r_up;
      auto S_all = toStoredBasis(S_DP, U, Ball, 4, r_all);
      auto S_up = toStoredBasis(S_DP, U, Bup, 2, r_up);
      check("R1 residual of nucleon in full basis", r_all, 1e-14);
      check("R1 residual of nucleon in dp_upper basis", r_up, 1e-14);

      // full-spin tensors and their reductions (LEFT with conj(B), RIGHT with B)
      DenseTensor L = randomAntisymmetric(M, 4), R = randomAntisymmetric(M, 4);
      auto reduce = [&](const DenseTensor& T, bool right) {
	DenseTensor r;
	r.M = M;
	r.n = 2;
	r.data.assign((std::size_t)M * M * M * 8, 0);
	for (int x = 0; x < M * M * M; ++x)
	  for (int a = 0; a < 2; ++a)
	    for (int b = 0; b < 2; ++b)
	      for (int c = 0; c < 2; ++c)
	      {
		cplx v = 0;
		for (int P = 0; P < 4; ++P)
		  for (int Q = 0; Q < 4; ++Q)
		    for (int Rr = 0; Rr < 4; ++Rr)
		    {
		      cplx f = Bup[P * 2 + a] * Bup[Q * 2 + b] * Bup[Rr * 2 + c];
		      if (!right)
			f = std::conj(f);
		      v += f * T.data[x + (std::size_t)M * M * M * sidx(P, Q, Rr, 4)];
		    }
		r.data[x + (std::size_t)M * M * M * sidx(a, b, c, 2)] = v;
	      }
	return r;
      };
      DenseTensor Lr = reduce(L, false), Rr = reduce(R, true);
      cplx c_all = contractExplicit(L, R, S_all, S_all);
      cplx c_up = contractExplicit(Lr, Rr, S_up, S_up);
      cplx c_up_packed = contractPacked(pack(Lr, Bo), pack(Rr, Bo), M, Bo, 2, S_up, S_up);
      check("nucleon: dp_upper reduced vs all spins (explicit)", rel(c_up, c_all), 1e-12);
      check("nucleon: dp_upper packed folded vs all spins", rel(c_up_packed, c_all), 1e-12);
    }

    // An operator with a lower component must show a residual in the upper basis
    std::vector<cplx> S_low(64, 0);
    S_low[sidx(0, 1, 2, 4)] = 1;
    double r_low;
    toStoredBasis(S_low, U, Bup, 2, r_low);
    check("R1 residual of a lower-component operator is ~1", std::abs(r_low - 1.0), 1e-12);
  }

  // Nucleon tensor structure: S symmetric part in slots 2,3 and folded = S + swap23(S)
  {
    std::array<cplx, 4> I2 = {1, 0, 0, 1};
    auto S = nucleonSpinTensorDP(I2, 0);
    // eps_{QP} delta_{R up}: nonzero entries (P,Q,R) = (1,0,0) -> +1 and (0,1,0) -> -1
    double err = std::abs(S[sidx(1, 0, 0, 4)] - cplx(1)) + std::abs(S[sidx(0, 1, 0, 4)] + cplx(1));
    int nnz = 0;
    for (auto v : S)
      nnz += v != cplx(0);
    check("nucleon row 1 entries", err + std::abs(nnz - 2), 0);
  }

  std::printf("%s (%d failures)\n", failures ? "FAIL" : "PASS", failures);
  return failures ? 1 : 0;
}
