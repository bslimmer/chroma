/*! \file
 * \brief Contract factorized baryon LEFT / RIGHT tensors into nucleon two-point correlators
 *
 * Implements specs/hier/factorized_baryon_2pt_contraction.md (version 1). Modes:
 *
 *   CONTRACT            one LEFT tensor file (sink side) with one RIGHT tensor file (source side),
 *                       written by FACTORIZED_BARYON_TENSOR_DISTILLATION_SUPERB (single-child or
 *                       averaged, the program does not care), into the full matrix C(t', t) for
 *                       every channel (sink operator/row, source operator/row) and momentum.
 *                       Output: one SUPERB storage tensor (order "psoc") plus optional ensem .dat
 *                       files (per source time and/or source averaged).
 *   COMPARE             compare two CONTRACT outputs (same channels, momenta and slices)
 *   SYNTHETIC_TENSORS   write random LEFT / RIGHT tensor files with the layout and metadata of the
 *                       tensor measurement (totally antisymmetric, optional spin reduction and
 *                       packing) for testing without a lattice
 *
 * The contraction runs on the master node; all ranks take part in the (collective) file I/O.
 */

#include "chroma.h"

#ifdef BUILD_SB

#  include "util/ferm/superb_contractions.h"
#  include "util/ferm/factorized_distillation.h"
#  include "util/ferm/factorized_baryon_2pt.h"

#  include <array>
#  include <cerrno>
#  include <complex>
#  include <cstring>
#  include <fstream>
#  include <iomanip>
#  include <map>
#  include <memory>
#  include <random>
#  include <set>
#  include <sstream>
#  include <sys/stat.h>
#  include <vector>

using namespace Chroma;
using namespace Chroma::FactorizedBaryon2pt;

namespace
{
  const char* const tensor_tag = "/DBMetaData/tensorOrder";
  const char* const order3 = "ijkPQRbtdmh";
  const char* const order2 = "ijkPQRtdmh";
  const char* const corr_order = "psoc";

  using Vec3 = std::array<int, 3>;

  //--------------------------------------------------------------------------
  // Small helpers

  template <typename T>
  T readMeta(const std::string& md, const std::string& path)
  {
    std::istringstream is(md);
    XMLReader xml(is);
    T r;
    read(xml, path, r);
    return r;
  }

  bool hasMeta(const std::string& md, const std::string& path)
  {
    std::istringstream is(md);
    XMLReader xml(is);
    return xml.count(path) == 1;
  }

  std::string metaSubtree(const std::string& md, const std::string& path)
  {
    std::istringstream is(md);
    XMLReader xml(is);
    if (xml.count(path) != 1)
      return "";
    XMLReader sub(xml, path);
    std::ostringstream os;
    sub.print(os);
    return os.str();
  }

  std::vector<int> toStd(const multi1d<int>& v)
  {
    std::vector<int> r(v.size());
    for (int i = 0; i < v.size(); ++i)
      r[i] = v[i];
    return r;
  }

  Vec3 toVec3(const multi1d<int>& v, const std::string& what)
  {
    if (v.size() != 3)
      throw std::runtime_error(what + " must have three components");
    return {v[0], v[1], v[2]};
  }

  std::string vecStr(const Vec3& v, const char* sep = " ")
  {
    std::ostringstream os;
    os << v[0] << sep << v[1] << sep << v[2];
    return os.str();
  }

  void mkdirs(const std::string& path)
  {
    std::string cur;
    std::istringstream is(path);
    std::string part;
    if (!path.empty() && path[0] == '/')
      cur = "/";
    while (std::getline(is, part, '/'))
    {
      if (part.empty())
	continue;
      cur += part + "/";
      if (mkdir(cur.c_str(), 0755) != 0 && errno != EEXIST)
	throw std::runtime_error("cannot create directory " + cur);
    }
  }

  //! Optional element of an XML group
  template <typename T>
  void readOpt(XMLReader& xml, const std::string& path, T& v)
  {
    if (xml.count(path) == 1)
      read(xml, path, v);
  }

  //--------------------------------------------------------------------------
  // Tensor files

  struct TensorInput {
    std::string file, side, md, spin_name;
    int format = 3, M = 0, Bo = 0, nb = 0, NB = 0, n = 0, nd = 0, nm = 0, nh = 0, Lt = 0;
    std::vector<cplx> B; // Ns x n, row-major
    std::vector<int> written;
    std::vector<Vec3> moms, phasings;
    int d0 = -1;
    std::vector<std::array<int, 3>> triples;
    std::shared_ptr<SB::StorageTensor<11, SB::ComplexD>> st11;
    std::shared_ptr<SB::StorageTensor<10, SB::ComplexD>> st10;

    std::size_t blockElems() const { return (std::size_t)Bo * Bo * Bo * n * n * n; }
  };

  TensorInput openTensor(const std::string& file, int disp_override)
  {
    TensorInput f;
    f.file = file;
    std::size_t ndims;
    {
      superbblas::values_datatype values_dtype;
      std::vector<char> metadatav;
      std::vector<superbblas::IndexType> dimv;
      superbblas::read_storage_header(file.c_str(), superbblas::FastToSlow, values_dtype,
				      metadatav, dimv, MPI_COMM_WORLD);
      ndims = dimv.size();
    }
    std::map<char, int> dim;
    if (ndims == 11)
    {
      f.st11 = std::make_shared<SB::StorageTensor<11, SB::ComplexD>>(file, true, tensor_tag);
      f.md = f.st11->metadata;
      dim = f.st11->kvdim();
      f.format = 3;
    }
    else if (ndims == 10)
    {
      f.st10 = std::make_shared<SB::StorageTensor<10, SB::ComplexD>>(file, true, tensor_tag);
      f.md = f.st10->metadata;
      dim = f.st10->kvdim();
      f.format = 2;
    }
    else
      throw std::runtime_error(file + " is not a factorized baryon tensor file");

    const std::string& md = f.md;
    f.side = readMeta<std::string>(md, "/DBMetaData/side");
    f.n = dim.at('P');
    f.nd = dim.at('d');
    f.nm = dim.at('m');
    f.nh = dim.at('h');
    f.Lt = dim.at('t');
    if (f.format == 3)
    {
      if (readMeta<int>(md, "/DBMetaData/format_version") != 3)
	throw std::runtime_error(file + ": expected format_version 3");
      f.M = readMeta<int>(md, "/DBMetaData/merged_projector_size");
      f.Bo = readMeta<int>(md, "/DBMetaData/packing_block_size");
      f.NB = dim.at('b');
      if (f.Bo != dim.at('i'))
	throw std::runtime_error(file + ": packing_block_size differs from the stored block");
    }
    else
    {
      f.M = dim.at('i');
      f.Bo = f.M;
      f.NB = 1;
    }
    if (f.M % f.Bo != 0)
      throw std::runtime_error(file + ": block size does not divide M");
    f.nb = f.M / f.Bo;
    f.triples = blockTriples(f.nb);
    if ((int)f.triples.size() != f.NB)
      throw std::runtime_error(file + ": number of stored block triples is inconsistent");
    if (hasMeta(md, "/DBMetaData/factorization") &&
	readMeta<std::string>(md, "/DBMetaData/factorization") != "overlapping")
      throw std::runtime_error(file + ": factorization is not overlapping");

    f.spin_name = "all";
    if (hasMeta(md, "/DBMetaData/spin_components"))
      f.spin_name = readMeta<std::string>(md, "/DBMetaData/spin_components");
    FactorizedDistillation::SpinComponents spin(f.spin_name);
    if (spin.size != f.n)
      throw std::runtime_error(file + ": spin dimension does not match spin_components");
    f.B = spin.B;
    if (f.format == 3)
    {
      multi1d<double> bre = readMeta<multi1d<double>>(md, "/DBMetaData/spin_projection_matrix_re");
      multi1d<double> bim = readMeta<multi1d<double>>(md, "/DBMetaData/spin_projection_matrix_im");
      if (bre.size() != Ns * f.n || bim.size() != Ns * f.n)
	throw std::runtime_error(file + ": bad spin_projection_matrix size");
      for (int i = 0; i < Ns * f.n; ++i)
      {
	cplx b(bre[i], bim[i]);
	if (std::abs(b - spin.B[i]) > 1e-12)
	  throw std::runtime_error(file + ": stored spin basis differs from chroma's " +
				   f.spin_name + " basis");
	f.B[i] = b;
      }
    }

    f.written = toStd(readMeta<multi1d<int>>(md, "/DBMetaData/written_global_slices"));
    for (const auto& m : readMeta<std::vector<multi1d<int>>>(md, "/DBMetaData/moms"))
      f.moms.push_back(toVec3(m, "moms"));
    for (const auto& h : readMeta<std::vector<multi1d<int>>>(md, "/DBMetaData/phasings"))
      f.phasings.push_back(toVec3(h, "phasings"));
    if ((int)f.moms.size() != f.nm || (int)f.phasings.size() != f.nh)
      throw std::runtime_error(file + ": moms / phasings metadata do not match the tensor");

    // Displacement entry with no displacement on any quark
    if (disp_override >= 0)
      f.d0 = disp_override;
    else
    {
      if (!hasMeta(md, "/DBMetaData/displacements_left_middle_right"))
	throw std::runtime_error(
	  file + ": no displacements_left_middle_right metadata; set displacement_index");
      auto disps = readMeta<std::vector<std::vector<multi1d<int>>>>(
	md, "/DBMetaData/displacements_left_middle_right");
      for (int d = 0; d < (int)disps.size(); ++d)
      {
	bool zero = disps[d].size() == 3;
	for (const auto& q : disps[d])
	  zero = zero && (q.size() == 0 || (q.size() == 1 && q[0] == 0));
	if (zero)
	{
	  f.d0 = d;
	  break;
	}
      }
      if (f.d0 < 0)
	throw std::runtime_error(file + ": no displacement entry without displacement");
    }
    if (f.d0 >= f.nd)
      throw std::runtime_error(file + ": displacement index out of range");
    return f;
  }

  //! Read nbc consecutive stored blocks starting at b0 for one (t, d, m, h); master holds data
  void readBlocks(const TensorInput& f, int b0, int nbc, int t, int m, int h, cplx* out)
  {
    const std::size_t count = (std::size_t)nbc * f.blockElems();
    if (f.format == 3)
    {
      auto s = f.st11->kvslice_from_size(
	{{'b', b0}, {'t', t}, {'d', f.d0}, {'m', m}, {'h', h}},
	{{'b', nbc}, {'t', 1}, {'d', 1}, {'m', 1}, {'h', 1}});
      SB::Tensor<11, SB::ComplexD> T(order3, SB::kvcoors<11>(order3, s.kvdim()), SB::OnHost,
				     SB::OnMaster);
      T.set_zero();
      s.copyTo(T);
      auto loc = T.getLocal();
      if (loc)
	std::memcpy((void*)out, (const void*)loc.data(), count * sizeof(cplx));
    }
    else
    {
      auto s = f.st10->kvslice_from_size({{'t', t}, {'d', f.d0}, {'m', m}, {'h', h}},
					 {{'t', 1}, {'d', 1}, {'m', 1}, {'h', 1}});
      SB::Tensor<10, SB::ComplexD> T(order2, SB::kvcoors<10>(order2, s.kvdim()), SB::OnHost,
				     SB::OnMaster);
      T.set_zero();
      s.copyTo(T);
      auto loc = T.getLocal();
      if (loc)
	std::memcpy((void*)out, (const void*)loc.data(), count * sizeof(cplx));
    }
  }

  //! Abort unless LEFT and RIGHT can be contracted together
  void checkPair(const TensorInput& L, const TensorInput& R)
  {
    auto need = [](bool c, const std::string& what) {
      if (!c)
	throw std::runtime_error("LEFT/RIGHT mismatch: " + what);
    };
    need(L.side == "LEFT", "left_file has side " + L.side);
    need(R.side == "RIGHT", "right_file has side " + R.side);
    need(L.M == R.M, "merged_projector_size");
    need(L.n == R.n && L.spin_name == R.spin_name, "spin_components");
    for (std::size_t i = 0; i < L.B.size(); ++i)
      need(std::abs(L.B[i] - R.B[i]) < 1e-12, "spin_projection_matrix");
    need(L.Bo == R.Bo, "packing_block_size (version 1 needs equal block sizes)");
    need(L.Lt == R.Lt, "time extent");
    // (lattSize is the child lattice and differs between the two children)
    for (const char* key : {"/DBMetaData/projector_type", "/DBMetaData/mass_label"})
      if (hasMeta(L.md, key) || hasMeta(R.md, key))
	need(metaSubtree(L.md, key) == metaSubtree(R.md, key), key);
    for (const char* key : {"/DBMetaData/num_intermediate_projectors"})
      if (hasMeta(L.md, key) || hasMeta(R.md, key))
	need(readMeta<int>(L.md, key) == readMeta<int>(R.md, key), key);
    {
      const char* key = "/DBMetaData/projector_global_slices";
      need(toStd(readMeta<multi1d<int>>(L.md, key)) == toStd(readMeta<multi1d<int>>(R.md, key)),
	   key);
    }
    {
      auto a = readMeta<multi1d<double>>(L.md, "/DBMetaData/projector_checksums");
      auto b = readMeta<multi1d<double>>(R.md, "/DBMetaData/projector_checksums");
      need(a.size() == b.size(), "projector_checksums");
      for (int i = 0; i < a.size(); ++i)
	need(std::abs(a[i] - b[i]) <= 1e-12 * std::max(1.0, std::abs(a[i])),
	     "projector_checksums");
    }
    {
      const char* key = "/DBMetaData/GaugeSubdomainSplitInfo";
      if (hasMeta(L.md, key) || hasMeta(R.md, key))
	need(metaSubtree(L.md, key) == metaSubtree(R.md, key), "split plan");
    }
    if (hasMeta(L.md, "/DBMetaData/source_child_id") && hasMeta(R.md, "/DBMetaData/child_id"))
    {
      need(readMeta<int>(L.md, "/DBMetaData/source_child_id") ==
	     readMeta<int>(R.md, "/DBMetaData/child_id"),
	   "LEFT source_child_id vs RIGHT child_id");
      need(readMeta<int>(R.md, "/DBMetaData/sink_child_id") ==
	     readMeta<int>(L.md, "/DBMetaData/child_id"),
	   "RIGHT sink_child_id vs LEFT child_id");
    }
  }

  //--------------------------------------------------------------------------
  // Operators and channels

  struct OperatorSpec {
    std::string name;
    std::vector<int> rows; // 1-based
    cplx norm = 1;
    bool builtin = false;
    std::map<int, std::vector<cplx>> custom; // row -> DP tensor (4^3)
  };

  struct HelicityRotation {
    Vec3 mom;
    std::array<cplx, 4> D;
  };

  std::vector<OperatorSpec> readOperators(XMLReader& top)
  {
    std::vector<OperatorSpec> ops;
    XMLReader xo(top, "operators");
    const int nops = xo.count("elem");
    for (int i = 1; i <= nops; ++i)
    {
      XMLReader e(xo, "elem[" + std::to_string(i) + "]");
      OperatorSpec op;
      read(e, "name", op.name);
      multi1d<int> rows;
      read(e, "rows", rows);
      op.rows = toStd(rows);
      double nre = 1, nim = 0;
      readOpt(e, "norm_re", nre);
      readOpt(e, "norm_im", nim);
      op.norm = cplx(nre, nim);
      if (e.count("spin_tensor") == 1)
      {
	XMLReader st(e, "spin_tensor");
	const int nr = st.count("elem");
	for (int j = 1; j <= nr; ++j)
	{
	  XMLReader re(st, "elem[" + std::to_string(j) + "]");
	  int row;
	  read(re, "row", row);
	  std::vector<cplx> S(64, cplx(0));
	  std::vector<multi1d<double>> entries;
	  read(re, "entries", entries);
	  for (const auto& en : entries)
	  {
	    if (en.size() != 5)
	      throw std::runtime_error("spin_tensor entries are 'P Q R re im'");
	    int P = (int)en[0], Q = (int)en[1], R = (int)en[2];
	    if (P < 0 || P > 3 || Q < 0 || Q > 3 || R < 0 || R > 3)
	      throw std::runtime_error("spin_tensor indices are Dirac-Pauli indices 0..3");
	    S[sidx(P, Q, R, 4)] += cplx(en[3], en[4]);
	  }
	  op.custom[row] = S;
	}
	for (int r : op.rows)
	  if (op.custom.count(r) == 0)
	    throw std::runtime_error("operator " + op.name + ": no spin_tensor for row " +
				     std::to_string(r));
      }
      else
      {
	if (op.name != nucleonG1gName())
	  throw std::runtime_error("operator " + op.name +
				   " is not built in; give its spin_tensor");
	op.builtin = true;
	for (int r : op.rows)
	  if (r != 1 && r != 2)
	    throw std::runtime_error(nucleonG1gName() + " has rows 1 and 2");
      }
      ops.push_back(op);
    }
    if (ops.empty())
      throw std::runtime_error("no operators given");
    return ops;
  }

  //! Irrep part of the redstar name for the built-in operator (labels only)
  std::string irrepLabel(const Vec3& p)
  {
    int nz = (p[0] != 0) + (p[1] != 0) + (p[2] != 0);
    if (nz == 0)
      return "J1o2_G1g1";
    if (nz == 1)
      return "J1o2_H1o2D4E1";
    if (nz == 2)
      return "J1o2_H1o2D2E";
    return "J1o2_H1o2D3E1";
  }

  //! DP-basis tensor of operator `op`, row `row`, momentum p
  std::vector<cplx> operatorTensorDP(const OperatorSpec& op, int row, const Vec3& p,
				     const std::vector<HelicityRotation>& rots)
  {
    std::vector<cplx> S;
    if (!op.builtin)
      S = op.custom.at(row);
    else
    {
      std::array<cplx, 4> D = {1, 0, 0, 1};
      const bool identity = (p[0] == 0 && p[1] == 0 && p[2] >= 0);
      if (!identity)
      {
	bool found = false;
	for (const auto& r : rots)
	  if (r.mom == p)
	  {
	    D = r.D;
	    found = true;
	  }
	if (!found)
	  throw std::runtime_error("momentum " + vecStr(p) +
				   " needs a helicity_rotations entry (redstar reference rotation)");
      }
      S = nucleonSpinTensorDP(D, row - 1);
    }
    for (auto& v : S)
      v *= op.norm;
    return S;
  }

  struct Channel {
    int op_snk, row_snk, op_src, row_src;
  };

  std::string channelLabel(const std::vector<OperatorSpec>& ops, const Channel& c)
  {
    return ops[c.op_snk].name + "_r" + std::to_string(c.row_snk) + "__" + ops[c.op_src].name +
	   "_r" + std::to_string(c.row_src);
  }

  //! U = DiracToDRMat() as 4x4 row-major complex
  std::vector<cplx> diracToDR()
  {
    SpinMatrixD U = DiracToDRMat();
    std::vector<cplx> r(16);
    for (int S = 0; S < Ns; ++S)
      for (int a = 0; a < Ns; ++a)
      {
	ComplexD u = peekSpin(U, S, a);
	r[S * 4 + a] = cplx(toDouble(real(u)), toDouble(imag(u)));
      }
    return r;
  }

  //--------------------------------------------------------------------------
  // CONTRACT

  struct MomPair {
    Vec3 mom, phasing;
  };

  bool contract(XMLReader& top, XMLWriter& xml_out)
  {
    std::string left_file, right_file, output_file, cfg = "0", ensemble = "";
    read(top, "left_file", left_file);
    read(top, "right_file", right_file);
    read(top, "output_file", output_file);
    readOpt(top, "cfg", cfg);
    readOpt(top, "ensemble", ensemble);
    int disp_index = -1;
    readOpt(top, "displacement_index", disp_index);
    std::string exchange_mode = "folded", pairs_mode = "diagonal";
    readOpt(top, "exchange_mode", exchange_mode);
    readOpt(top, "operator_pairs", pairs_mode);
    double max_memory_gb = 16, r1_tol = 1e-10;
    readOpt(top, "max_memory_gb", max_memory_gb);
    readOpt(top, "r1_tolerance", r1_tol);
    if (exchange_mode != "folded" && exchange_mode != "explicit")
      throw std::runtime_error("exchange_mode must be folded or explicit");
    if (pairs_mode != "diagonal" && pairs_mode != "all")
      throw std::runtime_error("operator_pairs must be diagonal or all");

    TensorInput L = openTensor(left_file, disp_index), R = openTensor(right_file, disp_index);
    checkPair(L, R);
    const int Lt = L.Lt, n = L.n, n3 = n * n * n, M = L.M, Bo = L.Bo;

    // Time slices
    auto pickSlices = [&](const std::string& tag, const std::vector<int>& written) {
      std::vector<int> r;
      multi1d<int> req;
      if (top.count(tag) == 1)
	read(top, tag, req);
      if (req.size() == 0)
	return written;
      for (int t : toStd(req))
      {
	if (std::find(written.begin(), written.end(), t) == written.end())
	  throw std::runtime_error(tag + ": slice " + std::to_string(t) + " is not written");
	r.push_back(t);
      }
      return r;
    };
    const std::vector<int> snk = pickSlices("sink_slices", L.written);
    const std::vector<int> src = pickSlices("source_slices", R.written);
    const int nsnk = snk.size(), nsrc = src.size();
    if (nsnk == 0 || nsrc == 0)
      throw std::runtime_error("no sink or source slices");

    // Momenta
    std::vector<MomPair> moms;
    {
      XMLReader xm(top, "momenta");
      const int k = xm.count("elem");
      for (int i = 1; i <= k; ++i)
      {
	XMLReader e(xm, "elem[" + std::to_string(i) + "]");
	MomPair mp;
	multi1d<int> mom, ph;
	read(e, "mom", mom);
	mp.mom = toVec3(mom, "mom");
	mp.phasing = {0, 0, 0};
	if (e.count("phasing") == 1)
	{
	  read(e, "phasing", ph);
	  mp.phasing = toVec3(ph, "phasing");
	}
	moms.push_back(mp);
      }
      if (moms.empty())
	throw std::runtime_error("no momenta given");
    }
    auto findIdx = [](const std::vector<Vec3>& v, const Vec3& x, const std::string& what) {
      auto it = std::find(v.begin(), v.end(), x);
      if (it == v.end())
	throw std::runtime_error(what + " " + vecStr(x) + " is not in the tensor file");
      return (int)(it - v.begin());
    };

    std::vector<HelicityRotation> rots;
    if (top.count("helicity_rotations") == 1)
    {
      XMLReader xr(top, "helicity_rotations");
      for (int i = 1; i <= xr.count("elem"); ++i)
      {
	XMLReader e(xr, "elem[" + std::to_string(i) + "]");
	HelicityRotation hr;
	multi1d<int> mom;
	multi1d<double> dre, dim;
	read(e, "mom", mom);
	read(e, "D_re", dre);
	read(e, "D_im", dim);
	if (dre.size() != 4 || dim.size() != 4)
	  throw std::runtime_error("helicity_rotations D_re / D_im need 4 entries (row-major 2x2)");
	hr.mom = toVec3(mom, "mom");
	for (int j = 0; j < 4; ++j)
	  hr.D[j] = cplx(dre[j], dim[j]);
	rots.push_back(hr);
      }
    }

    // Operators and channels
    std::vector<OperatorSpec> ops = readOperators(top);
    std::vector<Channel> chans;
    for (int a = 0; a < (int)ops.size(); ++a)
      for (int ra : ops[a].rows)
	for (int b = 0; b < (int)ops.size(); ++b)
	  for (int rb : ops[b].rows)
	    if (pairs_mode == "all" || (a == b && ra == rb))
	      chans.push_back({a, ra, b, rb});
    const int nch = chans.size(), nc = moms.size();

    // Operator tensors in the stored basis, per (op, row, momentum); R1 check
    const std::vector<cplx> U = diracToDR();
    std::map<std::tuple<int, int, int>, std::vector<cplx>> Sfile;
    double r1_max = 0;
    for (int o = 0; o < (int)ops.size(); ++o)
      for (int r : ops[o].rows)
	for (int c = 0; c < nc; ++c)
	{
	  double resid;
	  auto S = toStoredBasis(operatorTensorDP(ops[o], r, moms[c].mom, rots), U, L.B, n, resid);
	  r1_max = std::max(r1_max, resid);
	  if (resid > r1_tol)
	    throw std::runtime_error("operator " + ops[o].name + " row " + std::to_string(r) +
				     " has spin components outside the stored basis (" +
				     L.spin_name + "), R1 residual " + std::to_string(resid) +
				     "; use tensors with spin_components = all");
	  Sfile[std::make_tuple(o, r, c)] = S;
	}

    QDPIO::cout << "factorized_baryon_2pt: M = " << M << ", spin components " << L.spin_name
		<< " (" << n << "), block size " << Bo << " (" << L.nb << " blocks, " << L.NB
		<< " stored triples), " << nsnk << " sink x " << nsrc << " source slices, " << nch
		<< " channels, " << nc << " momenta, exchange_mode " << exchange_mode
		<< ", max R1 residual " << r1_max << std::endl;

    // Result: corr[(c * nch + ch) * nsnk * nsrc + p * nsrc + s]
    std::vector<cplx> corr((std::size_t)nc * nch * nsnk * nsrc, cplx(0));
    auto cidx = [&](int c, int ch, int p, int s) {
      return (((std::size_t)c * nch + ch) * nsnk + p) * nsrc + s;
    };
    const bool master = Layout::primaryNode();
    const double budget = max_memory_gb * 1024.0 * 1024.0 * 1024.0;

    StopWatch sw;
    sw.reset();
    sw.start();
    double t_read = 0;
    for (int c = 0; c < nc; ++c)
    {
      const int mL = findIdx(L.moms, moms[c].mom, "momentum"),
		mR = findIdx(R.moms, moms[c].mom, "momentum");
      const int hL = findIdx(L.phasings, moms[c].phasing, "phasing"),
		hR = findIdx(R.phasings, moms[c].phasing, "phasing");

      if (exchange_mode == "explicit")
      {
	const double need =
	  (double)M * M * M * n3 * sizeof(cplx) * (nsnk + nsrc) + (double)L.NB * L.blockElems() * sizeof(cplx);
	if (need > budget)
	  throw std::runtime_error("exchange_mode explicit needs " + std::to_string(need / 1e9) +
				   " GB; it is meant for small validation tensors");
	std::vector<cplx> buf((std::size_t)L.NB * L.blockElems());
	std::vector<DenseTensor> Ld(nsnk), Rd(nsrc);
	for (int p = 0; p < nsnk; ++p)
	{
	  readBlocks(L, 0, L.NB, snk[p], mL, hL, buf.data());
	  if (master)
	    Ld[p] = unpack(buf.data(), M, Bo, n);
	}
	for (int s = 0; s < nsrc; ++s)
	{
	  readBlocks(R, 0, R.NB, src[s], mR, hR, buf.data());
	  if (master)
	    Rd[s] = unpack(buf.data(), M, Bo, n);
	}
	if (master)
	  for (int ch = 0; ch < nch; ++ch)
	  {
	    const auto& Ss = Sfile.at(std::make_tuple(chans[ch].op_snk, chans[ch].row_snk, c));
	    const auto& Sr = Sfile.at(std::make_tuple(chans[ch].op_src, chans[ch].row_src, c));
	    for (int p = 0; p < nsnk; ++p)
	      for (int s = 0; s < nsrc; ++s)
		corr[cidx(c, ch, p, s)] = contractExplicit(Ld[p], Rd[s], Ss, Sr);
	  }
	continue;
      }

      // Folded kernels of every channel
      std::vector<std::vector<cplx>> K(nch);
      for (int ch = 0; ch < nch; ++ch)
	K[ch] = symmetrizedKernel(
	  Sfile.at(std::make_tuple(chans[ch].op_snk, chans[ch].row_snk, c)),
	  foldExchange(Sfile.at(std::make_tuple(chans[ch].op_src, chans[ch].row_src, c)), n), n);

      // Chunks of stored blocks: LEFT (nsnk), RIGHT (nsrc) and RHat (nsrc) buffers
      const double per_block = (double)L.blockElems() * sizeof(cplx) * (nsnk + 2.0 * nsrc);
      int nbc = std::max(1, (int)std::min<double>(L.NB, std::floor(budget / per_block)));
      QDPIO::cout << "momentum " << vecStr(moms[c].mom) << " phasing " << vecStr(moms[c].phasing)
		  << ": " << (L.NB + nbc - 1) / nbc << " chunk(s) of up to " << nbc
		  << " block triples" << std::endl;
      const std::size_t Bo3 = (std::size_t)Bo * Bo * Bo;
      for (int b0 = 0; b0 < L.NB; b0 += nbc)
      {
	const int nbk = std::min(nbc, L.NB - b0);
	const std::size_t E = (std::size_t)nbk * L.blockElems();
	std::vector<cplx> Lb(master ? E * nsnk : E), Rb(master ? E * nsrc : E),
	  RH(master ? E * nsrc : 0);
	StopWatch sr;
	sr.reset();
	sr.start();
	for (int p = 0; p < nsnk; ++p)
	  readBlocks(L, b0, nbk, snk[p], mL, hL, Lb.data() + (master ? E * p : 0));
	for (int s = 0; s < nsrc; ++s)
	  readBlocks(R, b0, nbk, src[s], mR, hR, Rb.data() + (master ? E * s : 0));
	sr.stop();
	t_read += sr.getTimeInSeconds();
	if (!master)
	  continue;

	std::vector<double> w(nbk);
	for (int b = 0; b < nbk; ++b)
	{
	  const auto& tr = L.triples[b0 + b];
	  w[b] = 1.0 / stabilizerSize(tr[0], tr[1], tr[2]);
	}
	for (int ch = 0; ch < nch; ++ch)
	{
	  for (int s = 0; s < nsrc; ++s)
	    applyKernel(Rb.data() + E * s, RH.data() + E * s, K[ch], w, Bo3, n);
	  // corr[p][s] += sum_e Lb[p][e] RH[s][e]  (bilinear), tiled over e
	  const std::size_t tile = 2048;
	  const std::ptrdiff_t ntiles = (E + tile - 1) / tile;
	  std::vector<cplx> acc((std::size_t)nsnk * nsrc, cplx(0));
#  pragma omp parallel
	  {
	    std::vector<cplx> loc((std::size_t)nsnk * nsrc, cplx(0));
#  pragma omp for schedule(static)
	    for (std::ptrdiff_t ti = 0; ti < ntiles; ++ti)
	    {
	      const std::size_t e0 = ti * tile, e1 = std::min(E, e0 + tile);
	      for (int p = 0; p < nsnk; ++p)
	      {
		const cplx* lp = Lb.data() + E * p;
		for (int s = 0; s < nsrc; ++s)
		{
		  const cplx* rs = RH.data() + E * s;
		  cplx v = 0;
		  for (std::size_t e = e0; e < e1; ++e)
		    v += lp[e] * rs[e];
		  loc[(std::size_t)p * nsrc + s] += v;
		}
	      }
	    }
#  pragma omp critical
	    for (std::size_t i = 0; i < acc.size(); ++i)
	      acc[i] += loc[i];
	  }
	  for (int p = 0; p < nsnk; ++p)
	    for (int s = 0; s < nsrc; ++s)
	      corr[cidx(c, ch, p, s)] += acc[(std::size_t)p * nsrc + s];
	}
      }
    }
    sw.stop();
    QDPIO::cout << "factorized_baryon_2pt: contraction done in " << sw.getTimeInSeconds()
		<< " s (reading " << t_read << " s)" << std::endl;

    // Output storage tensor (sparse; only computed (t', t) blocks are written)
    {
      XMLBufferWriter mdx;
      push(mdx, "DBMetaData");
      write(mdx, "id", std::string("factorizedBaryon2pt"));
      write(mdx, "format_version", 1);
      write(mdx, "tensorOrder", std::string(corr_order));
      write(mdx, "value",
	    std::string("C(t',t) = sum_ijk Lc_ijk(t') [Rc_ijk(t) - Rc_ikj(t)], p = t' (sink), "
			"s = t (source), parent-global; o = channel; c = momentum/phasing"));
      {
	// spatial extent from the child lattice, time extent of the parent
	multi1d<int> latt = readMeta<multi1d<int>>(L.md, "/DBMetaData/lattSize");
	latt[latt.size() - 1] = Lt;
	write(mdx, "lattSize", latt);
      }
      write(mdx, "decay_dir", 3);
      write(mdx, "Lt", Lt);
      write(mdx, "ensemble", ensemble);
      write(mdx, "cfg", cfg);
      write(mdx, "exchange_mode", exchange_mode);
      {
	multi1d<int> a(nsnk), b(nsrc);
	for (int i = 0; i < nsnk; ++i)
	  a[i] = snk[i];
	for (int i = 0; i < nsrc; ++i)
	  b[i] = src[i];
	write(mdx, "sink_slices", a);
	write(mdx, "source_slices", b);
      }
      push(mdx, "channels");
      for (const auto& ch : chans)
      {
	push(mdx, "elem");
	write(mdx, "label", channelLabel(ops, ch));
	write(mdx, "sink_operator", ops[ch.op_snk].name);
	write(mdx, "sink_row", ch.row_snk);
	write(mdx, "source_operator", ops[ch.op_src].name);
	write(mdx, "source_row", ch.row_src);
	write(mdx, "sink_norm_re", ops[ch.op_snk].norm.real());
	write(mdx, "sink_norm_im", ops[ch.op_snk].norm.imag());
	write(mdx, "source_norm_re", ops[ch.op_src].norm.real());
	write(mdx, "source_norm_im", ops[ch.op_src].norm.imag());
	pop(mdx);
      }
      pop(mdx);
      push(mdx, "momenta");
      for (const auto& mp : moms)
      {
	push(mdx, "elem");
	multi1d<int> a(3), b(3);
	for (int i = 0; i < 3; ++i)
	{
	  a[i] = mp.mom[i];
	  b[i] = mp.phasing[i];
	}
	write(mdx, "mom", a);
	write(mdx, "phasing", b);
	write(mdx, "irrep_label_builtin", irrepLabel(mp.mom));
	pop(mdx);
      }
      pop(mdx);
      write(mdx, "max_R1_residual", r1_max);
      for (const TensorInput* f : {&L, &R})
      {
	push(mdx, f->side == "LEFT" ? "left_input" : "right_input");
	write(mdx, "file", f->file);
	write(mdx, "merged_projector_size", f->M);
	write(mdx, "spin_components", f->spin_name);
	write(mdx, "packing_block_size", f->Bo);
	write(mdx, "displacement_index", f->d0);
	for (const char* key :
	     {"child_id", "projector_type", "num_intermediate_projectors", "mass_label"})
	  if (hasMeta(f->md, std::string("/DBMetaData/") + key))
	    write(mdx, key, readMeta<std::string>(f->md, std::string("/DBMetaData/") + key));
	if (hasMeta(f->md, "/DBMetaData/projector_checksums"))
	  write(mdx, "projector_checksums",
		readMeta<multi1d<double>>(f->md, "/DBMetaData/projector_checksums"));
	pop(mdx);
      }
      pop(mdx);
      const std::string metadata = SB::broadcast(mdx.str());

      SB::StorageTensor<4, SB::ComplexD> st(
	output_file, metadata, corr_order,
	SB::kvcoors<4>(corr_order, {{'p', Lt}, {'s', Lt}, {'o', nch}, {'c', nc}}), SB::Sparse,
	SB::checksum_type::BlockChecksum);
      SB::Tensor<4, SB::ComplexD> T(corr_order,
				    SB::kvcoors<4>(corr_order, {{'p', 1}, {'s', 1}, {'o', nch}, {'c', nc}}),
				    SB::OnHost, SB::OnMaster);
      for (int p = 0; p < nsnk; ++p)
	for (int s = 0; s < nsrc; ++s)
	{
	  T.set_zero();
	  auto loc = T.getLocal();
	  if (loc)
	  {
	    SB::ComplexD* d = loc.data();
	    for (int c = 0; c < nc; ++c)
	      for (int ch = 0; ch < nch; ++ch)
		d[ch + (std::size_t)nch * c] = corr[cidx(c, ch, p, s)];
	  }
	  st.kvslice_from_size({{'p', snk[p]}, {'s', src[s]}}, {{'p', 1}, {'s', 1}}).copyFrom(T);
	}
      QDPIO::cout << "wrote " << output_file << std::endl;
    }

    // .dat export
    std::string dat_mode = "none", dat_dir = "dat";
    int dat_length = 0;
    bool common_sources = false;
    readOpt(top, "dat_mode", dat_mode);
    readOpt(top, "dat_dir", dat_dir);
    readOpt(top, "dat_length", dat_length);
    readOpt(top, "common_sources", common_sources);
    if (dat_mode != "none" && dat_mode != "per_source" && dat_mode != "source_avg" &&
	dat_mode != "both")
      throw std::runtime_error("dat_mode must be none, per_source, source_avg or both");
    if (dat_length <= 0)
      dat_length = Lt;
    if (dat_mode != "none" && master)
    {
      std::map<int, int> snk_pos;
      for (int p = 0; p < nsnk; ++p)
	snk_pos[snk[p]] = p;
      auto writeDat = [&](const std::string& path, const std::vector<cplx>& v) {
	std::ofstream os(path);
	if (!os)
	  throw std::runtime_error("cannot write " + path);
	os << "1 " << v.size() << " 1 0 1\n" << std::setprecision(16);
	for (std::size_t i = 0; i < v.size(); ++i)
	  os << i << " " << v[i].real() << " " << v[i].imag() << "\n";
      };
      for (int c = 0; c < nc; ++c)
      {
	const std::string ph = vecStr(moms[c].phasing, "~"), mo = vecStr(moms[c].mom, "~");
	const std::string stem = "corr~" + ph + "~" + ph + "~" + mo + "~" + mo + "_" + cfg;
	for (int ch = 0; ch < nch; ++ch)
	{
	  const std::string base = dat_dir + "/" + channelLabel(ops, chans[ch]);
	  if (dat_mode == "per_source" || dat_mode == "both")
	    for (int s = 0; s < nsrc; ++s)
	    {
	      std::vector<cplx> v(dat_length, cplx(0));
	      for (int i = 0; i < dat_length; ++i)
	      {
		auto it = snk_pos.find((src[s] + i) % Lt);
		if (it != snk_pos.end())
		  v[i] = corr[cidx(c, ch, it->second, s)];
	      }
	      const std::string dir = base + "/tsrc" + std::to_string(src[s]);
	      mkdirs(dir);
	      writeDat(dir + "/" + stem + ".dat", v);
	    }
	  if (dat_mode == "source_avg" || dat_mode == "both")
	  {
	    // sources contributing at each separation
	    std::vector<std::vector<int>> contrib(dat_length);
	    for (int i = 0; i < dat_length; ++i)
	      for (int s = 0; s < nsrc; ++s)
		if (snk_pos.count((src[s] + i) % Lt))
		  contrib[i].push_back(s);
	    if (common_sources)
	    {
	      std::set<int> common;
	      for (int s = 0; s < nsrc; ++s)
		common.insert(s);
	      for (const auto& cs : contrib)
		if (!cs.empty())
		{
		  std::set<int> keep;
		  for (int s : cs)
		    if (common.count(s))
		      keep.insert(s);
		  common = keep;
		}
	      if (common.empty())
		throw std::runtime_error("common_sources: no source reaches every separation");
	      for (auto& cs : contrib)
		if (!cs.empty())
		  cs.assign(common.begin(), common.end());
	    }
	    std::vector<cplx> v(dat_length, cplx(0));
	    for (int i = 0; i < dat_length; ++i)
	      for (int s : contrib[i])
		v[i] += corr[cidx(c, ch, snk_pos.at((src[s] + i) % Lt), s)] / (double)contrib[i].size();
	    const std::string dir = base + "/src_avg";
	    mkdirs(dir);
	    writeDat(dir + "/" + stem + ".dat", v);
	    std::ofstream os(dir + "/counts~" + ph + "~" + ph + "~" + mo + "~" + mo + "_" + cfg + ".txt");
	    os << "# separation number_of_sources source_slices\n";
	    for (int i = 0; i < dat_length; ++i)
	    {
	      os << i << " " << contrib[i].size();
	      for (int s : contrib[i])
		os << " " << src[s];
	      os << "\n";
	    }
	  }
	}
      }
      QDPIO::cout << "wrote .dat files under " << dat_dir << std::endl;
    }

    // Short summary in the XML output: the first sink slice of every source
    push(xml_out, "Contract");
    write(xml_out, "channels", nch);
    write(xml_out, "momenta", nc);
    write(xml_out, "sink_slices", nsnk);
    write(xml_out, "source_slices", nsrc);
    write(xml_out, "max_R1_residual", r1_max);
    pop(xml_out);
    return true;
  }

  //--------------------------------------------------------------------------
  // COMPARE

  struct CorrFile {
    std::shared_ptr<SB::StorageTensor<4, SB::ComplexD>> st;
    std::string md;
    std::vector<int> snk, src;
    int nch = 0, nc = 0;
  };

  CorrFile openCorr(const std::string& file)
  {
    CorrFile f;
    f.st = std::make_shared<SB::StorageTensor<4, SB::ComplexD>>(file, true, tensor_tag);
    f.md = f.st->metadata;
    auto dim = f.st->kvdim();
    f.nch = dim.at('o');
    f.nc = dim.at('c');
    f.snk = toStd(readMeta<multi1d<int>>(f.md, "/DBMetaData/sink_slices"));
    f.src = toStd(readMeta<multi1d<int>>(f.md, "/DBMetaData/source_slices"));
    return f;
  }

  std::vector<cplx> readCorrBlock(const CorrFile& f, int p, int s)
  {
    SB::Tensor<4, SB::ComplexD> T(corr_order,
				  SB::kvcoors<4>(corr_order, {{'p', 1}, {'s', 1}, {'o', f.nch}, {'c', f.nc}}),
				  SB::OnHost, SB::OnMaster);
    T.set_zero();
    f.st->kvslice_from_size({{'p', p}, {'s', s}}, {{'p', 1}, {'s', 1}}).copyTo(T);
    std::vector<cplx> r((std::size_t)f.nch * f.nc);
    auto loc = T.getLocal();
    if (loc)
      std::memcpy((void*)r.data(), (const void*)loc.data(), r.size() * sizeof(cplx));
    return r;
  }

  bool compare(XMLReader& top, XMLWriter& xml_out)
  {
    std::string fa, fb;
    read(top, "file_a", fa);
    read(top, "file_b", fb);
    double tol = 1e-10;
    readOpt(top, "tolerance", tol);
    CorrFile A = openCorr(fa), B = openCorr(fb);
    if (A.nch != B.nch || A.nc != B.nc || A.snk != B.snk || A.src != B.src)
      throw std::runtime_error("COMPARE: files differ in channels, momenta or slices");
    if (metaSubtree(A.md, "/DBMetaData/channels") != metaSubtree(B.md, "/DBMetaData/channels") ||
	metaSubtree(A.md, "/DBMetaData/momenta") != metaSubtree(B.md, "/DBMetaData/momenta"))
      throw std::runtime_error("COMPARE: channel or momentum lists differ");
    double max_ref = 0, max_diff = 0;
    std::size_t count = 0;
    for (int p : A.snk)
      for (int s : A.src)
      {
	auto a = readCorrBlock(A, p, s), b = readCorrBlock(B, p, s);
	for (std::size_t i = 0; i < a.size(); ++i)
	{
	  max_ref = std::max(max_ref, std::abs(a[i]));
	  max_diff = std::max(max_diff, std::abs(a[i] - b[i]));
	  ++count;
	}
      }
    const double rel = max_ref > 0 ? max_diff / max_ref : max_diff;
    const bool ok = rel <= tol && count > 0 && max_ref > 0;
    QDPIO::cout << "COMPARE " << fa << " vs " << fb << ": " << count << " values, max|a| "
		<< max_ref << ", max|a-b| " << max_diff << ", rel " << rel
		<< (ok ? "  PASS" : "  FAIL") << std::endl;
    push(xml_out, "Compare");
    write(xml_out, "count", (int)count);
    write(xml_out, "max_abs_ref", max_ref);
    write(xml_out, "max_abs_diff", max_diff);
    write(xml_out, "rel", rel);
    write(xml_out, "tolerance", tol);
    write(xml_out, "pass", ok);
    pop(xml_out);
    return ok;
  }

  //--------------------------------------------------------------------------
  // SYNTHETIC_TENSORS

  //! Random tensor, totally antisymmetric in the composite (o, spin) slot indices, all 4 spins
  DenseTensor syntheticDense(int M, unsigned seed)
  {
    const int n = Ns;
    std::mt19937 gen(seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    DenseTensor X;
    X.M = M;
    X.n = n;
    X.data.resize((std::size_t)M * M * M * n * n * n);
    for (auto& v : X.data)
      v = cplx(nd(gen), nd(gen));
    DenseTensor T = X;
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
		int q = 0;
		for (const auto& pi : slotPermutations())
		  v += (double)sgn[q++] *
		       X.data[X.idx(o[pi[0]], o[pi[1]], o[pi[2]], sidx(s[pi[0]], s[pi[1]], s[pi[2]], n))];
		T.data[T.idx(i, j, k, sidx(P, Q, R, n))] = v;
	      }
    return T;
  }

  bool synthetic(XMLReader& top, XMLWriter& xml_out)
  {
    std::string left_file, right_file, spin_name = "all";
    int M, Bo = 0, Lt, seed = 7, nproj = 1;
    read(top, "left_file", left_file);
    read(top, "right_file", right_file);
    read(top, "M", M);
    read(top, "Lt", Lt);
    readOpt(top, "packing_block_size", Bo);
    readOpt(top, "spin_components", spin_name);
    readOpt(top, "seed", seed);
    multi1d<int> sink_slices, source_slices;
    read(top, "sink_slices", sink_slices);
    read(top, "source_slices", source_slices);
    std::vector<multi1d<int>> moms;
    read(top, "moms", moms);
    if (Bo <= 0)
      Bo = M;
    if (M % Bo != 0)
      throw std::runtime_error("packing_block_size must divide M");
    FactorizedDistillation::SpinComponents spin(spin_name);
    const int n = spin.size, n3 = n * n * n, nb = M / Bo;
    auto triples = blockTriples(nb);
    const int NB = triples.size();
    const std::size_t Bo3 = (std::size_t)Bo * Bo * Bo;
    // displacement 1 = no displacement (entry 0 is a displaced one, to test the lookup)
    std::vector<std::vector<multi1d<int>>> disps(2);
    {
      multi1d<int> one(1), none(0);
      one[0] = 1;
      disps[0] = {one, one, one};
      disps[1] = {none, none, none};
    }
    std::vector<multi1d<int>> phasings(1, multi1d<int>(3));
    phasings[0] = 0;

    for (int side = 0; side < 2; ++side)
    {
      const bool is_left = side == 0;
      const multi1d<int>& slices = is_left ? sink_slices : source_slices;
      XMLBufferWriter mdx;
      push(mdx, "DBMetaData");
      write(mdx, "id", std::string("factorizedBaryonTensorSuperb"));
      write(mdx, "format_version", 3);
      write(mdx, "factorization", std::string("overlapping"));
      write(mdx, "synthetic", true);
      write(mdx, "side", std::string(is_left ? "LEFT" : "RIGHT"));
      multi1d<int> latt(4);
      latt[0] = latt[1] = latt[2] = 4;
      latt[3] = Lt;
      write(mdx, "lattSize", latt);
      write(mdx, "decay_dir", 3);
      write(mdx, "child_id", is_left ? 1 : 0);
      write(mdx, "source_child_id", 0);
      write(mdx, "sink_child_id", 1);
      write(mdx, "written_global_slices", slices);
      multi1d<int> pgs(2);
      pgs[0] = 2;
      pgs[1] = Lt / 2;
      write(mdx, "projector_global_slices", pgs);
      write(mdx, "projector_type", std::string("synthetic"));
      write(mdx, "num_intermediate_projectors", nproj);
      multi1d<double> cks(2);
      cks[0] = 1.25;
      cks[1] = 2.5;
      write(mdx, "projector_checksums", cks);
      write(mdx, "mass_label", std::string("synthetic"));
      write(mdx, "merged_projector_size", M);
      write(mdx, "spin_components", spin_name);
      write(mdx, "spin_components_size", n);
      {
	multi1d<double> bre(Ns * n), bim(Ns * n);
	for (int i = 0; i < Ns * n; ++i)
	{
	  bre[i] = spin.B[i].real();
	  bim[i] = spin.B[i].imag();
	}
	write(mdx, "spin_projection_matrix_re", bre);
	write(mdx, "spin_projection_matrix_im", bim);
      }
      write(mdx, "antisymmetric_packing", nb > 1);
      write(mdx, "packing_block_size", Bo);
      write(mdx, "packing_num_blocks", nb);
      write(mdx, "packing_num_block_triples", NB);
      write(mdx, "tensorOrder", std::string(order3));
      write(mdx, "displacements_left_middle_right", disps);
      write(mdx, "moms", moms);
      write(mdx, "phasings", phasings);
      pop(mdx);
      const std::string metadata = SB::broadcast(mdx.str());

      SB::StorageTensor<11, SB::ComplexD> st(
	is_left ? left_file : right_file, metadata, order3,
	SB::kvcoors<11>(order3, {{'i', Bo},
				 {'j', Bo},
				 {'k', Bo},
				 {'P', n},
				 {'Q', n},
				 {'R', n},
				 {'b', NB},
				 {'t', Lt},
				 {'d', 2},
				 {'m', (int)moms.size()},
				 {'h', 1}}),
	SB::Sparse, SB::checksum_type::BlockChecksum);
      SB::Tensor<11, SB::ComplexD> T(
	order3,
	SB::kvcoors<11>(order3, {{'i', Bo},
				 {'j', Bo},
				 {'k', Bo},
				 {'P', n},
				 {'Q', n},
				 {'R', n},
				 {'b', NB},
				 {'t', 1},
				 {'d', 1},
				 {'m', 1},
				 {'h', 1}}),
	SB::OnHost, SB::OnMaster);

      for (int t : toStd(slices))
	for (int d = 0; d < 2; ++d)
	  for (int m = 0; m < (int)moms.size(); ++m)
	  {
	    T.set_zero();
	    auto loc = T.getLocal();
	    if (loc)
	    {
	      const unsigned s0 = (unsigned)seed * 1000003u + (unsigned)side * 7919u +
				  (unsigned)t * 104729u + (unsigned)d * 1299709u + (unsigned)m * 15485863u;
	      DenseTensor F = syntheticDense(M, s0);
	      // spin reduction: LEFT with conj(B), RIGHT with B, on every slot
	      auto f = [&](int S, int a) {
		return is_left ? std::conj(spin.at(S, a)) : spin.at(S, a);
	      };
	      SB::ComplexD* out = loc.data();
	      for (int b = 0; b < NB; ++b)
		for (int x = 0; x < n; ++x)
		  for (int y = 0; y < n; ++y)
		    for (int z = 0; z < n; ++z)
		      for (int k = 0; k < Bo; ++k)
			for (int j = 0; j < Bo; ++j)
			  for (int i = 0; i < Bo; ++i)
			  {
			    const int gi = triples[b][0] * Bo + i, gj = triples[b][1] * Bo + j,
				      gk = triples[b][2] * Bo + k;
			    cplx v = 0;
			    for (int P = 0; P < Ns; ++P)
			      for (int Q = 0; Q < Ns; ++Q)
				for (int R = 0; R < Ns; ++R)
				{
				  const cplx fv = f(P, x) * f(Q, y) * f(R, z);
				  if (fv != cplx(0))
				    v += fv * F.data[F.idx(gi, gj, gk, sidx(P, Q, R, Ns))];
				}
			    out[(std::size_t)b * Bo3 * n3 + (std::size_t)sidx(x, y, z, n) * Bo3 +
				i + (std::size_t)Bo * (j + (std::size_t)Bo * k)] = v;
			  }
	    }
	    st.kvslice_from_size({{'t', t}, {'d', d}, {'m', m}, {'h', 0}},
				 {{'t', 1}, {'d', 1}, {'m', 1}, {'h', 1}})
	      .copyFrom(T);
	  }
      QDPIO::cout << "wrote synthetic " << (is_left ? "LEFT " : "RIGHT ")
		  << (is_left ? left_file : right_file) << " (M = " << M << ", " << spin_name
		  << ", block size " << Bo << ")" << std::endl;
    }
    push(xml_out, "Synthetic");
    write(xml_out, "M", M);
    write(xml_out, "packing_block_size", Bo);
    write(xml_out, "spin_components", spin_name);
    pop(xml_out);
    return true;
  }
}

int main(int argc, char* argv[])
{
  Chroma::initialize(&argc, &argv);
  START_CODE();

  bool ok = false;
  try
  {
    XMLReader xml_in(Chroma::getXMLInputFileName());
    XMLReader top(xml_in, "/FactorizedBaryon2pt");
    std::string mode;
    read(top, "Mode", mode);
    multi1d<int> nrow(Nd);
    nrow = 4;
    readOpt(top, "nrow", nrow);
    Layout::setLattSize(nrow);
    Layout::create();

    XMLFileWriter& xml_out = Chroma::getXMLOutputInstance();
    push(xml_out, "FactorizedBaryon2pt");
    write(xml_out, "Mode", mode);
    if (mode == "CONTRACT")
      ok = contract(top, xml_out);
    else if (mode == "COMPARE")
      ok = compare(top, xml_out);
    else if (mode == "SYNTHETIC_TENSORS")
      ok = synthetic(top, xml_out);
    else
      throw std::runtime_error("unknown Mode " + mode);
    QDPInternal::broadcast(ok);
    write(xml_out, "pass", ok);
    pop(xml_out);
  } catch (const std::exception& e)
  {
    QDPIO::cerr << "factorized_baryon_2pt: " << e.what() << std::endl;
    ok = false;
  } catch (const std::string& e)
  {
    QDPIO::cerr << "factorized_baryon_2pt: " << e << std::endl;
    ok = false;
  }

  QDPIO::cout << "factorized_baryon_2pt: " << (ok ? "PASS" : "FAIL") << std::endl;
  END_CODE();
  Chroma::finalize();
  return ok ? 0 : 1;
}

#else

#  include <iostream>
int main()
{
  std::cerr << "factorized_baryon_2pt requires a build with superbblas (BUILD_SB)" << std::endl;
  return 77;
}

#endif
