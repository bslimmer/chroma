/*! \file
 * \brief Checker for the child-local factorized baryon tensors
 *
 * Companion of FACTORIZED_BARYON_TENSOR_DISTILLATION_SUPERB
 * (specs/hier/factorized_baryon_tensors.md). Modes:
 *
 *   MAKE_BASIS_COLORVECS  write an s3t colorvec file whose vectors on every time slice are the
 *                    canonical basis e_{c,x} of the time-slice color space (test helper: with
 *                    num_intermediate_projectors equal to Nc * spatial volume the projector is the
 *                    identity, so the factorization becomes exact)
 *   EXPAND_COLORVECS read a colorvec file (for example a fingerprint s3t file) on a gauge
 *                    configuration and write the full vectors as a non-fingerprint s3t file
 *   REMAP_COLORVECS  write a child-local s3t colorvec file whose slices are copies of a
 *                    parent-lattice s3t colorvec file (test helper: lets child runs use exactly
 *                    the parent's vectors, so results can be compared with parent runs)
 *   CHECK_PERAM      tau~ = sum_o L~ R~ from the LEFT and RIGHT intermediate files against a
 *                    parent perambulator written by PROP_AND_MATELEM_DISTILLATION_SUPERB
 *                    (overlapping path)
 *   CHECK_TENSOR     recompute a LEFT or RIGHT tensor from its intermediate file and the child's
 *                    BARYON_MATELEM_COLORVEC_SUPERB elementals, and compare
 *   COMPARE_INTERMEDIATES  compare two L~ or R~ intermediate files on their written slices
 *                    (for example the same run with a full-vector and a fingerprint projector file)
 *   COMPARE_TENSORS  compare two LEFT or RIGHT tensor files of the same inputs: file_b (reduced
 *                    spins and/or packed) against file_a (all spins, reduced on the host with
 *                    file_b's basis); optionally check the slot antisymmetry of file_a
 *   CORRELATOR       contract a LEFT tensor with a RIGHT tensor (direct minus exchange term) for
 *                    random operator spin structures, and optionally compare with the same
 *                    correlator built from tau~ = sum_o L~ R~ and the elementals of both children
 *
 * File formats: intermediates "nSoth" (version 2); tensors "ijkPQRbtdmh" (version 3: spin
 * components and antisymmetric block packing, unpacked on reading) or "ijkPQRtdmh" (version 2),
 * with o / i,j,k the merged projector index.
 *
 * All the arithmetic is done on the master node with dense host copies; the checker is meant
 * for small validation lattices.
 */

#include "chroma.h"

#ifdef BUILD_SB

#  include "util/ferm/superb_contractions.h"
#  include "util/ferm/factorized_distillation.h"
#  include "meas/smear/link_smearing_aggregate.h"
#  include "util/gauge/gauge_startup.h"
#  include "util/gauge/gauge_subdomain_split.h"

#  include <complex>
#  include <iomanip>
#  include <map>
#  include <random>
#  include <set>
#  include <sstream>
#  include <vector>

using namespace Chroma;

namespace
{
  using cplx = std::complex<double>;

  //! Dense host copy of (a slice of) a storage tensor; only valid on the master node
  struct HostTensor {
    std::string order;
    std::map<char, int> dim;
    std::vector<cplx> data;
    std::map<char, std::size_t> stride;

    void setup(const std::string& o, const std::map<char, int>& d)
    {
      order = o;
      dim = d;
      std::size_t s = 1;
      for (char c : order)
      {
	stride[c] = s;
	s *= dim.at(c);
      }
      data.assign(s, cplx(0));
    }

    std::size_t idx(const std::map<char, int>& c) const
    {
      std::size_t r = 0;
      for (const auto& it : c)
	r += stride.at(it.first) * it.second;
      return r;
    }

    cplx at(const std::map<char, int>& c) const { return data[idx(c)]; }
  };

  //! Load a slice of a storage tensor into a dense host copy on the master node
  template <std::size_t N>
  HostTensor loadSlice(const std::string& file, const std::string& order_tag,
		       const std::map<char, int>& from, const std::map<char, int>& size,
		       std::string* metadata = nullptr)
  {
    SB::StorageTensor<N, SB::ComplexD> st(file, true, order_tag);
    if (metadata)
      *metadata = st.metadata;
    auto s = st.kvslice_from_size(from, size);
    auto kvdim = s.kvdim();
    SB::Tensor<N, SB::ComplexD> t(st.order, SB::kvcoors<N>(st.order, kvdim), SB::OnHost,
				  SB::OnMaster);
    t.set_zero();
    s.copyTo(t);

    HostTensor r;
    r.setup(st.order, kvdim);
    auto loc = t.getLocal();
    if (loc)
    {
      const SB::ComplexD* p = loc.data();
      for (std::size_t i = 0; i < r.data.size(); ++i)
	r.data[i] = p[i];
    }
    return r;
  }

  template <typename T>
  T readMeta(const std::string& metadata, const std::string& path)
  {
    std::istringstream is(metadata);
    XMLReader xml(is);
    T r;
    read(xml, path, r);
    return r;
  }

  struct Report {
    double max_abs_diff = 0;
    double max_abs_ref = 0;
    std::size_t count = 0;
    void add(cplx a, cplx ref)
    {
      max_abs_diff = std::max(max_abs_diff, std::abs(a - ref));
      max_abs_ref = std::max(max_abs_ref, std::abs(ref));
      ++count;
    }
    double rel() const { return max_abs_ref > 0 ? max_abs_diff / max_abs_ref : max_abs_diff; }
  };

  bool finish(const std::string& what, const Report& rep, double tol, XMLWriter& xml_out)
  {
    bool ok = rep.rel() <= tol && rep.count > 0;
    QDPIO::cout << what << ": compared " << rep.count << " values, max|ref|= " << rep.max_abs_ref
		<< " max|diff|= " << rep.max_abs_diff << " rel= " << rep.rel()
		<< (ok ? "  PASS" : "  FAIL") << std::endl;
    push(xml_out, what);
    write(xml_out, "count", (int)rep.count);
    write(xml_out, "max_abs_ref", rep.max_abs_ref);
    write(xml_out, "max_abs_diff", rep.max_abs_diff);
    write(xml_out, "rel", rep.rel());
    write(xml_out, "tolerance", tol);
    write(xml_out, "pass", ok);
    pop(xml_out);
    return ok;
  }

  GaugeSubdomainSplitPlan readPlan(const std::string& sidecar)
  {
    GaugeSubdomainSplitPlan plan;
    XMLReader in(sidecar);
    read(in, "/GaugeSubdomainSplitInfo", plan);
    return plan;
  }

  multi1d<int> childNrow(const GaugeSubdomainSplitPlan& plan, int child_id)
  {
    return child_id == 0 ? plan.child0_nrow : plan.child1_nrow;
  }

  multi1d<int> childL2G(const GaugeSubdomainSplitPlan& plan, int child_id)
  {
    return child_id == 0 ? plan.child0_local_to_global_t : plan.child1_local_to_global_t;
  }

  int localOf(const multi1d<int>& l2g, int g)
  {
    for (int t = 0; t < l2g.size(); ++t)
      if (l2g[t] == g)
	return t;
    return -1;
  }

  //! Metadata of a factorized intermediate / tensor file
  struct FactMeta {
    std::string side, projector_type, spin_components;
    int child_id, source_child_id, sink_child_id, num_vecs, nproj;
    multi1d<int> l2g, proj_slices;
    multi1d<double> proj_checksums;
  };

  FactMeta readFactMeta(const std::string& md)
  {
    FactMeta m;
    m.side = readMeta<std::string>(md, "/DBMetaData/side");
    m.projector_type = readMeta<std::string>(md, "/DBMetaData/projector_type");
    m.child_id = readMeta<int>(md, "/DBMetaData/child_id");
    m.source_child_id = readMeta<int>(md, "/DBMetaData/source_child_id");
    m.sink_child_id = readMeta<int>(md, "/DBMetaData/sink_child_id");
    m.nproj = readMeta<int>(md, "/DBMetaData/num_intermediate_projectors");
    m.l2g = readMeta<multi1d<int>>(md, "/DBMetaData/local_to_global_t");
    m.proj_slices = readMeta<multi1d<int>>(md, "/DBMetaData/projector_global_slices");
    m.proj_checksums = readMeta<multi1d<double>>(md, "/DBMetaData/projector_checksums");
    m.spin_components = "all";
    {
      std::istringstream is(md);
      XMLReader xml(is);
      if (xml.count("/DBMetaData/spin_components") == 1)
	read(xml, "/DBMetaData/spin_components", m.spin_components);
    }
    return m;
  }

  //--------------------------------------------------------------------------
  // Tensor files (format 2: ijkPQRtdmh; format 3: ijkPQRbtdmh, possibly packed)

  //! Layout of a LEFT / RIGHT tensor file
  struct TensorFile {
    std::string file, order, side;
    int format = 2, M = 0, Nsr = Ns, nd = 0, nm = 0;
    FactorizedDistillation::SpinComponents spin;
    FactorizedDistillation::BlockPacking packing;
    std::string metadata;
  };

  TensorFile openTensorFile(const std::string& file)
  {
    const char* tag = "/DBMetaData/tensorOrder";
    TensorFile tf;
    tf.file = file;
    std::string md;
    // Number of dimensions of the stored tensor: 11 (format 3) or 10 (format 2)
    std::size_t ndims;
    {
      superbblas::values_datatype values_dtype;
      std::vector<char> metadatav;
      std::vector<superbblas::IndexType> dimv;
      superbblas::read_storage_header(file.c_str(), superbblas::FastToSlow, values_dtype,
				      metadatav, dimv, MPI_COMM_WORLD);
      ndims = dimv.size();
    }
    if (ndims == 11)
    {
      SB::StorageTensor<11, SB::ComplexD> st(file, true, tag);
      tf.order = st.order;
      md = st.metadata;
      tf.format = 3;
      auto dim = st.kvdim();
      tf.Nsr = dim.at('P');
      tf.nd = dim.at('d');
      tf.nm = dim.at('m');
      tf.metadata = md;
      tf.M = readMeta<int>(md, "/DBMetaData/merged_projector_size");
      tf.packing = FactorizedDistillation::BlockPacking(
	tf.M, readMeta<int>(md, "/DBMetaData/packing_block_size"));
      if (tf.packing.Bo != dim.at('i') || tf.packing.NB != dim.at('b'))
	throw std::runtime_error("inconsistent packing metadata in " + file);
    }
    else if (ndims == 10)
    {
      SB::StorageTensor<10, SB::ComplexD> st(file, true, tag);
      tf.order = st.order;
      md = st.metadata;
      tf.format = 2;
      auto dim = st.kvdim();
      tf.M = dim.at('i');
      tf.Nsr = dim.at('P');
      tf.nd = dim.at('d');
      tf.nm = dim.at('m');
      tf.metadata = md;
      tf.packing = FactorizedDistillation::BlockPacking(tf.M, tf.M);
    }
    else
      throw std::runtime_error(file + " is not a factorized baryon tensor file");
    tf.side = readMeta<std::string>(md, "/DBMetaData/side");
    tf.spin = FactorizedDistillation::SpinComponents(readFactMeta(md).spin_components);
    if (tf.spin.size != tf.Nsr)
      throw std::runtime_error("spin dimension does not match spin_components in " + file);
    // The stored basis must be the one this checker builds
    if (tf.format == 3)
    {
      multi1d<double> bre = readMeta<multi1d<double>>(md, "/DBMetaData/spin_projection_matrix_re");
      multi1d<double> bim = readMeta<multi1d<double>>(md, "/DBMetaData/spin_projection_matrix_im");
      for (int i = 0; i < Ns * tf.Nsr; ++i)
	if (std::abs(cplx(bre[i], bim[i]) - tf.spin.B[i]) > 1e-12)
	  throw std::runtime_error("stored spin projection matrix differs in " + file);
    }
    return tf;
  }

  //! Dense host copy of one (t, h) slice of a tensor file, unpacked
  struct DenseTensor {
    int M = 0, Nsr = 0, nd = 0, nm = 0;
    std::vector<cplx> data;
    std::size_t idx(int i, int j, int k, int P, int Q, int R, int d, int m) const
    {
      return (((((((std::size_t)m * nd + d) * Nsr + R) * Nsr + Q) * Nsr + P) * M + k) * M + j) *
	       M +
	     i;
    }
    cplx at(int i, int j, int k, int P, int Q, int R, int d, int m) const
    {
      return data[idx(i, j, k, P, Q, R, d, m)];
    }
  };

  DenseTensor loadDense(const TensorFile& tf, int t, int h)
  {
    const char* tag = "/DBMetaData/tensorOrder";
    DenseTensor r;
    r.M = tf.M;
    r.Nsr = tf.Nsr;
    r.nd = tf.nd;
    r.nm = tf.nm;
    r.data.assign((std::size_t)tf.M * tf.M * tf.M * tf.Nsr * tf.Nsr * tf.Nsr * tf.nd * tf.nm, 0);
    HostTensor H =
      tf.format == 3
	? loadSlice<11>(tf.file, tag, {{'t', t}, {'h', h}}, {{'t', 1}, {'h', 1}})
	: loadSlice<10>(tf.file, tag, {{'t', t}, {'h', h}}, {{'t', 1}, {'h', 1}});
    if (!Layout::primaryNode())
      return r;
    const auto& pk = tf.packing;
    const std::size_t si = H.stride.at('i'), sj = H.stride.at('j'), sk = H.stride.at('k'),
		      sP = H.stride.at('P'), sQ = H.stride.at('Q'), sR = H.stride.at('R'),
		      sd = H.stride.at('d'), sm = H.stride.at('m');
    const std::size_t sb = tf.format == 3 ? H.stride.at('b') : 0;
    for (int m = 0; m < tf.nm; ++m)
      for (int d = 0; d < tf.nd; ++d)
	for (int i = 0; i < tf.M; ++i)
	  for (int j = 0; j < tf.M; ++j)
	    for (int k = 0; k < tf.M; ++k)
	    {
	      int triple, sign;
	      std::array<int, 3> perm;
	      pk.locate(i, j, k, triple, perm, sign);
	      const int o[3] = {i, j, k};
	      for (int P = 0; P < tf.Nsr; ++P)
		for (int Q = 0; Q < tf.Nsr; ++Q)
		  for (int R = 0; R < tf.Nsr; ++R)
		  {
		    const int sp[3] = {P, Q, R};
		    std::size_t x = sb * triple + sd * d + sm * m;
		    x += si * (o[perm[0]] % pk.Bo) + sj * (o[perm[1]] % pk.Bo) +
			 sk * (o[perm[2]] % pk.Bo);
		    x += sP * sp[perm[0]] + sQ * sp[perm[1]] + sR * sp[perm[2]];
		    r.data[r.idx(i, j, k, P, Q, R, d, m)] = (double)sign * H.data[x];
		  }
	    }
    return r;
  }

  //! Reduce the spin of a full-spin dense tensor with the basis B of `spin`
  //! (LEFT: conj(B) on each slot; RIGHT: B on each slot)
  DenseTensor reduceSpin(const DenseTensor& a, const FactorizedDistillation::SpinComponents& spin,
			 bool is_right)
  {
    if (a.Nsr != Ns)
      throw std::runtime_error("reduceSpin needs a tensor with all spin components");
    DenseTensor r = a;
    r.Nsr = spin.size;
    r.data.assign((std::size_t)a.M * a.M * a.M * r.Nsr * r.Nsr * r.Nsr * a.nd * a.nm, 0);
    if (!Layout::primaryNode())
      return r;
    auto f = [&](int S, int x) { return is_right ? spin.at(S, x) : std::conj(spin.at(S, x)); };
    for (int m = 0; m < a.nm; ++m)
      for (int d = 0; d < a.nd; ++d)
	for (int i = 0; i < a.M; ++i)
	  for (int j = 0; j < a.M; ++j)
	    for (int k = 0; k < a.M; ++k)
	      for (int x = 0; x < r.Nsr; ++x)
		for (int y = 0; y < r.Nsr; ++y)
		  for (int z = 0; z < r.Nsr; ++z)
		  {
		    cplx v = 0;
		    for (int P = 0; P < Ns; ++P)
		      for (int Q = 0; Q < Ns; ++Q)
			for (int R = 0; R < Ns; ++R)
			  v += f(P, x) * f(Q, y) * f(R, z) * a.at(i, j, k, P, Q, R, d, m);
		    r.data[r.idx(i, j, k, x, y, z, d, m)] = v;
		  }
    return r;
  }

  bool checkPairing(const FactMeta& left, const FactMeta& right)
  {
    bool ok = left.side == "LEFT" && right.side == "RIGHT" &&
	      left.source_child_id == right.child_id && right.sink_child_id == left.child_id &&
	      left.nproj == right.nproj && left.projector_type == right.projector_type &&
	      left.spin_components == right.spin_components &&
	      left.proj_slices.size() == 2 &&
	      right.proj_slices.size() == 2;
    for (int b = 0; ok && b < 2; ++b)
      ok = left.proj_slices[b] == right.proj_slices[b] &&
	   std::abs(left.proj_checksums[b] - right.proj_checksums[b]) <=
	     1e-12 * std::max(1.0, std::abs(left.proj_checksums[b]));
    QDPIO::cout << "LEFT/RIGHT pairing (sides, children, projector type, spin components, "
		   "slices and checksums): "
		<< (ok ? "consistent" : "INCONSISTENT") << std::endl;
    return ok;
  }

  //--------------------------------------------------------------------------
  // Colorvec s3t files

  //! Metadata of a (non-fingerprint) s3t colorvec file, as written by createColorvecStorage
  std::string colorvecMetadata(int num_vecs, const std::string& note, bool fingerprint = false,
			       const std::string& link_smear_xml =
				 "<LinkSmearing><LinkSmearingType>NONE</LinkSmearingType>"
				 "</LinkSmearing>")
  {
    XMLBufferWriter file_xml;
    push(file_xml, "MODMetaData");
    write(file_xml, "id", std::string("eigenVecsTimeSlice"));
    multi1d<int> spatialLayout(3);
    for (int d = 0; d < 3; ++d)
      spatialLayout[d] = Layout::lattSize()[d];
    write(file_xml, "lattSize", spatialLayout);
    write(file_xml, "decay_dir", 3);
    write(file_xml, "num_vecs", num_vecs);
    write(file_xml, "order", std::string("cxyztn"));
    write(file_xml, "fingerprint", fingerprint);
    write(file_xml, "note", note);
    file_xml << link_smear_xml;
    pop(file_xml);
    return SB::broadcast(file_xml.str());
  }

  //--------------------------------------------------------------------------
  // MAKE_BASIS_COLORVECS

  bool makeBasisColorvecs(XMLReader& in, XMLWriter& xml_out)
  {
    std::string out_file;
    read(in, "colorvec_file", out_file);
    const int X = Layout::lattSize()[0], Y = Layout::lattSize()[1], Z = Layout::lattSize()[2];
    const int Lt = Layout::lattSize()[3];
    const int num_vecs = Nc * X * Y * Z;

    const std::string order = "cxyztn";
    SB::StorageTensor<Nd + 2, SB::ComplexD> sto(
      out_file, colorvecMetadata(num_vecs, "canonical basis written by t_factorized_baryon_tensor"),
      order, SB::latticeSize<Nd + 2>(order, {{'n', num_vecs}, {'x', X}}), SB::Sparse,
      superbblas::BlockChecksum);

    // One time slice with all the vectors: natural order cxyzn, vector n = c + Nc * site
    SB::Tensor<Nd + 1, SB::ComplexD> tnat(
      "cxyzn", SB::latticeSize<Nd + 1>("cxyzn", {{'x', X}, {'n', num_vecs}}), SB::OnHost,
      SB::OnMaster);
    tnat.set_zero();
    {
      auto loc = tnat.getLocal();
      if (loc)
	for (int n = 0; n < num_vecs; ++n)
	  loc.data()[(std::size_t)n + (std::size_t)num_vecs * n] = SB::ComplexD(1);
    }
    for (int t = 0; t < Lt; ++t)
      sto.kvslice_from_size({{'t', t}}, {{'t', 1}}).copyFrom(tnat);

    push(xml_out, "MakeBasisColorvecs");
    write(xml_out, "colorvec_file", out_file);
    write(xml_out, "num_vecs", num_vecs);
    pop(xml_out);
    QDPIO::cout << "MAKE_BASIS_COLORVECS: wrote " << num_vecs << " vectors per slice to "
		<< out_file << std::endl;
    return true;
  }

  //--------------------------------------------------------------------------
  // EXPAND_COLORVECS

  bool expandColorvecs(XMLReader& in, XMLWriter& xml_out)
  {
    std::string in_file, out_file;
    int num_vecs;
    Cfg_t cfg;
    read(in, "colorvec_file", in_file);
    read(in, "expanded_colorvec_file", out_file);
    read(in, "num_vecs", num_vecs);
    read(in, "Cfg", cfg);

    multi1d<LatticeColorMatrix> u;
    XMLReader gauge_file_xml, gauge_xml;
    gaugeStartup(gauge_file_xml, gauge_xml, u, cfg);

    const int Lt = Layout::lattSize()[3];
    SB::ColorvecsStorage src = SB::openColorvecStorage(std::vector<std::string>{in_file});
    auto cv = SB::getColorvecs<SB::ComplexD>(src, u, 3, 0, Lt, num_vecs, "cxyzXnt");
    SB::closeColorvecStorage(src);

    const std::string order = "cxyztn";
    SB::StorageTensor<Nd + 2, SB::ComplexD> sto(
      out_file, colorvecMetadata(num_vecs, "full vectors expanded from " + in_file), order,
      SB::latticeSize<Nd + 2>(order, {{'n', num_vecs}, {'x', Layout::lattSize()[0]}}),
      SB::Sparse, superbblas::BlockChecksum);

    SB::Tensor<Nd, SB::ComplexD> tnat(
      "cxyz", SB::latticeSize<Nd>("cxyz", {{'x', Layout::lattSize()[0]}}), SB::OnHost,
      SB::OnMaster);
    SB::Tensor<Nd + 1, SB::ComplexD> trb("cxyzX", SB::latticeSize<Nd + 1>("cxyzX"), SB::OnHost,
					 SB::OnMaster);
    for (int t = 0; t < Lt; ++t)
    {
      std::vector<SB::Index> perm = SB::ns_getColorvecs::getPermFromNatToRB(t);
      for (int n = 0; n < num_vecs; ++n)
      {
	cv.kvslice_from_size({{'t', t}, {'n', n}}, {{'t', 1}, {'n', 1}}).copyTo(trb);
	SB::ns_getColorvecs::toNat(perm, trb, tnat);
	sto.kvslice_from_size({{'t', t}, {'n', n}}, {{'t', 1}, {'n', 1}}).copyFrom(tnat);
      }
    }

    push(xml_out, "ExpandColorvecs");
    write(xml_out, "expanded_colorvec_file", out_file);
    pop(xml_out);
    QDPIO::cout << "EXPAND_COLORVECS: wrote " << out_file << std::endl;
    return true;
  }

  //--------------------------------------------------------------------------
  // REMAP_COLORVECS

  bool remapColorvecs(XMLReader& in, XMLWriter& xml_out)
  {
    std::string parent_file, child_file, sidecar;
    int child_id;
    read(in, "parent_colorvec_file", parent_file);
    read(in, "child_colorvec_file", child_file);
    read(in, "sidecar_file", sidecar);
    read(in, "child_id", child_id);

    GaugeSubdomainSplitPlan plan = readPlan(sidecar);
    multi1d<int> l2g = childL2G(plan, child_id);

    SB::StorageTensor<Nd + 2, SB::ComplexD> psto(parent_file, true, "/MODMetaData/order");
    auto pdim = psto.kvdim();
    auto cdim = pdim;
    cdim['t'] = l2g.size();
    SB::StorageTensor<Nd + 2, SB::ComplexD> csto(child_file, psto.metadata, psto.order,
						 SB::kvcoors<Nd + 2>(psto.order, cdim), SB::Sparse,
						 superbblas::BlockChecksum);

    auto slice_dim = pdim;
    slice_dim.erase('t');
    std::string slice_order;
    for (char c : psto.order)
      if (c != 't')
	slice_order.push_back(c);
    SB::Tensor<Nd + 1, SB::ComplexD> buf(slice_order, SB::kvcoors<Nd + 1>(slice_order, slice_dim),
					 SB::OnHost, SB::OnMaster);
    for (int t = 0; t < l2g.size(); ++t)
    {
      buf.set_zero();
      psto.kvslice_from_size({{'t', l2g[t]}}, {{'t', 1}}).copyTo(buf);
      csto.kvslice_from_size({{'t', t}}, {{'t', 1}}).copyFrom(buf);
    }

    push(xml_out, "RemapColorvecs");
    write(xml_out, "child_colorvec_file", child_file);
    write(xml_out, "local_to_global_t", l2g);
    pop(xml_out);
    QDPIO::cout << "REMAP_COLORVECS: wrote " << child_file << std::endl;
    return true;
  }

  //--------------------------------------------------------------------------
  // CHECK_PERAM

  bool checkPeram(XMLReader& in, XMLWriter& xml_out)
  {
    std::string left_file, right_file, ref_file;
    multi1d<int> t_sources;
    double tol;
    read(in, "left_intermediate_file", left_file);
    read(in, "right_intermediate_file", right_file);
    read(in, "reference_peram_file", ref_file);
    read(in, "t_sources", t_sources);
    read(in, "tolerance", tol);

    const char* tag = "/DBMetaData/tensorOrder";
    std::string mdl, mdr;
    SB::StorageTensor<5, SB::ComplexD> stl(left_file, true, tag), str(right_file, true, tag);
    mdl = stl.metadata;
    mdr = str.metadata;
    FactMeta ml = readFactMeta(mdl), mr = readFactMeta(mdr);
    bool ok = checkPairing(ml, mr);

    const int N = stl.kvdim().at('n');
    const int M = stl.kvdim().at('o');

    // Sink times: the slices written by the LEFT run
    const multi1d<int> snk_g =
      readMeta<multi1d<int>>(mdl, "/DBMetaData/written_global_slices");
    const multi1d<int> src_written =
      readMeta<multi1d<int>>(mdr, "/DBMetaData/written_global_slices");

    Report rep;
    for (int ts = 0; ts < t_sources.size(); ++ts)
    {
      const int t = t_sources[ts];
      bool found = false;
      for (int i = 0; i < src_written.size(); ++i)
	found |= (src_written[i] == t);
      if (!found)
	throw std::runtime_error("t_source " + std::to_string(t) +
				 " was not written by the RIGHT run");
      HostTensor R = loadSlice<5>(right_file, tag, {{'t', t}, {'h', 0}}, {{'t', 1}, {'h', 1}});
      HostTensor ref = loadSlice<8>(ref_file, tag, {{'p', t}, {'h', 0}, {'H', 0}},
				    {{'p', 1}, {'h', 1}, {'H', 1}});
      if (ref.dim.at('n') < N)
	throw std::runtime_error("reference perambulator has fewer vectors than the intermediates");

      for (int it = 0; it < snk_g.size(); ++it)
      {
	const int tp = snk_g[it];
	HostTensor L = loadSlice<5>(left_file, tag, {{'t', tp}, {'h', 0}}, {{'t', 1}, {'h', 1}});
	if (!Layout::primaryNode())
	  continue;
	for (int s = 0; s < Ns; ++s)	       // source spin
	  for (int q = 0; q < Ns; ++q)	       // sink spin
	    for (int n = 0; n < N; ++n)	       // source vector
	      for (int Nn = 0; Nn < N; ++Nn) // sink vector
	      {
		cplx v = 0;
		for (int o = 0; o < M; ++o)
		  v += L.at({{'n', Nn}, {'S', q}, {'o', o}}) * R.at({{'n', n}, {'S', s}, {'o', o}});
		cplx r = ref.at({{'s', s}, {'q', q}, {'n', n}, {'N', Nn}, {'P', tp}});
		rep.add(v, r);
	      }
      }
    }
    return finish("CheckPeram", rep, tol, xml_out) && ok;
  }

  //--------------------------------------------------------------------------
  // Tensor assembly on the host (reference implementation)

  //! Compute LEFT (conj=false) or RIGHT (conj=true) for one time slice from G and Phi, where
  //!   LEFT  = sum Phi[I,J,K] G[I,P,i] G[J,Q,j] G[K,R,k]
  //!   RIGHT = conj(same)    with G = conj(R~) stored as R~ in the intermediate file
  //! and the spins reduced with G_red[n,a,o] = sum_S conj(B[S][a]) G[n,S,o].
  //! Result index: (a * A + b) * A + c with a = i * Nsr + P (A = M * Nsr)
  std::vector<cplx> assemble(const HostTensor& Ginter, const HostTensor& phi, bool is_right,
			     int N, int M, int d, int m,
			     const FactorizedDistillation::SpinComponents& spin)
  {
    const int Nsr = spin.size;
    // G[n,S,o] = L~ (LEFT) or conj(R~) (RIGHT)
    auto G = [&](int n, int S, int o) {
      cplx v = Ginter.at({{'n', n}, {'S', S}, {'o', o}});
      return is_right ? std::conj(v) : v;
    };
    const int A = M * Nsr; // composite (i,P)
    // G as matrix: Gm[n][a] with a = i*Nsr + P
    std::vector<cplx> Gm((std::size_t)N * A);
    for (int n = 0; n < N; ++n)
      for (int i = 0; i < M; ++i)
	for (int P = 0; P < Nsr; ++P)
	{
	  cplx v = 0;
	  for (int S = 0; S < Ns; ++S)
	    v += std::conj(spin.at(S, P)) * G(n, S, i);
	  Gm[(std::size_t)n * A + i * Nsr + P] = v;
	}
    // T1[I][J][c] = sum_K Phi[I,J,K] G[K][c]
    std::vector<cplx> T1((std::size_t)N * N * A, 0);
    for (int I = 0; I < N; ++I)
      for (int J = 0; J < N; ++J)
	for (int K = 0; K < N; ++K)
	{
	  cplx ph = phi.at({{'i', I}, {'j', J}, {'k', K}, {'d', d}, {'m', m}});
	  if (ph == cplx(0))
	    continue;
	  for (int c = 0; c < A; ++c)
	    T1[((std::size_t)I * N + J) * A + c] += ph * Gm[(std::size_t)K * A + c];
	}
    // T2[I][b][c] = sum_J T1[I][J][c] G[J][b]
    std::vector<cplx> T2((std::size_t)N * A * A, 0);
    for (int I = 0; I < N; ++I)
      for (int J = 0; J < N; ++J)
	for (int b = 0; b < A; ++b)
	{
	  cplx g = Gm[(std::size_t)J * A + b];
	  for (int c = 0; c < A; ++c)
	    T2[((std::size_t)I * A + b) * A + c] += T1[((std::size_t)I * N + J) * A + c] * g;
	}
    // T3[a][b][c] = sum_I T2[I][b][c] G[I][a]
    std::vector<cplx> T3((std::size_t)A * A * A, 0);
    for (int I = 0; I < N; ++I)
      for (int a = 0; a < A; ++a)
      {
	cplx g = Gm[(std::size_t)I * A + a];
	for (std::size_t bc = 0; bc < (std::size_t)A * A; ++bc)
	  T3[(std::size_t)a * A * A + bc] += T2[(std::size_t)I * A * A + bc] * g;
      }
    if (is_right)
      for (auto& v : T3)
	v = std::conj(v);
    return T3;
  }

  //--------------------------------------------------------------------------
  // CHECK_TENSOR

  bool checkTensor(XMLReader& in, XMLWriter& xml_out)
  {
    std::string inter_file, elem_file, tensor_file;
    double tol;
    read(in, "intermediate_file", inter_file);
    read(in, "elemental_file", elem_file);
    read(in, "tensor_file", tensor_file);
    read(in, "tolerance", tol);

    const char* tag = "/DBMetaData/tensorOrder";
    TensorFile tf = openTensorFile(tensor_file);
    FactMeta mt = readFactMeta(tf.metadata);
    SB::StorageTensor<5, SB::ComplexD> sti(inter_file, true, tag);
    FactMeta mi = readFactMeta(sti.metadata);
    const bool is_right = mt.side == "RIGHT";
    bool ok = mt.side == mi.side && mt.child_id == mi.child_id;

    const int M = tf.M;
    const int N = sti.kvdim().at('n');
    const int Nsr = tf.Nsr;
    const int nd = tf.nd;
    const int nm = tf.nm;
    if (sti.kvdim().at('o') != M)
      throw std::runtime_error("intermediate and tensor files have different projector sizes");
    const multi1d<int> act_g =
      readMeta<multi1d<int>>(tf.metadata, "/DBMetaData/written_global_slices");
    const multi1d<int> act_l =
      readMeta<multi1d<int>>(tf.metadata, "/DBMetaData/written_local_slices");

    SB::StorageTensor<7, SB::ComplexD> ste(elem_file, true, tag);
    if (ste.kvdim().at('d') != nd || ste.kvdim().at('m') != nm)
      throw std::runtime_error("elemental file and tensor file have different displacement or "
			       "momentum lists");
    if (ste.kvdim().at('i') < N)
      throw std::runtime_error("elemental file has fewer vectors than the intermediates");

    QDPIO::cout << "CHECK_TENSOR: format " << tf.format << ", spin_components "
		<< tf.spin.name << ", M = " << M << ", packing block size " << tf.packing.Bo
		<< " (" << tf.packing.nb << " blocks, " << tf.packing.NB << " stored triples)"
		<< std::endl;

    Report rep;
    const int A = M * Nsr;
    for (int ii = 0; ii < act_g.size(); ++ii)
    {
      const int tg = act_g[ii], tl = act_l[ii];
      HostTensor G = loadSlice<5>(inter_file, tag, {{'t', tg}, {'h', 0}}, {{'t', 1}, {'h', 1}});
      DenseTensor T = loadDense(tf, tg, 0);
      // The child elementals are keyed by child-local time
      HostTensor phi = loadSlice<7>(elem_file, tag, {{'t', tl}, {'h', 0}}, {{'t', 1}, {'h', 1}});
      if (!Layout::primaryNode())
	continue;
      for (int d = 0; d < nd; ++d)
	for (int m = 0; m < nm; ++m)
	{
	  std::vector<cplx> ref = assemble(G, phi, is_right, N, M, d, m, tf.spin);
	  for (int i = 0; i < M; ++i)
	    for (int j = 0; j < M; ++j)
	      for (int k = 0; k < M; ++k)
		for (int P = 0; P < Nsr; ++P)
		  for (int Q = 0; Q < Nsr; ++Q)
		    for (int R = 0; R < Nsr; ++R)
		    {
		      const std::size_t a = i * Nsr + P, b = j * Nsr + Q, c = k * Nsr + R;
		      rep.add(T.at(i, j, k, P, Q, R, d, m), ref[(a * A + b) * A + c]);
		    }
	}
    }
    return finish("CheckTensor", rep, tol, xml_out) && ok;
  }

  //--------------------------------------------------------------------------
  // COMPARE_TENSORS

  //! Compare tensor file_b (any spin components / packing) with file_a (all spin components,
  //! or the same as file_b), reducing the spins of file_a with file_b's basis; optionally check
  //! the slot antisymmetry of file_a
  bool compareTensors(XMLReader& in, XMLWriter& xml_out)
  {
    std::string file_a, file_b;
    double tol;
    read(in, "file_a", file_a);
    read(in, "file_b", file_b);
    read(in, "tolerance", tol);
    bool check_antisym = false;
    if (in.count("check_antisymmetry") == 1)
      read(in, "check_antisymmetry", check_antisym);

    TensorFile ta = openTensorFile(file_a), tb = openTensorFile(file_b);
    FactMeta ma = readFactMeta(ta.metadata), mb = readFactMeta(tb.metadata);
    bool ok = ma.side == mb.side && ma.child_id == mb.child_id && ta.M == tb.M &&
	      ta.nd == tb.nd && ta.nm == tb.nm;
    if (ta.spin.name != "all" && ta.spin.name != tb.spin.name)
      throw std::runtime_error("file_a must have all spin components or the same as file_b");
    const bool is_right = ma.side == "RIGHT";
    const auto slices = readMeta<multi1d<int>>(ta.metadata, "/DBMetaData/written_global_slices");
    QDPIO::cout << "COMPARE_TENSORS: a = " << ta.spin.name << " (block size " << ta.packing.Bo
		<< "), b = " << tb.spin.name << " (block size " << tb.packing.Bo << ")"
		<< std::endl;

    Report rep, anti;
    for (int ii = 0; ii < slices.size(); ++ii)
    {
      DenseTensor A = loadDense(ta, slices[ii], 0);
      DenseTensor B = loadDense(tb, slices[ii], 0);
      if (!Layout::primaryNode())
	continue;
      if (check_antisym)
      {
	// T_{bac} = T_{acb} = -T_{abc} for composite slot indices
	for (int m = 0; m < A.nm; ++m)
	  for (int d = 0; d < A.nd; ++d)
	    for (int i = 0; i < A.M; ++i)
	      for (int j = 0; j < A.M; ++j)
		for (int k = 0; k < A.M; ++k)
		  for (int P = 0; P < A.Nsr; ++P)
		    for (int Q = 0; Q < A.Nsr; ++Q)
		      for (int R = 0; R < A.Nsr; ++R)
		      {
			cplx v = A.at(i, j, k, P, Q, R, d, m);
			anti.add(-A.at(j, i, k, Q, P, R, d, m), v);
			anti.add(-A.at(i, k, j, P, R, Q, d, m), v);
		      }
      }
      DenseTensor Ar = (ta.spin.name == tb.spin.name) ? A : reduceSpin(A, tb.spin, is_right);
      for (std::size_t j = 0; j < Ar.data.size(); ++j)
	rep.add(B.data[j], Ar.data[j]);
    }
    bool pass = finish("CompareTensors", rep, tol, xml_out) && ok;
    if (check_antisym)
      pass = finish("AntisymmetryOfFileA", anti, tol, xml_out) && pass;
    return pass;
  }

  //--------------------------------------------------------------------------
  // COMPARE_INTERMEDIATES

  bool compareIntermediates(XMLReader& in, XMLWriter& xml_out)
  {
    std::string file_a, file_b;
    double tol;
    read(in, "file_a", file_a);
    read(in, "file_b", file_b);
    read(in, "tolerance", tol);

    const char* tag = "/DBMetaData/tensorOrder";
    SB::StorageTensor<5, SB::ComplexD> sta(file_a, true, tag), stb(file_b, true, tag);
    FactMeta ma = readFactMeta(sta.metadata), mb = readFactMeta(stb.metadata);
    bool ok = ma.side == mb.side && ma.child_id == mb.child_id && ma.nproj == mb.nproj &&
	      sta.kvdim() == stb.kvdim();
    const auto slices = readMeta<multi1d<int>>(sta.metadata, "/DBMetaData/written_global_slices");

    Report rep;
    for (int i = 0; i < slices.size(); ++i)
    {
      HostTensor A = loadSlice<5>(file_a, tag, {{'t', slices[i]}, {'h', 0}}, {{'t', 1}, {'h', 1}});
      HostTensor B = loadSlice<5>(file_b, tag, {{'t', slices[i]}, {'h', 0}}, {{'t', 1}, {'h', 1}});
      if (!Layout::primaryNode())
	continue;
      for (std::size_t j = 0; j < A.data.size(); ++j)
	rep.add(B.data[j], A.data[j]);
    }
    return finish("CompareIntermediates", rep, tol, xml_out) && ok;
  }

  //--------------------------------------------------------------------------
  // CORRELATOR

  bool correlator(XMLReader& in, XMLWriter& xml_out)
  {
    std::string left_file, right_file;
    read(in, "left_tensor_file", left_file);
    read(in, "right_tensor_file", right_file);
    double tol = 1e-8;
    if (in.count("tolerance") == 1)
      read(in, "tolerance", tol);
    int seed = 1234;
    if (in.count("seed") == 1)
      read(in, "seed", seed);

    const bool with_ref = in.count("left_intermediate_file") == 1;
    std::string left_inter, right_inter, left_elem, right_elem;
    if (with_ref)
    {
      read(in, "left_intermediate_file", left_inter);
      read(in, "right_intermediate_file", right_inter);
      read(in, "left_elemental_file", left_elem);
      read(in, "right_elemental_file", right_elem);
    }

    TensorFile tl = openTensorFile(left_file), tr = openTensorFile(right_file);
    FactMeta ml = readFactMeta(tl.metadata), mr = readFactMeta(tr.metadata);
    bool ok = checkPairing(ml, mr) && tl.M == tr.M && tl.Nsr == tr.Nsr;
    const int M = tl.M;
    const int Nsr = tl.Nsr;
    const auto snk_g = readMeta<multi1d<int>>(tl.metadata, "/DBMetaData/written_global_slices");
    const auto snk_l = readMeta<multi1d<int>>(tl.metadata, "/DBMetaData/written_local_slices");
    const auto src_g = readMeta<multi1d<int>>(tr.metadata, "/DBMetaData/written_global_slices");
    const auto src_l = readMeta<multi1d<int>>(tr.metadata, "/DBMetaData/written_local_slices");
    QDPIO::cout << "CORRELATOR: spin_components " << tl.spin.name << ", LEFT block size "
		<< tl.packing.Bo << ", RIGHT block size " << tr.packing.Bo << std::endl;

    // Random operator spin tensors in the stored spin basis (the check does not depend on the
    // physics of the operator)
    std::mt19937 gen(seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    std::vector<cplx> Sred_snk(Nsr * Nsr * Nsr), Sred_src(Nsr * Nsr * Nsr);
    for (auto& v : Sred_snk)
      v = cplx(nd(gen), nd(gen));
    for (auto& v : Sred_src)
      v = cplx(nd(gen), nd(gen));
    auto ridx = [&](int a, int b, int c) { return (a * Nsr + b) * Nsr + c; };
    auto sidx = [](int a, int b, int c) { return (a * Ns + b) * Ns + c; };

    // The same operators in the DeGrand-Rossi basis, for the full-spin reference:
    //   S_DR[P'Q'R'] = sum_PQR S_red[PQR] conj(B[P'][P]) conj(B[Q'][Q]) conj(B[R'][R])
    std::vector<cplx> Ssnk(Ns * Ns * Ns, 0), Ssrc(Ns * Ns * Ns, 0);
    for (int P2 = 0; P2 < Ns; ++P2)
      for (int Q2 = 0; Q2 < Ns; ++Q2)
	for (int R2 = 0; R2 < Ns; ++R2)
	  for (int P = 0; P < Nsr; ++P)
	    for (int Q = 0; Q < Nsr; ++Q)
	      for (int R = 0; R < Nsr; ++R)
	      {
		cplx b = std::conj(tl.spin.at(P2, P) * tl.spin.at(Q2, Q) * tl.spin.at(R2, R));
		Ssnk[sidx(P2, Q2, R2)] += Sred_snk[ridx(P, Q, R)] * b;
		Ssrc[sidx(P2, Q2, R2)] += Sred_src[ridx(P, Q, R)] * b;
	      }

    // Contract the operator spins into the tensors:
    //   Lc[ijk] = sum_PQR Ssnk[PQR] LEFT[ijk,PQR]
    //   Rc[ijk] = sum_PQR conj(Ssrc[PQR]) RIGHT[ijk,PQR]
    auto contractSpin = [&](const DenseTensor& T, const std::vector<cplx>& S, bool conj_S) {
      std::vector<cplx> r((std::size_t)M * M * M, 0);
      if (!Layout::primaryNode())
	return r;
      for (int i = 0; i < M; ++i)
	for (int j = 0; j < M; ++j)
	  for (int k = 0; k < M; ++k)
	  {
	    cplx v = 0;
	    for (int P = 0; P < Nsr; ++P)
	      for (int Q = 0; Q < Nsr; ++Q)
		for (int R = 0; R < Nsr; ++R)
		{
		  cplx s = conj_S ? std::conj(S[ridx(P, Q, R)]) : S[ridx(P, Q, R)];
		  v += s * T.at(i, j, k, P, Q, R, 0, 0);
		}
	    r[((std::size_t)i * M + j) * M + k] = v;
	  }
      return r;
    };
    auto cidx = [&](int i, int j, int k) { return ((std::size_t)i * M + j) * M + k; };

    // Load the RIGHT tensors once
    std::map<int, std::vector<cplx>> Rc;
    for (int it = 0; it < src_g.size(); ++it)
    {
      DenseTensor T = loadDense(tr, src_g[it], 0);
      Rc[src_g[it]] = contractSpin(T, Sred_src, true);
    }

    std::map<std::pair<int, int>, cplx> corr;
    for (int it = 0; it < snk_g.size(); ++it)
    {
      DenseTensor T = loadDense(tl, snk_g[it], 0);
      std::vector<cplx> Lc = contractSpin(T, Sred_snk, false);
      if (!Layout::primaryNode())
	continue;
      for (const auto& rc : Rc)
      {
	cplx c = 0;
	for (int i = 0; i < M; ++i)
	  for (int j = 0; j < M; ++j)
	    for (int k = 0; k < M; ++k)
	      c += Lc[cidx(i, j, k)] * (rc.second[cidx(i, j, k)] - rc.second[cidx(i, k, j)]);
	corr[{snk_g[it], rc.first}] = c;
      }
    }

    push(xml_out, "Correlator");
    for (const auto& it : corr)
    {
      push(xml_out, "elem");
      write(xml_out, "t_sink", it.first.first);
      write(xml_out, "t_source", it.first.second);
      write(xml_out, "re", it.second.real());
      write(xml_out, "im", it.second.imag());
      pop(xml_out);
      std::ostringstream os;
      os << std::setprecision(12) << "C(t'=" << it.first.first << ", t=" << it.first.second
	 << ") = " << it.second;
      QDPIO::cout << os.str() << std::endl;
    }
    pop(xml_out);

    if (!with_ref)
      return ok;

    // Reference (full spins, DR basis): C = sum Ssnk Ssrc* Phi(t') [tau tau tau -
    // exchange(2<->3)] Phi*(t) with
    // tau^{(I,P),(J,P')}(t',t) = sum_m L~^{(I,P),m}(t') R~^{m,(J,P')}(t)
    const char* tag = "/DBMetaData/tensorOrder";
    SB::StorageTensor<5, SB::ComplexD> sli(left_inter, true, tag);
    const int N = sli.kvdim().at('n');
    Report rep;
    for (int it = 0; it < snk_g.size(); ++it)
    {
      HostTensor Li = loadSlice<5>(left_inter, tag, {{'t', snk_g[it]}, {'h', 0}}, {{'t', 1}, {'h', 1}});
      HostTensor Pl = loadSlice<7>(left_elem, tag, {{'t', snk_l[it]}, {'h', 0}, {'d', 0}, {'m', 0}},
				   {{'t', 1}, {'h', 1}, {'d', 1}, {'m', 1}});
      for (int js = 0; js < src_g.size(); ++js)
      {
	HostTensor Ri =
	  loadSlice<5>(right_inter, tag, {{'t', src_g[js]}, {'h', 0}}, {{'t', 1}, {'h', 1}});
	HostTensor Pr =
	  loadSlice<7>(right_elem, tag, {{'t', src_l[js]}, {'h', 0}, {'d', 0}, {'m', 0}},
		       {{'t', 1}, {'h', 1}, {'d', 1}, {'m', 1}});
	if (!Layout::primaryNode())
	  continue;
	// tau[(I,P)][(J,P')]
	const int B = N * Ns;
	std::vector<cplx> tau((std::size_t)B * B, 0);
	for (int I = 0; I < N; ++I)
	  for (int P = 0; P < Ns; ++P)
	    for (int J = 0; J < N; ++J)
	      for (int P2 = 0; P2 < Ns; ++P2)
	      {
		cplx v = 0;
		for (int o = 0; o < M; ++o)
		  v += Li.at({{'n', I}, {'S', P}, {'o', o}}) * Ri.at({{'n', J}, {'S', P2}, {'o', o}});
		tau[(std::size_t)(I * Ns + P) * B + J * Ns + P2] = v;
	      }
	// W[a][b][c] with a = (I,P) etc.: sink elemental times sink operator, then three tau's
	const std::size_t B3 = (std::size_t)B * B * B;
	std::vector<cplx> W(B3, 0), W2(B3);
	for (int I = 0; I < N; ++I)
	  for (int J = 0; J < N; ++J)
	    for (int K = 0; K < N; ++K)
	    {
	      cplx pl = Pl.at({{'i', I}, {'j', J}, {'k', K}});
	      for (int P = 0; P < Ns; ++P)
		for (int Q = 0; Q < Ns; ++Q)
		  for (int R = 0; R < Ns; ++R)
		    W[((std::size_t)(I * Ns + P) * B + (J * Ns + Q)) * B + (K * Ns + R)] =
		      pl * Ssnk[sidx(P, Q, R)];
	    }
	// Apply tau on each slot: W[a,b,c] -> sum_c W[a,b,c] tau[c,c'] and so on
	for (int slot = 0; slot < 3; ++slot)
	{
	  std::fill(W2.begin(), W2.end(), cplx(0));
	  for (int a = 0; a < B; ++a)
	    for (int b = 0; b < B; ++b)
	      for (int c = 0; c < B; ++c)
	      {
		const int x[3] = {a, b, c};
		cplx w = W[((std::size_t)a * B + b) * B + c];
		if (w == cplx(0))
		  continue;
		for (int c2 = 0; c2 < B; ++c2)
		{
		  int y[3] = {a, b, c};
		  y[slot] = c2;
		  W2[((std::size_t)y[0] * B + y[1]) * B + y[2]] +=
		    w * tau[(std::size_t)x[slot] * B + c2];
		}
	      }
	  std::swap(W, W2);
	}
	// Close with the source elemental and operator: direct and exchange (slots 2 <-> 3)
	cplx direct = 0, exchange = 0;
	for (int I = 0; I < N; ++I)
	  for (int J = 0; J < N; ++J)
	    for (int K = 0; K < N; ++K)
	    {
	      cplx pr = std::conj(Pr.at({{'i', I}, {'j', J}, {'k', K}}));
	      for (int P = 0; P < Ns; ++P)
		for (int Q = 0; Q < Ns; ++Q)
		  for (int R = 0; R < Ns; ++R)
		  {
		    cplx s = pr * std::conj(Ssrc[sidx(P, Q, R)]);
		    const int a = I * Ns + P, b = J * Ns + Q, c = K * Ns + R;
		    direct += s * W[((std::size_t)a * B + b) * B + c];
		    exchange += s * W[((std::size_t)a * B + c) * B + b];
		  }
	    }
	rep.add(corr.at({snk_g[it], src_g[js]}), direct - exchange);
      }
    }
    return finish("CorrelatorVsIntermediates", rep, tol, xml_out) && ok;
  }
}

int main(int argc, char* argv[])
{
  Chroma::initialize(&argc, &argv);
  START_CODE();

  bool ok = false;
  try
  {
    LinkSmearingEnv::registerAll();
    XMLReader xml_in(Chroma::getXMLInputFileName());
    XMLReader top(xml_in, "/FactorizedBaryonTensorCheck");
    std::string mode;
    read(top, "Mode", mode);
    multi1d<int> nrow;
    read(top, "nrow", nrow);
    Layout::setLattSize(nrow);
    Layout::create();

    XMLFileWriter& xml_out = Chroma::getXMLOutputInstance();
    push(xml_out, "FactorizedBaryonTensorCheck");
    write(xml_out, "Mode", mode);

    if (mode == "MAKE_BASIS_COLORVECS")
      ok = makeBasisColorvecs(top, xml_out);
    else if (mode == "EXPAND_COLORVECS")
      ok = expandColorvecs(top, xml_out);
    else if (mode == "REMAP_COLORVECS")
      ok = remapColorvecs(top, xml_out);
    else if (mode == "CHECK_PERAM")
      ok = checkPeram(top, xml_out);
    else if (mode == "CHECK_TENSOR")
      ok = checkTensor(top, xml_out);
    else if (mode == "COMPARE_TENSORS")
      ok = compareTensors(top, xml_out);
    else if (mode == "COMPARE_INTERMEDIATES")
      ok = compareIntermediates(top, xml_out);
    else if (mode == "CORRELATOR")
      ok = correlator(top, xml_out);
    else
      throw std::runtime_error("unknown Mode " + mode);

    QDPInternal::broadcast(ok);
    write(xml_out, "pass", ok);
    pop(xml_out);
  } catch (const std::exception& e)
  {
    QDPIO::cerr << "t_factorized_baryon_tensor: " << e.what() << std::endl;
    ok = false;
  } catch (const std::string& e)
  {
    QDPIO::cerr << "t_factorized_baryon_tensor: " << e << std::endl;
    ok = false;
  }

  QDPIO::cout << "t_factorized_baryon_tensor: " << (ok ? "PASS" : "FAIL") << std::endl;
  END_CODE();
  Chroma::finalize();
  return ok ? 0 : 1;
}

#else

#  include <iostream>
int main()
{
  std::cerr << "t_factorized_baryon_tensor requires a build with superbblas (BUILD_SB)"
	    << std::endl;
  return 77;
}

#endif
