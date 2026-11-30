/*! \file
 * \brief Child-local factorized baryon tensors (LEFT sink bracket / RIGHT
 * source bracket), overlapping-domain factorization
 *
 * Implements specs/hier/factorized_baryon_tensors.md (version 3). With the
 * overlapping (Ce, Giusti, Schaefer) factorization of the parent-lattice
 * prototype (specs/hier/factorized_prop_overlapping.md),
 *
 *   tau_ov(t',t) = - V^dag(t') D_snk^-1 D_{w1<-w2} Pi_{w2} D_src^-1 V(t)
 *                = sum_o L~^{i,o}(t') R~^{o,j}(t)
 *   L~^{i,o}(t') = - V^dag(t') D_snk^-1 D_{w1<-w2} eta_o    (sink child, LEFT)
 *   R~^{o,j}(t)  =   eta_o^dag D_src^-1 V(t)                (source child, RIGHT)
 *
 * where eta_o are the projector vectors on the source-only buffer slices w2:
 * per-spin Laplacian eigenvectors (projector_type = distillation_vecs) or the
 * edge-SVD spin-colour basis of EDGE_SVD_PROJECTORS_SUPERB
 * (projector_type = singular_vectors), both read from one parent-lattice file.
 * Both sides are solved from the eta_o sources; RIGHT uses
 * R~^{o,j}(t)^* = v_j^dag(t) g5 D_src^-1 g5 eta_o.
 *
 * The measurement then contracts three copies with the child-local baryon
 * elementals:
 *
 *   LEFT_{ijk,PQR}(t')  = sum Phi^{IJK}(t') L~^{(I,P),i} L~^{(J,Q),j} L~^{(K,R),k}
 *   RIGHT_{ijk,PQR}(t)  = sum R~^{i,(I,P)} R~^{j,(J,Q)} R~^{k,(K,R)} Phi^{IJK}(t)^*
 *
 * Version 3 output reductions (exact only under requirements R1 / R2 of the spec):
 * spin_components = dp_upper / dp_lower keeps two Dirac-Pauli components of each
 * operator-side spin; antisymmetric_packing = true stores only the block triples
 * alpha <= beta <= gamma of the merged projector index (format "ijkPQRbtdmh").
 */

#include "meas/inline/hadron/inline_factorized_baryon_tensor_distillation_superb_w.h"

#include "actions/ferm/fermacts/fermact_factory_w.h"
#include "actions/ferm/fermacts/fermacts_aggregate_w.h"
#include "fermact.h"
#include "handle.h"
#include "linearop.h"
#include "meas/glue/mesplq.h"
#include "meas/inline/abs_inline_measurement_factory.h"
#include "meas/inline/io/named_objmap.h"
#include "meas/inline/make_xml_file.h"
#include "meas/smear/link_smearing_aggregate.h"
#include "meas/smear/link_smearing_factory.h"
#include "util/ferm/factorized_distillation.h"
#include "util/ferm/mgproton.h"
#include "util/ferm/superb_contractions.h"
#include "util/gauge/gauge_subdomain_split.h"
#include "util/info/proginfo.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <vector>

#ifdef BUILD_SB

namespace Chroma {
namespace InlineFactorizedBaryonTensorDistillationSuperbEnv {
using BaryonElemental_t = Params::Param_t::BaryonElemental_t;
using Displacement_t = BaryonElemental_t::Displacement_t;
using PhaseMomsCombo_t = BaryonElemental_t::PhaseMomsCombo_t;

//--------------------------------------------------------------------------
// XML readers and writers

void read(XMLReader &xml, const std::string &path, Displacement_t &param) {
  XMLReader paramtop(xml, path);
  read(paramtop, "left", param.left);
  read(paramtop, "middle", param.middle);
  read(paramtop, "right", param.right);
}

void write(XMLWriter &xml, const std::string &path,
           const Displacement_t &param) {
  push(xml, path);
  write(xml, "left", param.left);
  write(xml, "middle", param.middle);
  write(xml, "right", param.right);
  pop(xml);
}

void read(XMLReader &xml, const std::string &path, PhaseMomsCombo_t &input) {
  XMLReader inputtop(xml, path);
  read(inputtop, "phase", input.phase);
  read(inputtop, "mom_list", input.mom_list);
}

void write(XMLWriter &xml, const std::string &path,
           const PhaseMomsCombo_t &input) {
  push(xml, path);
  write(xml, "phase", input.phase);
  write(xml, "mom_list", input.mom_list);
  pop(xml);
}

void read(XMLReader &xml, const std::string &path,
          Params::Param_t::Contract_t &input) {
  XMLReader inputtop(xml, path);

  read(inputtop, "num_vecs", input.num_vecs);
  read(inputtop, "decay_dir", input.decay_dir);
  read(inputtop, "mass_label", input.mass_label);

  input.max_rhs = 8;
  if (inputtop.count("max_rhs") == 1)
    read(inputtop, "max_rhs", input.max_rhs);

  input.use_device_for_contractions = true;
  if (inputtop.count("use_device_for_contractions") == 1)
    read(inputtop, "use_device_for_contractions",
         input.use_device_for_contractions);

  input.use_superb_format = true;
  if (inputtop.count("use_superb_format") == 1)
    read(inputtop, "use_superb_format", input.use_superb_format);

  input.output_file_is_local = false;
  if (inputtop.count("output_file_is_local") == 1)
    read(inputtop, "output_file_is_local", input.output_file_is_local);

  // The prototype's t_sources / Nt_forward / Nt_backward tags are accepted but
  // unused: both sides are solved from the projector sources and cover every
  // active time slice.
  if (inputtop.count("t_sources") == 1)
    QDPIO::cout
        << "FACTORIZED_BARYON_TENSOR_DISTILLATION_SUPERB: ignoring t_sources; "
           "all active time slices are computed"
        << std::endl;
}

void write(XMLWriter &xml, const std::string &path,
           const Params::Param_t::Contract_t &input) {
  push(xml, path);
  write(xml, "num_vecs", input.num_vecs);
  write(xml, "decay_dir", input.decay_dir);
  write(xml, "mass_label", input.mass_label);
  write(xml, "max_rhs", input.max_rhs);
  write(xml, "use_device_for_contractions", input.use_device_for_contractions);
  write(xml, "use_superb_format", input.use_superb_format);
  write(xml, "output_file_is_local", input.output_file_is_local);
  pop(xml);
}

void read(XMLReader &xml, const std::string &path, BaryonElemental_t &param) {
  XMLReader paramtop(xml, path);

  param.use_derivP = true;
  if (paramtop.count("use_derivP") > 0)
    read(paramtop, "use_derivP", param.use_derivP);

  param.mom2_min = 0;
  if (paramtop.count("mom2_min") > 0)
    read(paramtop, "mom2_min", param.mom2_min);

  param.mom2_max = 0;
  if (paramtop.count("mom2_max") > 0)
    read(paramtop, "mom2_max", param.mom2_max);

  if (paramtop.count("mom_list") > 0)
    read(paramtop, "mom_list", param.mom_list);

  read(paramtop, "displacement_list", param.displacement_list);

  if (paramtop.count("t_slices") > 0)
    read(paramtop, "t_slices", param.t_slices);

  if (paramtop.count("phases") == 1) {
    read(paramtop, "phases", param.phases);
    for (const auto &phase : param.phases)
      if (phase.size() != Nd - 1)
        throw std::runtime_error(
            std::string("each element of `phases' should have ") +
            std::to_string(Nd - 1) + " components");
  } else if (paramtop.count("phase") == 1) {
    read(paramtop, "phase", param.phase);
    if (param.phase.size() != Nd - 1)
      throw std::runtime_error(std::string("phase should have ") +
                               std::to_string(Nd - 1) + " components");
  } else if (paramtop.count("combos") == 0) {
    param.phase.resize(Nd - 1);
    for (int i = 0; i < Nd - 1; ++i)
      param.phase[i] = 0;
  }

  if (paramtop.count("combos") == 1)
    read(paramtop, "combos", param.combos);

  param.max_tslices_in_contraction = 0;
  if (paramtop.count("max_tslices_in_contraction") == 1)
    read(paramtop, "max_tslices_in_contraction",
         param.max_tslices_in_contraction);

  param.max_moms_in_contraction = 0;
  if (paramtop.count("max_moms_in_contraction") == 1)
    read(paramtop, "max_moms_in_contraction", param.max_moms_in_contraction);

  param.max_vecs = 0;
  if (paramtop.count("max_vecs") == 1)
    read(paramtop, "max_vecs", param.max_vecs);

  param.link_smearing =
      readXMLGroup(paramtop, "LinkSmearing", "LinkSmearingType");
}

void write(XMLWriter &xml, const std::string &path,
           const BaryonElemental_t &param) {
  push(xml, path);
  write(xml, "use_derivP", param.use_derivP);
  write(xml, "mom2_min", param.mom2_min);
  write(xml, "mom2_max", param.mom2_max);
  write(xml, "mom_list", param.mom_list);
  write(xml, "displacement_list", param.displacement_list);
  write(xml, "t_slices", param.t_slices);
  write(xml, "phase", param.phase);
  write(xml, "phases", param.phases);
  write(xml, "combos", param.combos);
  write(xml, "max_tslices_in_contraction", param.max_tslices_in_contraction);
  write(xml, "max_moms_in_contraction", param.max_moms_in_contraction);
  write(xml, "max_vecs", param.max_vecs);
  xml << param.link_smearing.xml;
  pop(xml);
}

void read(XMLReader &xml, const std::string &path,
          Params::Param_t::FactorizedTensor_t &param) {
  XMLReader paramtop(xml, path);

  read(paramtop, "side", param.side);
  std::transform(param.side.begin(), param.side.end(), param.side.begin(),
                 ::toupper);
  if (param.side != "LEFT" && param.side != "RIGHT")
    throw std::runtime_error("FactorizedTensor/side must be LEFT or RIGHT");

  read(paramtop, "num_intermediate_projectors",
       param.num_intermediate_projectors);
  if (param.num_intermediate_projectors <= 0)
    throw std::runtime_error(
        "FactorizedTensor/num_intermediate_projectors must be positive");

  param.projector_type = "distillation_vecs";
  if (paramtop.count("projector_type") == 1)
    read(paramtop, "projector_type", param.projector_type);
  if (param.projector_type != "distillation_vecs" &&
      param.projector_type != "singular_vectors")
    throw std::runtime_error("FactorizedTensor/projector_type must be "
                             "distillation_vecs or singular_vectors, got " +
                             param.projector_type);

  param.projector_phase.resize(Nd - 1);
  for (int i = 0; i < Nd - 1; ++i)
    param.projector_phase[i] = 0;
  if (paramtop.count("projector_phase") == 1) {
    read(paramtop, "projector_phase", param.projector_phase);
    if (param.projector_phase.size() != Nd - 1)
      throw std::runtime_error(std::string("projector_phase should have ") +
                               std::to_string(Nd - 1) + " components");
  }

  param.max_output_gb = 64;
  if (paramtop.count("max_output_gb") == 1)
    read(paramtop, "max_output_gb", param.max_output_gb);

  param.write_baryon_tensor = true;
  if (paramtop.count("write_baryon_tensor") == 1)
    read(paramtop, "write_baryon_tensor", param.write_baryon_tensor);

  param.spin_components = "all";
  if (paramtop.count("spin_components") == 1)
    read(paramtop, "spin_components", param.spin_components);
  if (param.spin_components != "all" && param.spin_components != "dp_upper" &&
      param.spin_components != "dp_lower")
    throw std::runtime_error("FactorizedTensor/spin_components must be all, "
                             "dp_upper or dp_lower, got " +
                             param.spin_components);

  param.antisymmetric_packing = false;
  if (paramtop.count("antisymmetric_packing") == 1)
    read(paramtop, "antisymmetric_packing", param.antisymmetric_packing);

  param.packing_block_size = 0;
  if (paramtop.count("packing_block_size") == 1)
    read(paramtop, "packing_block_size", param.packing_block_size);
  if (param.packing_block_size < 0)
    throw std::runtime_error(
        "FactorizedTensor/packing_block_size must be >= 0");
}

void write(XMLWriter &xml, const std::string &path,
           const Params::Param_t::FactorizedTensor_t &param) {
  push(xml, path);
  write(xml, "side", param.side);
  write(xml, "projector_type", param.projector_type);
  write(xml, "num_intermediate_projectors", param.num_intermediate_projectors);
  write(xml, "projector_phase", param.projector_phase);
  write(xml, "max_output_gb", param.max_output_gb);
  write(xml, "write_baryon_tensor", param.write_baryon_tensor);
  write(xml, "spin_components", param.spin_components);
  write(xml, "antisymmetric_packing", param.antisymmetric_packing);
  write(xml, "packing_block_size", param.packing_block_size);
  pop(xml);
}

void read(XMLReader &xml, const std::string &path, Params::Param_t &param) {
  XMLReader paramtop(xml, path);

  read(paramtop, "Contractions", param.contract);
  read(paramtop, "Propagator", param.prop);
  read(paramtop, "BaryonElemental", param.baryon);
  read(paramtop, "FactorizedTensor", param.factorized);

  // num_vecs and decay_dir may be repeated in BaryonElemental; they must match
  XMLReader bartop(paramtop, "BaryonElemental");
  if (bartop.count("num_vecs") == 1) {
    int n;
    read(bartop, "num_vecs", n);
    if (n != param.contract.num_vecs)
      throw std::runtime_error(
          "BaryonElemental/num_vecs does not match Contractions/num_vecs");
  }
  if (bartop.count("decay_dir") == 1) {
    int d;
    read(bartop, "decay_dir", d);
    if (d != param.contract.decay_dir)
      throw std::runtime_error(
          "BaryonElemental/decay_dir does not match Contractions/decay_dir");
  }
}

void write(XMLWriter &xml, const std::string &path,
           const Params::Param_t &param) {
  push(xml, path);
  write(xml, "Contractions", param.contract);
  write(xml, "Propagator", param.prop);
  write(xml, "BaryonElemental", param.baryon);
  write(xml, "FactorizedTensor", param.factorized);
  pop(xml);
}

void read(XMLReader &xml, const std::string &path,
          Params::NamedObject_t &input) {
  XMLReader inputtop(xml, path);

  read(inputtop, "gauge_id", input.gauge_id);
  read(inputtop, "colorvec_files", input.colorvec_files);
  input.projector_colorvec_files.clear();
  if (inputtop.count("projector_colorvec_files") == 1)
    read(inputtop, "projector_colorvec_files", input.projector_colorvec_files);
  input.svd_basis_file.clear();
  if (inputtop.count("svd_basis_file") == 1)
    read(inputtop, "svd_basis_file", input.svd_basis_file);
  read(inputtop, "frozen_boundary_sidecar_file",
       input.frozen_boundary_sidecar_file);
  read(inputtop, "frozen_boundary_child_id", input.frozen_boundary_child_id);

  input.factorized_tensor_file.clear();
  if (inputtop.count("factorized_tensor_file") == 1)
    read(inputtop, "factorized_tensor_file", input.factorized_tensor_file);

  input.factorized_intermediate_file.clear();
  if (inputtop.count("factorized_intermediate_file") == 1)
    read(inputtop, "factorized_intermediate_file",
         input.factorized_intermediate_file);
}

void write(XMLWriter &xml, const std::string &path,
           const Params::NamedObject_t &input) {
  push(xml, path);
  write(xml, "gauge_id", input.gauge_id);
  write(xml, "colorvec_files", input.colorvec_files);
  write(xml, "projector_colorvec_files", input.projector_colorvec_files);
  write(xml, "svd_basis_file", input.svd_basis_file);
  write(xml, "frozen_boundary_sidecar_file",
        input.frozen_boundary_sidecar_file);
  write(xml, "frozen_boundary_child_id", input.frozen_boundary_child_id);
  write(xml, "factorized_tensor_file", input.factorized_tensor_file);
  write(xml, "factorized_intermediate_file",
        input.factorized_intermediate_file);
  pop(xml);
}

void write(XMLWriter &xml, const std::string &path, const Params &input) {
  push(xml, path);
  write(xml, "Param", input.param);
  write(xml, "NamedObject", input.named_obj);
  pop(xml);
}

//--------------------------------------------------------------------------
// Registration

namespace {
AbsInlineMeasurement *createMeasurement(XMLReader &xml_in,
                                        const std::string &path) {
  return new InlineMeas(Params(xml_in, path));
}

bool registered = false;
} // namespace

const std::string name = "FACTORIZED_BARYON_TENSOR_DISTILLATION_SUPERB";

bool registerAll() {
  bool success = true;
  if (!registered) {
    success &= WilsonTypeFermActsEnv::registerAll();
    success &= LinkSmearingEnv::registerAll();
    success &= TheInlineMeasurementFactory::Instance().registerObject(
        name, createMeasurement);
    registered = true;
  }
  return success;
}

//--------------------------------------------------------------------------
// Params

Params::Params() { frequency = 0; }

Params::Params(XMLReader &xml_in, const std::string &path) {
  try {
    XMLReader paramtop(xml_in, path);

    if (paramtop.count("Frequency") == 1)
      read(paramtop, "Frequency", frequency);
    else
      frequency = 1;

    read(paramtop, "Param", param);
    read(paramtop, "NamedObject", named_obj);

    if (paramtop.count("xml_file") != 0)
      read(paramtop, "xml_file", xml_file);
  } catch (const std::string &e) {
    QDPIO::cerr << __func__ << ": Caught Exception reading XML: " << e
                << std::endl;
    QDP_abort(1);
  } catch (const std::exception &e) {
    QDPIO::cerr << __func__ << ": Caught Exception reading XML: " << e.what()
                << std::endl;
    QDP_abort(1);
  }
}

//--------------------------------------------------------------------------
// Helpers

namespace {
//! Normalize a displacement array (a single 0 means no displacement)
std::vector<int> normDisp(const multi1d<int> &orig) {
  std::vector<int> r;
  if (orig.size() == 1 && orig[0] == 0)
    return r;
  r.resize(orig.size());
  for (int i = 0; i < orig.size(); ++i)
    r[i] = orig[i];
  return r;
}

std::vector<std::array<std::vector<int>, 3>>
normalizeDisplacements(const multi1d<Displacement_t> &displacement_list) {
  std::vector<std::array<std::vector<int>, 3>> r(displacement_list.size());
  for (int i = 0; i < displacement_list.size(); ++i) {
    r[i][0] = normDisp(displacement_list[i].left);
    r[i][1] = normDisp(displacement_list[i].middle);
    r[i][2] = normDisp(displacement_list[i].right);
  }
  return r;
}

//! Parse the fermion boundary condition group and return the temporal phase
Real readTemporalBCPhase(XMLReader &bctop, int decay_dir) {
  std::string bc_name;
  read(bctop, "FermBC", bc_name);
  if (bc_name == "PERIODIC_FERMBC")
    return Real(1);
  if (bc_name != "SIMPLE_FERMBC")
    throw std::runtime_error(
        "factorized baryon tensors support only SIMPLE_FERMBC or "
        "PERIODIC_FERMBC fermion boundary conditions, got " +
        bc_name);
  multi1d<int> boundary;
  read(bctop, "boundary", boundary);
  if (boundary.size() != Nd)
    throw std::runtime_error(
        "SIMPLE_FERMBC boundary should have Nd components");
  if (boundary[decay_dir] != 1 && boundary[decay_dir] != -1)
    throw std::runtime_error(
        "the temporal fermion boundary phase must be +1 or -1");
  for (int mu = 0; mu < Nd; ++mu)
    if (mu != decay_dir && boundary[mu] == 0)
      throw std::runtime_error(
          "Dirichlet spatial fermion boundaries are not supported");
  return Real(boundary[decay_dir]);
}

//! Check that the fermion state is SIMPLE_FERM_STATE and return the parent
//! temporal fermion boundary phase
Real checkFermionActionAndGetTemporalPhase(const GroupXML_t &fermact,
                                           int decay_dir, XMLWriter &xml_out) {
  std::istringstream is(fermact.xml);
  XMLReader top(is);
  XMLReader fa(top, fermact.path);

  std::string state_name = "SIMPLE_FERM_STATE";
  Real phase = Real(1);
  bool found_bc = false;

  if (fa.count("FermState") == 1) {
    XMLReader fs(fa, "FermState");
    read(fs, "Name", state_name);

    // Overlapping factorization: no link smearing in the Dirac operator, as
    // in the prototype (the exact-D_snk fix needs the clover term on w1 to
    // stay on frozen links)
    if (state_name != "SIMPLE_FERM_STATE")
      throw std::runtime_error("the overlapping factorization requires "
                               "SIMPLE_FERM_STATE (no link smearing in the "
                               "Dirac operator), got " +
                               state_name);

    if (fs.count("FermionBC") == 1) {
      XMLReader bctop(fs, "FermionBC");
      phase = readTemporalBCPhase(bctop, decay_dir);
      found_bc = true;
    }
  }

  if (!found_bc && fa.count("FermionBC") == 1) {
    XMLReader bctop(fa, "FermionBC");
    phase = readTemporalBCPhase(bctop, decay_dir);
    found_bc = true;
  }

  if (!found_bc && fa.count("boundary") == 1) {
    multi1d<int> boundary;
    read(fa, "boundary", boundary);
    if (boundary.size() != Nd)
      throw std::runtime_error(
          "FermionAction/boundary should have Nd components");
    phase = Real(boundary[decay_dir]);
    found_bc = true;
  }

  push(xml_out, "FermionActionCheck");
  write(xml_out, "FermState", state_name);
  write(xml_out, "found_fermion_bc", found_bc);
  write(xml_out, "parent_temporal_phase", phase);
  pop(xml_out);

  return phase;
}

//! Find the child-local slice mapped to the parent-global slice `g`
int localSliceOf(const multi1d<int> &local_to_global_t, int g) {
  for (int t = 0; t < local_to_global_t.size(); ++t)
    if (local_to_global_t[t] == g)
      return t;
  return -1;
}

bool contains(const multi1d<int> &v, int x) {
  for (int i = 0; i < v.size(); ++i)
    if (v[i] == x)
      return true;
  return false;
}
} // namespace

//--------------------------------------------------------------------------
// Function call
void InlineMeas::operator()(unsigned long update_no, XMLWriter &xml_out) {
  if (params.xml_file != "") {
    std::string xml_file = makeXMLFileName(params.xml_file, update_no);

    push(xml_out, "FactorizedBaryonTensor");
    write(xml_out, "update_no", update_no);
    write(xml_out, "xml_file", xml_file);
    pop(xml_out);

    XMLFileWriter xml(xml_file);
    func(update_no, xml);
  } else {
    func(update_no, xml_out);
  }
}

// Real work done here
void InlineMeas::func(unsigned long update_no, XMLWriter &xml_out) {
  START_CODE();

  using namespace FactorizedDistillation;

  if (Nc != 3 || Ns != 4) {
    QDPIO::cerr << name << ": code only works for Nc=3 and Ns=4" << std::endl;
    QDP_abort(111);
  }

  StopWatch snoop;
  snoop.reset();
  snoop.start();

  const Params::Param_t &par = params.param;
  const Params::NamedObject_t &nobj = params.named_obj;

  //
  // Gauge field
  //
  multi1d<LatticeColorMatrix> u;
  XMLBufferWriter gauge_xml;
  try {
    u = TheNamedObjMap::Instance().getData<multi1d<LatticeColorMatrix>>(
        nobj.gauge_id);
    TheNamedObjMap::Instance().get(nobj.gauge_id).getRecordXML(gauge_xml);
  } catch (std::bad_cast &) {
    QDPIO::cerr << name << ": caught dynamic cast error" << std::endl;
    QDP_abort(1);
  } catch (const std::string &e) {
    QDPIO::cerr << name << ": std::map call failed: " << e << std::endl;
    QDP_abort(1);
  }

  push(xml_out, "FactorizedBaryonTensor");
  write(xml_out, "update_no", update_no);

  QDPIO::cout << name << ": child-local factorized baryon tensor" << std::endl;

  proginfo(xml_out);
  write(xml_out, "Input", params);
  write(xml_out, "Config_info", gauge_xml);

  push(xml_out, "Output_version");
  write(xml_out, "out_version", 1);
  pop(xml_out);

  MesPlq(xml_out, "Observables", u);

  try {
    //
    // Input checks and geometry
    //
    const int decay_dir = par.contract.decay_dir;
    if (decay_dir != Nd - 1)
      throw std::runtime_error("only decay_dir = Nd-1 is supported");
    if (!par.contract.use_superb_format)
      throw std::runtime_error("only use_superb_format = true is supported");

    const bool is_left = (par.factorized.side == "LEFT");
    if (par.factorized.write_baryon_tensor &&
        nobj.factorized_tensor_file.empty())
      throw std::runtime_error(
          "NamedObject/factorized_tensor_file is required unless "
          "FactorizedTensor/write_baryon_tensor is false");
    if (!par.factorized.write_baryon_tensor &&
        nobj.factorized_intermediate_file.empty())
      throw std::runtime_error(
          "nothing to write: write_baryon_tensor is false and no "
          "factorized_intermediate_file was given");

    const FactorizedPropGeometry geometry =
        loadFactorizedPropGeometry(nobj.frozen_boundary_sidecar_file,
                                   nobj.frozen_boundary_child_id, decay_dir);
    writeFactorizedPropGeometry(xml_out, geometry);

    for (int mu = 0; mu < Nd; ++mu)
      if (Layout::lattSize()[mu] != geometry.child_nrow[mu])
        throw std::runtime_error(
            "the lattice size does not match the child lattice size in "
            "the split sidecar for this child_id");

    const GaugeSubdomainSplitPlan &plan = geometry.plan;
    const int parent_Lt = plan.parent_nrow[decay_dir];
    const int Lc = Layout::lattSize()[decay_dir];
    const int fw = plan.param.frozen_width;
    const multi1d<int> &l2g = geometry.local_to_global_t;

    if (geometry.active_local_intervals.size() != 1)
      throw std::runtime_error(
          "expected exactly one contiguous active interval on the child");

    const int child_id = geometry.child_id;
    const int source_child = is_left ? 1 - child_id : child_id;
    const int sink_child = is_left ? child_id : 1 - child_id;

    // Overlapping layout (specs/hier/factorized_baryon_tensors.md): each frozen
    // interval holds a source-only buffer slice (the projector slice w2),
    // fw-2 overlap slices and a sink-only buffer slice.
    const multi1d<GaugeSubdomainSplitInterval> &fi =
        geometry.frozen_local_intervals;
    if (fi.size() != 2 || fi[0].t_start != 0 || fi[0].t_end != fw - 1 ||
        fi[1].t_start != Lc - fw || fi[1].t_end != Lc - 1)
      throw std::runtime_error("unexpected child-local frozen intervals");
    if (fw < 3)
      throw std::runtime_error("the overlapping factorization needs a frozen "
                               "width of at least 3 (one overlap slice)");
    if (Lc - 2 * fw < 1)
      throw std::runtime_error("empty active region on this child");

    // Projector slices w2 (parent-global): the frozen slices adjacent to the
    // source child's active region; b = 0 is the frozen block F0 (starting at
    // cut_left), b = 1 is F1
    int cut_left, cut_right;
    getCutLeftRight(plan, cut_left, cut_right);
    int g_proj[2];
    if (source_child == 0) {
      g_proj[0] = (cut_left + fw - 1) % parent_Lt;
      g_proj[1] = cut_right % parent_Lt;
    } else {
      g_proj[0] = cut_left % parent_Lt;
      g_proj[1] = (cut_right + fw - 1) % parent_Lt;
    }
    // Child-local projector slices; on the sink child also the hop targets w1
    int t_proj[2], t_hop[2];
    for (int b = 0; b < 2; ++b) {
      t_proj[b] = localSliceOf(l2g, g_proj[b]);
      if (t_proj[b] < 0 ||
          !contains(geometry.gamma_star_local_slices, t_proj[b]))
        throw std::runtime_error(
            "projector slice is not a frozen slice of this child");
      const bool ok = is_left ? (t_proj[b] == 0 || t_proj[b] == Lc - 1)
                              : (t_proj[b] == fw - 1 || t_proj[b] == Lc - fw);
      if (!ok)
        throw std::runtime_error(
            "unexpected child-local position of a projector slice");
      t_hop[b] = t_proj[b] == 0 ? 1 : Lc - 2;
    }
    const multi1d<int> cut_slices = overlapChildCutSlices(geometry);
    multi1d<int> hop_slices(2);
    hop_slices[0] = t_hop[0];
    hop_slices[1] = t_hop[1];

    // Fermion action checks and the parent temporal boundary phase
    const Real bc_phase = checkFermionActionAndGetTemporalPhase(
        par.prop.fermact, decay_dir, xml_out);
    const int t_cross = findParentTemporalCrossing(geometry);

    push(xml_out, "FactorizedTensorGeometry");
    write(xml_out, "factorization", std::string("overlapping"));
    write(xml_out, "side", par.factorized.side);
    write(xml_out, "child_id", child_id);
    write(xml_out, "source_child_id", source_child);
    write(xml_out, "sink_child_id", sink_child);
    write(xml_out, "frozen_width", fw);
    write(xml_out, "projector_global_slices",
          SB::tomulti1d(std::vector<int>{g_proj[0], g_proj[1]}));
    write(xml_out, "projector_local_slices",
          SB::tomulti1d(std::vector<int>{t_proj[0], t_proj[1]}));
    if (is_left)
      write(xml_out, "hop_target_local_slices", hop_slices);
    write(xml_out, "zeroed_link_local_slices", cut_slices);
    write(xml_out, "parent_temporal_crossing_local_slice", t_cross);
    pop(xml_out);

    //
    // Baryon elemental bookkeeping: momenta, phasings, displacements, time
    // slices
    //
    const BaryonElemental_t &bar = par.baryon;

    SB::CoorMoms mom_list;
    if (bar.mom_list.size() == 0)
      mom_list = SB::getMomenta(bar.mom2_min, bar.mom2_max);
    else
      mom_list = SB::getMomenta(bar.mom_list);

    std::vector<SB::Coor<Nd - 1>> phasings;
    if (bar.phase.size() > 0) {
      phasings.push_back(SB::toCoor(bar.phase));
    } else if (bar.phases.size() > 0) {
      std::set<SB::Coor<Nd - 1>> phasings_set;
      for (const auto &phase : bar.phases)
        phasings_set.insert(SB::toCoor(phase));
      phasings = std::vector<SB::Coor<Nd - 1>>(phasings_set.begin(),
                                               phasings_set.end());
    } else if (bar.combos.size() == 0) {
      phasings.push_back(SB::Coor<Nd - 1>{{}});
    }

    std::map<SB::Coor<Nd - 1>, std::set<SB::Coor<Nd - 1>>> phase_moms_combos;
    if (phasings.size() > 0 && mom_list.size() > 0)
      for (const auto &phase : phasings)
        phase_moms_combos[phase].insert(mom_list.begin(), mom_list.end());
    for (const auto &it : bar.combos) {
      const auto &moms = SB::getMomenta(it.mom_list);
      phase_moms_combos[SB::toCoor(it.phase)].insert(moms.begin(), moms.end());
    }

    std::vector<SB::Coor<Nd - 1>> unique_phases;
    std::vector<SB::Coor<Nd - 1>> unique_moms;
    {
      std::set<SB::Coor<Nd - 1>> unique_moms_s;
      for (const auto &it : phase_moms_combos) {
        unique_phases.push_back(it.first);
        unique_moms_s.insert(it.second.begin(), it.second.end());
      }
      unique_moms = std::vector<SB::Coor<Nd - 1>>(unique_moms_s.begin(),
                                                  unique_moms_s.end());
    }
    if (unique_phases.size() == 0)
      throw std::runtime_error("no phasing/momentum combination to compute");

    std::vector<std::array<std::vector<int>, 3>> displacement_list =
        normalizeDisplacements(bar.displacement_list);

    // Antisymmetric packing (requirement R2, specs/hier/factorized_baryon_tensors.md):
    // the elemental must be totally antisymmetric, which needs the same displacement
    // path on the three quarks for every entry
    const bool packed = par.factorized.antisymmetric_packing;
    if (packed)
      for (int d = 0; d < displacement_list.size(); ++d)
        if (displacement_list[d][0] != displacement_list[d][1] ||
            displacement_list[d][1] != displacement_list[d][2])
          throw std::runtime_error(
              "antisymmetric_packing needs left = middle = right for every "
              "displacement entry (the elemental is antisymmetric only then); "
              "entry " +
              std::to_string(d) +
              " displaces the quarks differently, use "
              "antisymmetric_packing = false");

    // Time slices (child-local) to write; baryon t_slices are parent-global
    std::set<int> t_write;
    if (bar.t_slices.size() == 0) {
      for (int i = 0; i < geometry.gamma_local_slices.size(); ++i)
        t_write.insert(geometry.gamma_local_slices[i]);
    } else {
      for (int i = 0; i < bar.t_slices.size(); ++i) {
        int tl = localSliceOf(l2g, bar.t_slices[i]);
        if (tl < 0 || !contains(geometry.gamma_local_slices, tl))
          throw std::runtime_error(
              "BaryonElemental/t_slices entry " +
              std::to_string(bar.t_slices[i]) +
              " (parent-global) is not an active slice of this child");
        t_write.insert(tl);
      }
    }
    const int t_lo = *t_write.begin();
    const int n_t = *t_write.rbegin() - t_lo + 1;
    multi1d<int> written_local(t_write.size()), written_global(t_write.size());
    {
      int i = 0;
      for (int tl : t_write) {
        written_local[i] = tl;
        written_global[i] = l2g[tl];
        ++i;
      }
    }

    const int num_vecs = par.contract.num_vecs;
    const bool sv_projector =
        par.factorized.projector_type == "singular_vectors";
    const int Nproj = par.factorized.num_intermediate_projectors;
    // Projector vectors per boundary and merged projector index size
    const int Pb = sv_projector ? Nproj : Nproj * Ns;
    const int M = 2 * Pb;
    const int K = M; // number of projector sources

    // Output reductions: kept spin components (R1) and block packing (R2)
    const SpinComponents spin(par.factorized.spin_components);
    const int Nsr = spin.size;
    const int Bo = !packed ? M
                   : par.factorized.packing_block_size > 0
                       ? par.factorized.packing_block_size
                       : BlockPacking::autoBlockSize(M);
    const BlockPacking packing(M, Bo);
    const int nb = packing.nb;

    // Projector-type checks
    bool zero_phase = true;
    for (int i = 0; i < par.factorized.projector_phase.size(); ++i)
      zero_phase &= (par.factorized.projector_phase[i] == 0);
    if (sv_projector) {
      if (nobj.svd_basis_file.empty())
        throw std::runtime_error("projector_type singular_vectors needs "
                                 "NamedObject/svd_basis_file (written by "
                                 "EDGE_SVD_PROJECTORS_SUPERB on the parent)");
      if (cut_left != 0 || source_child != 0)
        throw std::runtime_error(
            "projector_type singular_vectors supports only cut_left = 0 and "
            "source child 0 (RIGHT on child 0, LEFT on child 1), the geometry "
            "of EDGE_SVD_PROJECTORS_SUPERB");
      if (!zero_phase)
        throw std::runtime_error(
            "projector_phase must be zero for singular_vectors");
      const int V3 = Layout::vol() / Lc;
      if (Nproj > 6 * V3)
        throw std::runtime_error(
            "num_intermediate_projectors must be <= 6 V3 = " +
            std::to_string(6 * V3) + " for singular_vectors");
    } else {
      if (nobj.projector_colorvec_files.empty())
        throw std::runtime_error("projector_type distillation_vecs needs "
                                 "NamedObject/projector_colorvec_files");
    }

    // Output-size guard
    {
      int num_moms_total = 0;
      for (const auto &it : phase_moms_combos)
        num_moms_total += it.second.size();
      const double per_slice = (double)packing.NB * Bo * Bo * Bo *
                               std::pow((double)Nsr, 3);
      const double per_slice_full = (double)M * M * M * std::pow((double)Ns, 3);
      double elems = per_slice * t_write.size() * displacement_list.size() *
                     num_moms_total;
      double gb = elems * sizeof(SB::ComplexD) / 1e9;
      push(xml_out, "OutputSizeEstimate");
      write(xml_out, "baryon_tensor_gb", gb);
      write(xml_out, "reduction_factor_vs_full", per_slice_full / per_slice);
      write(xml_out, "spin_components", spin.name);
      write(xml_out, "spin_components_size", Nsr);
      write(xml_out, "antisymmetric_packing", packed);
      write(xml_out, "packing_block_size", Bo);
      write(xml_out, "packing_num_blocks", nb);
      write(xml_out, "packing_num_block_triples", packing.NB);
      pop(xml_out);
      QDPIO::cout << name << ": estimated baryon tensor output " << gb << " GB"
                  << std::endl;
      if (par.factorized.write_baryon_tensor &&
          gb > par.factorized.max_output_gb)
        throw std::runtime_error("estimated output of " + std::to_string(gb) +
                                 " GB exceeds FactorizedTensor/max_output_gb");
    }

    SB::DeviceHost dev = par.contract.use_device_for_contractions
                             ? SB::OnDefaultDevice
                             : SB::OnHost;

    //
    // Link fields: parent temporal phase on the parent-crossing link, then the
    // cut links (t links rooted on local 0 and Lc-2; domain [1, Lc-2])
    //
    const multi1d<LatticeColorMatrix> u_bc =
        applyParentTemporalPhase(u, geometry, bc_phase);
    const multi1d<LatticeColorMatrix> u_cut =
        overlapChildCutField(u_bc, geometry);

    // D_src^-1 (source child) or D_snk^-1 (sink child)
    SB::ChimeraSolver PP{par.prop.fermact, par.prop.invParam, u_cut};

    // Full (unpreconditioned) operator for the hop D_{w1<-w2} (sink child)
    Handle<LinearOperator<LatticeFermion>> linop;
    if (is_left) {
      std::istringstream xml_s(par.prop.fermact.xml);
      XMLReader fermacttop(xml_s);
      Handle<FermionAction<LatticeFermion, multi1d<LatticeColorMatrix>,
                           multi1d<LatticeColorMatrix>>>
          S_f(TheFermionActionFactory::Instance().createObject(
              par.prop.fermact.id, fermacttop, par.prop.fermact.path));
      Handle<FermState<LatticeFermion, multi1d<LatticeColorMatrix>,
                       multi1d<LatticeColorMatrix>>>
          state(S_f->createState(u_bc));
      LinearOperator<LatticeFermion> *linop_ptr = S_f->genLinOp(state);
      if (!linop_ptr)
        throw std::runtime_error(
            "the fermion action does not provide a linear operator");
      linop = Handle<LinearOperator<LatticeFermion>>(linop_ptr);
    }

    //
    // Projector vectors from the shared parent-lattice file
    //
    SB::Tensor<Nd + 3, SB::Complex> phi[2]; // distillation_vecs: cxyzXnt
    EdgeSVDBasis sv_basis;                  // singular_vectors: by local slice
    double proj_checksum[2];
    std::string projector_file;
    if (!sv_projector) {
      SB::ColorvecsStorage projSto =
          SB::openColorvecStorage(nobj.projector_colorvec_files);
      for (int b = 0; b < 2; ++b) {
        phi[b] = readColorvecsOnSliceFromParentFile(projSto, u, g_proj[b],
                                                    t_proj[b], Nproj, parent_Lt,
                                                    &proj_checksum[b]);
        // Same phasing as the prototype's intermediate_projector_phase
        phi[b] = SB::phaseColorvecs(
            phi[b], t_proj[b], SB::toCoor(par.factorized.projector_phase));
      }
      SB::closeColorvecStorage(projSto);
      projector_file = nobj.projector_colorvec_files.size() > 0
                           ? nobj.projector_colorvec_files[0]
                           : std::string();
    } else {
      const EdgeSVDBasisInfo sv_info =
          readEdgeSVDBasisInfo(nobj.svd_basis_file);
      checkEdgeSVDBasisInfoForChild(sv_info, plan, decay_dir,
                                    {g_proj[0], g_proj[1]}, Nproj,
                                    par.prop.fermact.xml);
      std::vector<double> cs;
      sv_basis = readEdgeSVDBasisForChild(nobj.svd_basis_file,
                                          {g_proj[0], g_proj[1]},
                                          {t_proj[0], t_proj[1]}, Nproj,
                                          parent_Lt, &cs);
      proj_checksum[0] = cs[0];
      proj_checksum[1] = cs[1];
      projector_file = nobj.svd_basis_file;
      push(xml_out, "EdgeSVDProjectors");
      write(xml_out, "rank_used", Nproj);
      write(xml_out, "rank_in_file", sv_info.rank);
      for (int i = 0; i < sv_info.projector_slices.size(); ++i) {
        const std::vector<double> &sv = sv_info.singular_values[i];
        push(xml_out, "elem");
        write(xml_out, "projector_slice", sv_info.projector_slices[i]);
        write(xml_out, "sigma_1", sv.size() > 0 ? sv[0] : 0.0);
        write(xml_out, "sigma_R", sv.size() >= Nproj ? sv[Nproj - 1] : 0.0);
        pop(xml_out);
      }
      pop(xml_out);
    }
    push(xml_out, "Projectors");
    write(xml_out, "projector_type", par.factorized.projector_type);
    write(xml_out, "projector_file", projector_file);
    write(xml_out, "vectors_per_boundary", Pb);
    write(xml_out, "checksum_b0", proj_checksum[0]);
    write(xml_out, "checksum_b1", proj_checksum[1]);
    pop(xml_out);

    //
    // Child-local distillation vectors on [t_lo, t_lo + n_t), one set per
    // phasing
    //
    SB::ColorvecsStorage colorvecsSto =
        SB::openColorvecStorage(nobj.colorvec_files);
    std::vector<SB::Tensor<Nd + 3, SB::Complex>> colorvecs(
        unique_phases.size());
    for (int h = 0; h < unique_phases.size(); ++h) {
      auto cv = SB::getColorvecs<SB::Complex>(colorvecsSto, u, decay_dir, t_lo,
                                              n_t, num_vecs, "cxyzXnt",
                                              SB::Coor<Nd - 1>{{}}, dev);
      colorvecs[h] = SB::phaseColorvecs(cv, t_lo, unique_phases[h]);
    }

    //
    // Solves from the projector sources eta_o, o = b * Pb + l with
    //   distillation_vecs: eta_o = phi_{b,v} (x) e_mu, l = v * Ns + mu
    //   singular_vectors:  eta_o = phi_{b,l}
    //
    // G_h[n,S,o,t] = v_n(t)^dag zeta_o,S(t), where
    //   LEFT:  zeta = R_act D_snk^-1 ( - R_{w1} D eta )      ->  G = L~
    //   RIGHT: zeta = R_act g5 D_src^-1 g5 eta               ->  G = conj(R~)
    //
    std::vector<SB::Tensor<4, SB::Complex>> G(unique_phases.size());
    for (int h = 0; h < unique_phases.size(); ++h) {
      G[h] = SB::Tensor<4, SB::Complex>("nSot", {num_vecs, Ns, M, n_t},
                                        SB::OnHost, SB::OnEveryoneReplicated);
      G[h].set_zero();
    }

    const int block = std::max(1, par.contract.max_rhs);

    StopWatch swatch;
    swatch.reset();
    swatch.start();

    for (int k0 = 0; k0 < K; k0 += block) {
      const int nk = std::min(block, K - k0);

      // Projector sources on the w2 slices
      SB::MultipleLatticeFermions eta = returnNLatticeFermions(nk);
      for (int j = 0; j < nk; ++j) {
        const int o = k0 + j;
        const int b = o / Pb, l = o % Pb;
        if (!sv_projector) {
          const int v = l / Ns, mu = l % Ns;
          phi[b]
              .kvslice_from_size({{'n', v}}, {{'n', 1}})
              .copyTo(SB::asTensorView(*eta[j]).kvslice_from_size(
                  {{'t', t_proj[b]}, {'s', mu}}, {{'t', 1}, {'s', 1}}));
        } else {
          sv_basis.at(t_proj[b])
              .kvslice_from_size({{'n', l}}, {{'n', 1}})
              .copyTo(SB::asTensorView(*eta[j]).kvslice_from_size(
                  {{'t', t_proj[b]}}, {{'t', 1}}));
        }
      }

      SB::MultipleLatticeFermions src;
      if (is_left) {
        // - R_{w1} D eta: the hop from w2 into the first overlap slice
        SB::MultipleLatticeFermions hop = returnNLatticeFermions(nk);
        applyLinOp(*linop, hop, eta);
        src = restrictToTimeslices(hop, hop_slices, decay_dir);
        for (int j = 0; j < nk; ++j)
          *src[j] = -(*src[j]);
      } else {
        // g5 eta
        src = eta;
        for (int j = 0; j < nk; ++j)
          *src[j] = Gamma(Ns * Ns - 1) * (*src[j]);
      }
      eta.clear();

      // zeta = D_snk^-1 src (LEFT) or D_src^-1 src (RIGHT)
      SB::MultipleLatticeFermions zeta = returnNLatticeFermions(nk);
      SB::doInversion(PP, zeta,
                      SB::ConstMultipleLatticeFermions(src.begin(), src.end()),
                      par.contract.max_rhs);
      src.clear();
      zeta = restrictToTimeslices(zeta, geometry.gamma_local_slices, decay_dir);
      if (!is_left)
        for (int j = 0; j < nk; ++j)
          *zeta[j] = Gamma(Ns * Ns - 1) * (*zeta[j]);

      // Project onto the distillation vectors
      auto zeta_sb = toSBTensor(zeta, t_lo, n_t); // cxyztXns, n = j
      zeta.clear();
      for (int h = 0; h < unique_phases.size(); ++h) {
        SB::Tensor<4, SB::Complex> tmp("nSot", {num_vecs, Ns, nk, n_t},
                                       SB::OnHost, SB::OnEveryone);
        tmp.contract(colorvecs[h], {}, SB::Conjugate,
                     zeta_sb.rename_dims({{'n', 'o'}, {'s', 'S'}}), {},
                     SB::NotConjugate);
        tmp.copyTo(G[h].kvslice_from_size({{'o', k0}}, {{'o', nk}}));
      }
    }

    swatch.stop();
    QDPIO::cout << name << ": projector solves and distillation projections: "
                << swatch.getTimeInSeconds() << " secs" << std::endl;

    const std::string projector_index_doc =
        sv_projector
            ? "o = b * num_intermediate_projectors + r (singular vector r); "
              "b = 0 is frozen block F0 (starting at cut_left), b = 1 is F1"
            : "o = b * num_intermediate_projectors * Ns + v * Ns + mu "
              "(Laplacian vector v, spin mu); b = 0 is frozen block F0 "
              "(starting at cut_left), b = 1 is F1";

    //
    // Optional intermediate file with L~ (LEFT) or R~ (RIGHT)
    //   order nSoth: n distillation index, S distillation-side spin, o merged
    //   projector index, t parent-global time, h phasing
    //   LEFT value:  L~^{(n,S),o}(t);  RIGHT value: R~^{o,(n,S)}(t)
    //
    if (!nobj.factorized_intermediate_file.empty()) {
      const char *order = "nSoth";
      XMLBufferWriter metadata_xml;
      push(metadata_xml, "DBMetaData");
      write(metadata_xml, "id",
            std::string(is_left ? "factorizedLtildeSuperb"
                                : "factorizedRtildeSuperb"));
      write(metadata_xml, "format_version", 2);
      write(metadata_xml, "factorization", std::string("overlapping"));
      write(metadata_xml, "side", par.factorized.side);
      write(metadata_xml, "lattSize", QDP::Layout::lattSize());
      write(metadata_xml, "decay_dir", decay_dir);
      proginfo(metadata_xml);
      write(metadata_xml, "Config_info", gauge_xml);
      write(metadata_xml, "Params", par);
      write(metadata_xml, "child_id", child_id);
      write(metadata_xml, "source_child_id", source_child);
      write(metadata_xml, "sink_child_id", sink_child);
      write(metadata_xml, "GaugeSubdomainSplitInfo", plan);
      write(metadata_xml, "local_to_global_t", l2g);
      write(metadata_xml, "written_local_slices", written_local);
      write(metadata_xml, "written_global_slices", written_global);
      write(metadata_xml, "projector_type", par.factorized.projector_type);
      write(metadata_xml, "projector_size", Pb);
      write(metadata_xml, "projector_index", projector_index_doc);
      write(metadata_xml, "projector_file", projector_file);
      write(metadata_xml, "projector_global_slices",
            SB::tomulti1d(std::vector<int>{g_proj[0], g_proj[1]}));
      write(metadata_xml, "projector_checksums",
            SB::tomulti1d(
                std::vector<double>{proj_checksum[0], proj_checksum[1]}));
      write(metadata_xml, "num_intermediate_projectors", Nproj);
      write(metadata_xml, "mass_label", par.contract.mass_label);
      write(metadata_xml, "tensorOrder", std::string(order));
      write(metadata_xml, "value",
            std::string(is_left ? "Ltilde^{(n,S),o}(t) = - (v_n(t) e_S)^dag "
                                  "D_snk^-1 D_hop(w2 to w1) eta_o"
                                : "Rtilde^{o,(n,S)}(t) = eta_o^dag D_src^-1 "
                                  "(v_n(t) e_S)"));
      write(metadata_xml, "spin_basis", std::string("DeGrand-Rossi"));
      std::vector<multi1d<int>> phasings_xml;
      for (const auto &it : unique_phases)
        phasings_xml.push_back(SB::tomulti1d(it));
      write(metadata_xml, "phasings", phasings_xml);
      pop(metadata_xml);
      std::string metadata = SB::broadcast(metadata_xml.str());

      SB::StorageTensor<5, SB::ComplexD> sti(
          nobj.factorized_intermediate_file, metadata, order,
          SB::kvcoors<5>(order, {{'n', num_vecs},
                                 {'S', Ns},
                                 {'o', M},
                                 {'t', parent_Lt},
                                 {'h', (int)unique_phases.size()}}),
          SB::Sparse, SB::checksum_type::BlockChecksum,
          par.contract.output_file_is_local ? SB::LocalFSFile
                                            : SB::SharedFSFile);

      for (int h = 0; h < unique_phases.size(); ++h) {
        SB::Tensor<4, SB::Complex> Gw =
            G[h].like_this(SB::none, {}, SB::OnHost, SB::OnEveryone);
        if (is_left)
          G[h].copyTo(Gw);
        else
          G[h].conj().copyTo(Gw);
        for (int tt = 0; tt < n_t; ++tt) {
          if (t_write.count(t_lo + tt) == 0)
            continue;
          sti.kvslice_from_size({{'t', l2g[t_lo + tt]}, {'h', h}},
                                {{'t', 1}, {'h', 1}})
              .copyFrom(Gw.kvslice_from_size({{'t', tt}}, {{'t', 1}}));
        }
      }
    }

    //
    // Baryon tensors
    //
    if (par.factorized.write_baryon_tensor) {
      // Smear the gauge field for the displacements
      multi1d<LatticeColorMatrix> u_smr = u;
      {
        std::istringstream xml_l(bar.link_smearing.xml);
        XMLReader linktop(xml_l);
        Handle<LinkSmearing> linkSmearing(
            TheLinkSmearingFactory::Instance().createObject(
                bar.link_smearing.id, linktop, bar.link_smearing.path));
        (*linkSmearing)(u_smr);
      }
      MesPlq(xml_out, "Smeared_Observables", u_smr);

      // Kept spin components (requirement R1): G_red[n,a,o,t] =
      // sum_S conj(B[S][a]) G[n,S,o,t], with G = L~ (LEFT) or conj(R~) (RIGHT)
      std::vector<SB::Tensor<4, SB::Complex>> Gr(unique_phases.size());
      for (int h = 0; h < unique_phases.size(); ++h) {
        if (spin.name == "all") {
          Gr[h] = G[h];
          continue;
        }
        using RT = typename SB::Complex::value_type;
        Gr[h] = SB::Tensor<4, SB::Complex>("nSot", {num_vecs, Nsr, M, n_t},
                                           SB::OnHost,
                                           SB::OnEveryoneReplicated);
        Gr[h].set_zero();
        auto gin = G[h].getLocal();
        auto gout = Gr[h].getLocal();
        if (gin && gout) {
          const SB::Complex *pin = gin.data();
          SB::Complex *pout = gout.data();
          for (std::size_t ot = 0; ot < (std::size_t)M * n_t; ++ot)
            for (int a = 0; a < Nsr; ++a)
              for (int n = 0; n < num_vecs; ++n) {
                std::complex<double> v = 0;
                for (int S = 0; S < Ns; ++S) {
                  const SB::Complex g =
                      pin[n + (std::size_t)num_vecs * (S + Ns * ot)];
                  v += std::conj(spin.at(S, a)) *
                       std::complex<double>(g.real(), g.imag());
                }
                pout[n + (std::size_t)num_vecs * (a + Nsr * ot)] =
                    SB::Complex(RT(v.real()), RT(v.imag()));
              }
        }
      }

      const char *order = "ijkPQRbtdmh";
      XMLBufferWriter metadata_xml;
      push(metadata_xml, "DBMetaData");
      write(metadata_xml, "id", std::string("factorizedBaryonTensorSuperb"));
      write(metadata_xml, "format_version", 3);
      write(metadata_xml, "factorization", std::string("overlapping"));
      write(metadata_xml, "side", par.factorized.side);
      write(metadata_xml, "lattSize", QDP::Layout::lattSize());
      write(metadata_xml, "decay_dir", decay_dir);
      proginfo(metadata_xml);
      write(metadata_xml, "Config_info", gauge_xml);
      write(metadata_xml, "Params", par);
      write(metadata_xml, "child_id", child_id);
      write(metadata_xml, "source_child_id", source_child);
      write(metadata_xml, "sink_child_id", sink_child);
      write(metadata_xml, "frozen_boundary_sidecar_file",
            nobj.frozen_boundary_sidecar_file);
      write(metadata_xml, "GaugeSubdomainSplitInfo", plan);
      write(metadata_xml, "local_to_global_t", l2g);
      {
        multi1d<int> act_global(geometry.gamma_local_slices.size());
        for (int i = 0; i < act_global.size(); ++i)
          act_global[i] = l2g[geometry.gamma_local_slices[i]];
        write(metadata_xml, "active_local_slices", geometry.gamma_local_slices);
        write(metadata_xml, "active_global_slices", act_global);
      }
      write(metadata_xml, "written_local_slices", written_local);
      write(metadata_xml, "written_global_slices", written_global);
      write(metadata_xml, "projector_global_slices",
            SB::tomulti1d(std::vector<int>{g_proj[0], g_proj[1]}));
      write(metadata_xml, "projector_local_slices",
            SB::tomulti1d(std::vector<int>{t_proj[0], t_proj[1]}));
      if (is_left)
        write(metadata_xml, "hop_target_local_slices", hop_slices);
      write(metadata_xml, "zeroed_link_local_slices", cut_slices);
      write(metadata_xml, "projector_type", par.factorized.projector_type);
      write(metadata_xml, "num_intermediate_projectors", Nproj);
      write(metadata_xml, "projector_size", Pb);
      write(metadata_xml, "projector_index", projector_index_doc);
      write(metadata_xml, "projector_file", projector_file);
      write(metadata_xml, "projector_checksums",
            SB::tomulti1d(
                std::vector<double>{proj_checksum[0], proj_checksum[1]}));
      write(metadata_xml, "num_vecs", num_vecs);
      write(metadata_xml, "mass_label", par.contract.mass_label);
      write(metadata_xml, "parent_temporal_phase", bc_phase);
      write(metadata_xml, "parent_temporal_crossing_local_slice", t_cross);
      write(metadata_xml, "merged_projector_size", M);
      write(metadata_xml, "spin_components", spin.name);
      write(metadata_xml, "spin_components_size", Nsr);
      {
        multi1d<double> bre(Ns * Nsr), bim(Ns * Nsr);
        for (int i = 0; i < Ns * Nsr; ++i) {
          bre[i] = spin.B[i].real();
          bim[i] = spin.B[i].imag();
        }
        write(metadata_xml, "spin_projection_matrix_re", bre);
        write(metadata_xml, "spin_projection_matrix_im", bim);
      }
      write(metadata_xml, "spin_basis",
            std::string(spin.name == "all"
                            ? "DeGrand-Rossi (chroma), all four components"
                            : "kept Dirac-Pauli components a of psi_DP = U^dag "
                              "psi_DR, U = DiracToDRMat(); B[S][a] = U[S][a0+a] "
                              "stored as spin_projection_matrix (row-major, "
                              "B[S*Ns_r+a]); LEFT index reduced with conj(B), "
                              "RIGHT index with B"));
      write(metadata_xml, "antisymmetric_packing", packed);
      write(metadata_xml, "packing_block_size", Bo);
      write(metadata_xml, "packing_num_blocks", nb);
      write(metadata_xml, "packing_num_block_triples", packing.NB);
      // (no '<' in metadata text: the QDP XML writer does not escape it)
      write(metadata_xml, "packing_rule",
            std::string("entry ((i,P),(j,Q),(k,R)) of the full tensor: blocks "
                        "i/Bo, j/Bo, k/Bo; stable-sort the three slots by "
                        "block (permutation sigma); value = sgn(sigma) * "
                        "T[i',j',k',P',Q',R',b] at the sorted slots, with "
                        "i' = i mod Bo etc. and b the index of the sorted "
                        "block triple (alpha, beta, gamma), alpha not above beta not "
                        "above gamma, in lexicographic order (alpha outermost). "
                        "Unpacked when "
                        "packing_num_blocks = 1"));
      write(metadata_xml, "tensorOrder", std::string(order));
      write(metadata_xml, "value",
            std::string(is_left ? "LEFT_{ijk,PQR}(t') = sum_{IJK} "
                                  "Phi^{IJK}(t') L~^{(I,P),i} L~^{(J,Q),j} "
                                  "L~^{(K,R),k}"
                                : "RIGHT_{ijk,PQR}(t) = sum_{IJK} "
                                  "R~^{i,(I,P)} R~^{j,(J,Q)} R~^{k,(K,R)} "
                                  "Phi^{IJK}(t)^*"));
      std::vector<std::vector<multi1d<int>>> disps;
      for (const auto &disp : displacement_list)
        disps.push_back(std::vector<multi1d<int>>{SB::tomulti1d(disp[0]),
                                                  SB::tomulti1d(disp[1]),
                                                  SB::tomulti1d(disp[2])});
      write(metadata_xml, "displacements_left_middle_right", disps);
      std::vector<multi1d<int>> moms_xml;
      for (const auto &mom : unique_moms)
        moms_xml.push_back(SB::tomulti1d(mom));
      write(metadata_xml, "moms", moms_xml);
      std::vector<multi1d<int>> phasings_xml;
      for (const auto &it : unique_phases)
        phasings_xml.push_back(SB::tomulti1d(it));
      write(metadata_xml, "phasings", phasings_xml);
      pop(metadata_xml);
      std::string metadata = SB::broadcast(metadata_xml.str());

      SB::StorageTensor<11, SB::ComplexD> st(
          nobj.factorized_tensor_file, metadata, order,
          SB::kvcoors<11>(order, {{'i', Bo},
                                  {'j', Bo},
                                  {'k', Bo},
                                  {'P', Nsr},
                                  {'Q', Nsr},
                                  {'R', Nsr},
                                  {'b', packing.NB},
                                  {'t', parent_Lt},
                                  {'d', (int)displacement_list.size()},
                                  {'m', (int)unique_moms.size()},
                                  {'h', (int)unique_phases.size()}}),
          SB::Sparse, SB::checksum_type::BlockChecksum,
          par.contract.output_file_is_local ? SB::LocalFSFile
                                            : SB::SharedFSFile);

      const SB::Conjugation conj_side =
          is_left ? SB::NotConjugate : SB::Conjugate;
      double time_storing = 0;
      double antisym_max_rel = 0;
      int antisym_checks = 0;
      const double antisym_tol =
          1e4 * std::numeric_limits<typename SB::Complex::value_type>::epsilon();

      StopWatch swiss;
      swiss.reset();
      swiss.start();

      for (int h = 0; h < unique_phases.size(); ++h) {
        const auto &moms_set = phase_moms_combos.at(unique_phases[h]);
        const auto moms = SB::CoorMoms(moms_set.begin(), moms_set.end());

        SB::ColorContractionFn<SB::Complex> call(
            [&](SB::Tensor<5, SB::Complex> phi_elem, int disp, int first_tslice,
                int first_mom) {
              // phi_elem: Phi^{IJK} with order ijkmt on child-local slices
              // starting at first_tslice; rename the distillation indices to u,
              // v, w
              const int nt = phi_elem.kvdim().at('t');
              const int nm = phi_elem.kvdim().at('m');
              auto Phi =
                  phi_elem.rename_dims({{'i', 'u'}, {'j', 'v'}, {'k', 'w'}});
              // Requirement R2: check the antisymmetry of the elemental on the
              // first (t, m) slice of the chunk
              if (packed && nb > 1) {
                auto P0 = Phi.kvslice_from_size({{'m', 0}, {'t', 0}},
                                                {{'m', 1}, {'t', 1}});
                auto A = P0.template like_this<5, SB::Complex>(
                    SB::none, {}, SB::OnHost, SB::OnMaster);
                A.set_zero();
                P0.copyTo(A);
                double max_phi = 0, max_dev = 0;
                for (int sw = 0; sw < 2; ++sw) {
                  auto At = A.like_this();
                  At.set_zero();
                  if (sw == 0)
                    A.rename_dims({{'u', 'v'}, {'v', 'u'}}).copyTo(At);
                  else
                    A.rename_dims({{'v', 'w'}, {'w', 'v'}}).copyTo(At);
                  auto la = A.getLocal(), lt = At.getLocal();
                  if (la && lt) {
                    const SB::Complex *pa = la.data(), *pt = lt.data();
                    const std::size_t vol = la.volume();
                    for (std::size_t i = 0; i < vol; ++i) {
                      max_phi = std::max(max_phi, (double)std::abs(pa[i]));
                      max_dev =
                          std::max(max_dev, (double)std::abs(pa[i] + pt[i]));
                    }
                  }
                }
                QDPInternal::broadcast(max_phi);
                QDPInternal::broadcast(max_dev);
                const double rel = max_phi > 0 ? max_dev / max_phi : 0;
                antisym_max_rel = std::max(antisym_max_rel, rel);
                ++antisym_checks;
                if (rel > antisym_tol)
                  throw std::runtime_error(
                      "the baryon elemental of displacement entry " +
                      std::to_string(disp) +
                      " is not antisymmetric (max |Phi^IJK + Phi^JIK|, "
                      "|Phi^IJK + Phi^IKJ| relative to max |Phi| = " +
                      std::to_string(rel) +
                      "); antisymmetric_packing is not exact for it");
              }

              // Materialize the time slices of this chunk
              // (make_suitable_for_contraction needs a tensor whose allocation
              // matches its view)
              auto Gt = Gr[h].kvslice_from_size({{'t', first_tslice - t_lo}},
                                                {{'t', nt}})
                            .clone();

              // One block of the projector index of a slot, relabelled
              auto slot = [&](char n, char S, char o, int blk) {
                return Gt.rename_dims({{'n', n}, {'S', S}, {'o', o}})
                    .kvslice_from_size({{o, blk * Bo}}, {{o, Bo}})
                    .clone();
              };

              // Block triples alpha <= beta <= gamma of slots (i, j, k); nb = 1
              // is the unpacked tensor
              for (int gamma = 0; gamma < nb; ++gamma) {
                // Slot 3 (w): T1[u,v,R,k,m,t] = sum_w Phi[u,v,w] G[w,R,k]
                auto G3 = slot('w', 'R', 'k', gamma)
                              .make_suitable_for_contraction(Phi);
                auto T1 = Phi.template like_this<6, SB::Complex>(
                    "uvRkmt", {{'R', Nsr}, {'k', Bo}});
                T1.contract(Phi, {}, conj_side, G3, {}, conj_side);
                G3.release();

                for (int beta = 0; beta <= gamma; ++beta) {
                  // Slot 2 (v): T2[u,Q,j,R,k,m,t] = sum_v T1[u,v,...] G[v,Q,j]
                  auto G2 = slot('v', 'Q', 'j', beta)
                                .make_suitable_for_contraction(T1);
                  auto T2 = T1.template like_this<7, SB::Complex>(
                      "uQjRkmt", {{'Q', Nsr}, {'j', Bo}});
                  T2.contract(T1, {}, SB::NotConjugate, G2, {}, conj_side);
                  G2.release();

                  for (int alpha = 0; alpha <= beta; ++alpha) {
                    // Slot 1 (u): T3[P,i,Q,j,R,k,m,t] = sum_u T2[u,...] G[u,P,i]
                    auto G1 = slot('u', 'P', 'i', alpha)
                                  .make_suitable_for_contraction(T2);
                    auto T3 = T2.template like_this<8, SB::Complex>(
                        "PiQjRkmt", {{'P', Nsr}, {'i', Bo}});
                    T3.contract(T2, {}, SB::NotConjugate, G1, {}, conj_side);
                    G1.release();

                    const int b = packing.index(alpha, beta, gamma);
                    StopWatch tstoring;
                    tstoring.reset();
                    tstoring.start();
                    for (int m = 0; m < nm; ++m) {
                      int mom_idx =
                          std::find(unique_moms.begin(), unique_moms.end(),
                                    moms.at(first_mom + m)) -
                          unique_moms.begin();
                      if (mom_idx == unique_moms.size())
                        throw std::runtime_error("this shouldn't happen");
                      for (int t = 0; t < nt; ++t) {
                        const int tl = first_tslice + t;
                        if (t_write.count(tl) == 0)
                          continue;
                        st.kvslice_from_size({{'b', b},
                                              {'t', l2g[tl]},
                                              {'d', disp},
                                              {'m', mom_idx},
                                              {'h', h}},
                                             {{'b', 1},
                                              {'t', 1},
                                              {'d', 1},
                                              {'m', 1},
                                              {'h', 1}})
                            .copyFrom(T3.kvslice_from_size(
                                {{'t', t}, {'m', m}}, {{'t', 1}, {'m', 1}}));
                      }
                    }
                    tstoring.stop();
                    time_storing += tstoring.getTimeInSeconds();
                  }
                }
              }
              Phi.release();
            });

        const int max_t = bar.max_tslices_in_contraction == 0
                              ? n_t
                              : bar.max_tslices_in_contraction;
        for (int tfrom0 = 0, this_tsize = std::min(n_t, max_t); tfrom0 < n_t;
             tfrom0 += this_tsize, this_tsize = std::min(max_t, n_t - tfrom0)) {
          auto this_colorvec = colorvecs[h].kvslice_from_size(
              {{'t', tfrom0}}, {{'t', this_tsize}});
          SB::doMomDisp_colorContractions(
              u_smr, this_colorvec, moms, t_lo + tfrom0, displacement_list,
              bar.use_derivP, call, 0 /* all time slices in the chunk */,
              bar.max_moms_in_contraction, bar.max_vecs, SB::none,
              SB::OnDefaultDevice, SB::none);
        }
      }

      swiss.stop();
      if (packed && nb > 1) {
        push(xml_out, "ElementalAntisymmetryCheck");
        write(xml_out, "slices_checked", antisym_checks);
        write(xml_out, "max_relative_deviation", antisym_max_rel);
        write(xml_out, "tolerance", antisym_tol);
        pop(xml_out);
        QDPIO::cout << name << ": elemental antisymmetry, max relative "
                    << "deviation " << antisym_max_rel << " over "
                    << antisym_checks << " slices (tolerance " << antisym_tol
                    << ")" << std::endl;
      }
      QDPIO::cout << name << ": baryon tensors computed in time= "
                  << swiss.getTimeInSeconds() - time_storing
                  << " secs, writing time " << time_storing << " secs"
                  << std::endl;
    }

    SB::closeColorvecStorage(colorvecsSto);
  } catch (const std::exception &e) {
    QDP_error_exit("%s: caught exception: %s\n", name.c_str(), e.what());
  }

  pop(xml_out); // FactorizedBaryonTensor

  snoop.stop();
  QDPIO::cout << name << ": total time = " << snoop.getTimeInSeconds()
              << " secs" << std::endl;
  QDPIO::cout << name << ": ran successfully" << std::endl;

  END_CODE();
}

} // namespace InlineFactorizedBaryonTensorDistillationSuperbEnv
} // namespace Chroma

#endif // BUILD_SB
