/*! \file
 * \brief Compute propagators from distillation for the domain-decomposition approach
 *
 * Propagator calculation in distillation for domain decomposition:
 * V(t0)^\dagger * D^{-1} *V(t1) is approximate as follows assuming that t0 and t1 are on different domains,
 * t0 in S0, t1 in S1 and S0+S1=S := full lattice, and V(t) has only support on time-slice t:
 *   V(t0)^\dagger * D^{-1} * V(t1)
 *        \approx -V(S0,t0)^\dagger * D(S0,S0)^{-1}     * D(S0,S1) * D(S1,S1)^{-1} * V(S1,t1)
 *        \approx -V(S0,t0)^\dagger * D(S0,S0)^{-1} * P * D(S0,S1) * D(S1,S1)^{-1} * V(S1,t1)
 * where P is a projector with support on the internal boundaries of S0. The projector P has the
 * from \sum_{t \in internal boundaries of S0} H(t)*H(t)^\dagger and splits the original perambulator into two pieces:
 * a) the left:
 *   -V(S0,t0)^\dagger * D(S0,S0)^{-1} * H(S0,t),
 * b) the right:
 *   H(S0,t)^\dagger * D(S0,S1) * D(S1,S1)^{-1} * V(S1,t0)
 */

#include "qdp.h"
#include "fermact.h"
#include "meas/inline/hadron/inline_prop_and_matelem_distillation_dd_superb_w.h"
#include "meas/inline/abs_inline_measurement_factory.h"
#include "meas/glue/mesplq.h"
#include "qdp_map_obj.h"
#include "qdp_map_obj_disk.h"
#include "qdp_map_obj_disk_multiple.h"
#include "qdp_map_obj_memory.h"
#include "qdp_disk_map_slice.h"
#include "util/ferm/subset_vectors.h"
#include "util/ferm/key_prop_distillation.h"
#include "util/ferm/key_prop_colorvec.h"
#include "util/ferm/key_prop_matelem.h"
#include "util/ferm/key_val_db.h"
#include "util/ferm/transf.h"
#include "util/ferm/spin_rep.h"
#include "util/ferm/diractodr.h"
#include "util/ferm/twoquark_contract_ops.h"
#include "util/ferm/superb_contractions.h"
#include "util/ferm/mgproton.h"
#include "util/ft/sftmom.h"
#include "util/ft/time_slice_set.h"
#include "util/info/proginfo.h"
#include "actions/ferm/fermacts/fermact_factory_w.h"
#include "actions/ferm/fermacts/fermacts_aggregate_w.h"
#include "meas/inline/make_xml_file.h"

#include "meas/inline/io/named_objmap.h"

#include "chroma_config.h"

#include <set>

#ifdef BUILD_SB

namespace Chroma 
{ 

  //----------------------------------------------------------------------------
  namespace InlinePropAndMatElemDistillationDDSuperbEnv
  {
    //----------------------------------------------------------------------
    // Return a copy of u_full with the two temporal links that connect the
    // domain [t0, t0+tsize) to its complement set to zero:
    //   U_t(x, t0-1)        (hop t0-1      -> t0)
    //   U_t(x, t0+tsize-1)  (hop t0+tsize-1 -> t0+tsize)
    // The Dirac operator built from the result is block diagonal between the
    // domain and its complement, so a solve with a source inside one domain
    // gives D(S,S)^-1 with Dirichlet cuts, on the FULL lattice and with global
    // time coordinates. The global QDP Layout is never changed (QDP-JIT bakes
    // Layout::sitesOnNode() into every cached kernel, so re-creating the Layout
    // mid-run makes later kernels index out of bounds).
    //
    // NOTE: the clover term is computed from these links too, so the clover
    // leaves on the slices next to the cuts lose the terms that use the cut
    // link (same as zeroing the wrap links in the research code).
    //----------------------------------------------------------------------
    multi1d<LatticeColorMatrix> cutTemporalLinks(const multi1d<LatticeColorMatrix>& u_full, int t0,
						 int tsize)
    {
      const int Lt = Layout::lattSize()[Nd - 1];
      if (tsize <= 0 || tsize >= Lt)
      {
	QDPIO::cerr << "cutTemporalLinks: invalid range" << std::endl;
	QDP_abort(1);
      }
      const int t_cut0 = SB::normalize_coor(t0 - 1, Lt);
      const int t_cut1 = SB::normalize_coor(t0 + tsize - 1, Lt);

      LatticeReal mask = Real(1);
      mask = where(Layout::latticeCoordinate(Nd - 1) == Integer(t_cut0), LatticeReal(zero), mask);
      mask = where(Layout::latticeCoordinate(Nd - 1) == Integer(t_cut1), LatticeReal(zero), mask);

      multi1d<LatticeColorMatrix> u_cut(Nd);
      for (int mu = 0; mu < Nd; ++mu)
	u_cut[mu] = u_full[mu];
      u_cut[Nd - 1] = mask * u_full[Nd - 1];
      return u_cut;
    }

    LatticeFermion toLatticeFermion(const SB::Tensor<Nd + 5, SB::Complex>& chi, int t_source)
    {
      LatticeFermion r = zero;
      chi.copyTo(SB::asTensorView(r).kvslice_from_size({{'t', t_source}}));
      return r;
    }

    //! Propagator input
    void read(XMLReader& xml, const std::string& path, Params::NamedObject_t& input)
    {
      XMLReader inputtop(xml, path);

      read(inputtop, "gauge_id", input.gauge_id);
      read(inputtop, "left_colorvec_files", input.left_colorvec_files);
      read(inputtop, "right_colorvec_files", input.right_colorvec_files);
      read(inputtop, "frozen_colorvec_files", input.frozen_colorvec_files);
      read(inputtop, "prop_op_file", input.prop_op_file);
    }

    //! Propagator output
    void write(XMLWriter& xml, const std::string& path, const Params::NamedObject_t& input)
    {
      push(xml, path);

      write(xml, "gauge_id", input.gauge_id);
      write(xml, "left_colorvec_files", input.left_colorvec_files);
      write(xml, "right_colorvec_files", input.right_colorvec_files);
      write(xml, "frozen_colorvec_files", input.frozen_colorvec_files);
      write(xml, "prop_op_file", input.prop_op_file);

      pop(xml);
    }

    //! Propagator input
    void read(XMLReader& xml, const std::string& path, Params::Param_t::Phasing_t& input)
    {
      XMLReader inputtop(xml, path);

      read(inputtop, "sink", input.snk);
      if (input.snk.size() != Nd - 1)
      {
	throw std::runtime_error(std::string("phase sink should have ") + std::to_string(Nd - 1) +
				 " components");
      }
      read(inputtop, "source", input.src);
      if (input.src.size() != Nd - 1)
      {
	throw std::runtime_error(std::string("phase source should have ") + std::to_string(Nd - 1) +
				 " components");
      }
    }

    //! Propagator output
    void write(XMLWriter& xml, const std::string& path, const Params::Param_t::Phasing_t& input)
    {
      push(xml, path);

      write(xml, "sink", input.snk);
      write(xml, "source", input.src);

      pop(xml);
    }

    //! Propagator input
    void read(XMLReader& xml, const std::string& path, Params::Param_t::Contract_t& input)
    {
      XMLReader inputtop(xml, path);

      read(inputtop, "num_vecs", input.num_vecs);
      read(inputtop, "frozen_num_vecs", input.frozen_num_vecs);
      read(inputtop, "first_t_source", input.first_t_source);
      read(inputtop, "num_t_sources", input.num_t_sources);
      read(inputtop, "first_t_sink", input.first_t_sink);
      read(inputtop, "num_t_sinks", input.num_t_sinks);
      read(inputtop, "decay_dir", input.decay_dir);
      read(inputtop, "mass_label", input.mass_label);
      read(inputtop, "left_dom_t0", input.left_dom_t0);
      read(inputtop, "left_dom_size", input.left_dom_size);

      input.max_rhs = 8;
      if( inputtop.count("max_rhs") == 1 ) {
        read(inputtop, "max_rhs", input.max_rhs);
      }

      if (inputtop.count("phases") == 1)
      {
	read(inputtop, "phases", input.phases);
      }
      else if (inputtop.count("phase") == 1)
      {
	read(inputtop, "phase", input.phase);
	if (input.phase.size() != Nd - 1)
	{
	  throw std::runtime_error(std::string("phase tag should have ") + std::to_string(Nd - 1) +
				   " components");
	}
      }
      else
      {
	input.phase.resize(Nd - 1);
	for (int i = 0; i < Nd - 1; ++i)
	  input.phase[i] = 0;
      }

      input.use_device_for_contractions = true;
      if( inputtop.count("use_device_for_contractions") == 1 ) {
        read(inputtop, "use_device_for_contractions", input.use_device_for_contractions);
      }

      input.use_superb_format = true;
      if( inputtop.count("use_superb_format") == 1 ) {
	read(inputtop, "use_superb_format", input.use_superb_format);
      }

      input.output_file_is_local = false;
      if( inputtop.count("output_file_is_local") == 1 ) {
        read(inputtop, "output_file_is_local", input.output_file_is_local);
      }
    }

    //! Propagator output
    void write(XMLWriter& xml, const std::string& path, const Params::Param_t::Contract_t& input)
    {
      push(xml, path);

      write(xml, "num_vecs", input.num_vecs);
      write(xml, "frozen_num_vecs", input.frozen_num_vecs);
      write(xml, "decay_dir", input.decay_dir);
      write(xml, "first_t_source", input.first_t_source);
      write(xml, "num_t_sources", input.num_t_sources);
      write(xml, "first_t_sink", input.first_t_sink);
      write(xml, "num_t_sinks", input.num_t_sinks);
      write(xml, "left_dom_t0", input.left_dom_t0);
      write(xml, "left_dom_size", input.left_dom_size);
      write(xml, "mass_label", input.mass_label);
      write(xml, "max_rhs", input.max_rhs);
      write(xml, "phase", input.phase);
      write(xml, "phases", input.phases);
      write(xml, "use_superb_format", input.use_superb_format);
      write(xml, "output_file_is_local", input.output_file_is_local);
      write(xml, "use_device_for_contractions", input.use_device_for_contractions);

      pop(xml);
    }


    //! Propagator input
    void read(XMLReader& xml, const std::string& path, Params::Param_t& input)
    {
      XMLReader inputtop(xml, path);

      read(inputtop, "Propagator", input.prop);
      read(inputtop, "Contractions", input.contract);
    }

    //! Propagator output
    void write(XMLWriter& xml, const std::string& path, const Params::Param_t& input)
    {
      push(xml, path);

      write(xml, "Propagator", input.prop);
      write(xml, "Contractions", input.contract);

      pop(xml);
    }


    //! Propagator input
    void read(XMLReader& xml, const std::string& path, Params& input)
    {
      Params tmp(xml, path);
      input = tmp;
    }

    //! Propagator output
    void write(XMLWriter& xml, const std::string& path, const Params& input)
    {
      push(xml, path);
    
      write(xml, "Param", input.param);
      write(xml, "NamedObject", input.named_obj);

      pop(xml);
    }
  } // namespace InlinePropDistillationSuperbEnv

  //----------------------------------------------------------------------------
  namespace InlinePropAndMatElemDistillationDDSuperbEnv
  {
    namespace
    {
      AbsInlineMeasurement* createMeasurement(XMLReader& xml_in, 
					      const std::string& path) 
      {
	return new InlineMeas(Params(xml_in, path));
      }

      //! Local registration flag
      bool registered = false;
    }
      
    const std::string name = "PROP_AND_MATELEM_DISTILLATION_DD_SUPERB";

    //! Register all the factories
    bool registerAll() 
    {
      bool success = true; 
      if (! registered)
      {
	success &= WilsonTypeFermActsEnv::registerAll();
	success &= TheInlineMeasurementFactory::Instance().registerObject(name, createMeasurement);
	registered = true;
      }
      return success;
    }


    //----------------------------------------------------------------------------
    // Param stuff
    Params::Params() { frequency = 0; }

    Params::Params(XMLReader& xml_in, const std::string& path) 
    {
      try 
      {
	XMLReader paramtop(xml_in, path);

	if (paramtop.count("Frequency") == 1)
	  read(paramtop, "Frequency", frequency);
	else
	  frequency = 1;

	// Parameters for source construction
	read(paramtop, "Param", param);

	// Read in the output propagator/source configuration info
	read(paramtop, "NamedObject", named_obj);

	// Possible alternate XML file pattern
	if (paramtop.count("xml_file") != 0) 
	{
	  read(paramtop, "xml_file", xml_file);
	}
      }
      catch(const std::string& e) 
      {
	QDPIO::cerr << __func__ << ": Caught Exception reading XML: " << e << std::endl;
	QDP_abort(1);
      }
    }


    //----------------------------------------------------------------------------
    //----------------------------------------------------------------------------
    // Function call
    void 
    InlineMeas::operator()(unsigned long update_no,
			   XMLWriter& xml_out) 
    {
      // If xml file not empty, then use alternate
      if (params.xml_file != "")
      {
	std::string xml_file = makeXMLFileName(params.xml_file, update_no);

	push(xml_out, "PropDistillation");
	write(xml_out, "update_no", update_no);
	write(xml_out, "xml_file", xml_file);
	pop(xml_out);

	XMLFileWriter xml(xml_file);
	func(update_no, xml);
      }
      else
      {
	func(update_no, xml_out);
      }
    }


    // Real work done here
    void 
    InlineMeas::func(unsigned long update_no,
		     XMLWriter& xml_out) 
    {
      START_CODE();

      StopWatch snoop;
      snoop.reset();
      snoop.start();

      // Will use TimeSliceSet-s a lot
      const int decay_dir = params.param.contract.decay_dir;
      const int Lt        = Layout::lattSize()[decay_dir];

      // A sanity check
      if (decay_dir != Nd-1)
      {
	QDPIO::cerr << name << ": TimeSliceIO only supports decay_dir= " << Nd-1 << "\n";
	QDP_abort(1);
      }

      // Parse the phase
      std::vector<SB::Coor<3>> phasings; ///< list of all phasings
      std::map<int, std::set<int>>
	source_phasing_pairs; ///< frozen phasing -> list of phasing sources
      std::map<int, std::set<int>> sink_phasing_pairs; ///< frozen phasing -> list of phasing sink
      if (params.param.contract.phase.size() > 0)
      {
	phasings.push_back(SB::toCoor(params.param.contract.phase));
	source_phasing_pairs[0] = std::set<int>{0};
	sink_phasing_pairs[0] = std::set<int>{0};
      }
      else if (params.param.contract.phases.size() > 0)
      {
	if (!params.param.contract.use_superb_format)
	{
	  throw std::runtime_error(
	    "only the new format has support for `phases'; please set 'use_superb_format' to true");
	}
	for (const auto phasing_pair : params.param.contract.phases)
	{
	  auto src = SB::toCoor(phasing_pair.src);
	  auto snk_neg = SB::toCoor(phasing_pair.snk);
	  auto snk = SB::Coor<3>{-snk_neg[0], -snk_neg[1], -snk_neg[2]};
	  int src_idx =
	    std::find(phasings.begin(), phasings.end(), src) - phasings.begin();
	  if (src_idx == phasings.size())
	    phasings.push_back(src);
	  int snk_idx =
	    std::find(phasings.begin(), phasings.end(), snk) - phasings.begin();
	  if (snk_idx == phasings.size())
	    phasings.push_back(snk);
	  for (const auto idx : std::array<int, 2>{src_idx, snk_idx})
	  {
	    source_phasing_pairs[idx].insert(src_idx);
	    sink_phasing_pairs[idx].insert(snk_idx);
	  }
	}
      }
      else
      {
	phasings.push_back(SB::Coor<Nd - 1>{{}});
	source_phasing_pairs[0] = std::set<int>{0};
	sink_phasing_pairs[0] = std::set<int>{0};
      }

      // Test and grab a reference to the gauge field
      multi1d<LatticeColorMatrix> u;
      XMLBufferWriter gauge_xml;
      try
      {
	//Removing auto type below
	u = TheNamedObjMap::Instance().getData< multi1d<LatticeColorMatrix> >(params.named_obj.gauge_id);
	TheNamedObjMap::Instance().get(params.named_obj.gauge_id).getRecordXML(gauge_xml);
      }
      catch( std::bad_cast ) 
      {
	QDPIO::cerr << name << ": caught dynamic cast error" << std::endl;
	QDP_abort(1);
      }
      catch (const std::string& e) 
      {
	QDPIO::cerr << name << ": std::map call failed: " << e << std::endl;
	QDP_abort(1);
      }

      QDPIO::cout << "Gauge field size: " << u.size()
	                  << std::endl;

      assert(u.size() == Nd);

      push(xml_out, "PropDistillation");
      write(xml_out, "update_no", update_no);

      QDPIO::cout << name << ": propagator calculation" << std::endl;

      proginfo(xml_out);    // Print out basic program info

      // Write out the input
      write(xml_out, "Input", params);

      // Write out the config header
      write(xml_out, "Config_info", gauge_xml);

      push(xml_out, "Output_version");
      write(xml_out, "out_version", 1);
      pop(xml_out);

      //
      // DB storage
      //
      SB::StorageTensor<9, SB::ComplexD> st;

      // Open the file, and write the meta-data and the binary for this operator
      {
	// Read order; letter meaning:
	//   n/N: frozen/source or sink eigenvector index
	//   s/q: frozen/source or sink spin index
	//   p/P: frozen/source or sink time slice
	//   h/H: frozen/source or sink phasing
	//   d: side left (0) or right (1)
	const char* order = "sqnNpPhHd";
	XMLBufferWriter metadata_xml;
	push(metadata_xml, "DBMetaData");
	write(metadata_xml, "id", std::string("propElemDDOp"));
	write(metadata_xml, "lattSize", QDP::Layout::lattSize());
	write(metadata_xml, "domain_left_t0", params.param.contract.left_dom_t0);
	write(metadata_xml, "domain_left_size", params.param.contract.left_dom_size);
	write(metadata_xml, "decay_dir", params.param.contract.decay_dir);
	proginfo(metadata_xml); // Print out basic program info
	write(metadata_xml, "Config_info", gauge_xml);
	write(metadata_xml, "Params", params.param);
	write(metadata_xml, "mass_label", params.param.contract.mass_label);
	write(metadata_xml, "tensorOrder", order);
	// Sign convention: the left piece is stored as in the docs, Q_l = -V^dag D00^-1 H, so that
	// tau ~ Q_l Q_r with no extra sign downstream. BARYON_MATELEM_COLORVEC_DD_SUPERB requires
	// this flag (files written before it carry +V^dag D00^-1 H).
	write(metadata_xml, "left_piece_sign", -1);
	std::vector<multi1d<int>> phasings_xml;
	for (const auto& it : phasings)
	  phasings_xml.push_back(SB::tomulti1d(it));
	write(metadata_xml, "phasings", phasings_xml);
	pop(metadata_xml);

	// NOTE: metadata_xml only has a valid value on Master node; so do a broadcast
	std::string metadata = SB::broadcast(metadata_xml.str());

	st = SB::StorageTensor<9, SB::ComplexD>(
	  params.named_obj.prop_op_file, metadata, order,
	  SB::kvcoors<9>(order,
			 {
			   {'s', Ns},
			   {'q', Ns},
			   {'n', params.param.contract.frozen_num_vecs},
			   {'N', params.param.contract.num_vecs},
			   {'p', Lt},
			   {'P', Lt},
			   {'h', (int)phasings.size()},
			   {'H', (int)phasings.size()},
			   {'d', 2},
			 }),
	  SB::Sparse, SB::checksum_type::BlockChecksum,
	  params.param.contract.output_file_is_local ? SB::LocalFSFile : SB::SharedFSFile);
      }

      // Check the time-slice sinks and sources
      const int left_dom_t0 = params.param.contract.left_dom_t0;
      const int left_dom_size = params.param.contract.left_dom_size;
      const int first_t_source = params.param.contract.first_t_source;
      const int num_t_sources = params.param.contract.num_t_sources;
      const int first_t_sink = params.param.contract.first_t_sink;
      const int num_t_sinks = params.param.contract.num_t_sinks;
      if (left_dom_size < 1 || left_dom_size > Lt)
	throw std::runtime_error("Invalid value of left_dom_size: it should be greater than zero "
				 "and smaller than the full lattice extension");

      if (SB::normalize_coor(first_t_source - left_dom_t0, Lt) < left_dom_size)
	throw std::runtime_error(
	  "Invalid value of first_t_source: it should be outside the left domain");
      if (SB::normalize_coor(first_t_source - (left_dom_t0 + left_dom_size), Lt) + num_t_sources >
	  Lt - left_dom_size)
	throw std::runtime_error(
	  "Invalid value of num_t_sources: some source time-slices are on the left domain");
      if (SB::normalize_coor(first_t_sink - left_dom_t0, Lt) >= left_dom_size)
	throw std::runtime_error(
	  "Invalid value of first_t_sink: it should be inside the left domain");
      if (SB::normalize_coor(first_t_sink - left_dom_t0, Lt) + num_t_sinks > left_dom_size)
	throw std::runtime_error(
	  "Invalid value of num_t_sinks: some sink time-slices are not on the left domain");

      // Avoid stupid even-odd issues: chroma may store the fields on an even-odd ordering making cumbersome
      // many operations on fields, but moving data across different lattice subsets is the worse
      if (left_dom_t0 % 2 != 0 || left_dom_size % 2 != 0)
	throw std::runtime_error("Unsupported subset for the left domain: it has to start on an "
				 "even time-slice and have an even time-slices");

      // Read in the source along with relevant information.
      const std::vector<int> frozen_t_sources{
	left_dom_t0, SB::normalize_coor(left_dom_t0 + left_dom_size - 1, Lt)};
      const std::vector<int> right_frozen_t_sources{
	SB::normalize_coor(left_dom_t0 - 1, Lt),
	SB::normalize_coor(left_dom_t0 + left_dom_size, Lt)};
      const int frozen_num_vecs = params.param.contract.frozen_num_vecs;
      std::vector<SB::Tensor<Nd + 3, SB::Complex>> frozen_colorvecs;
      {
	SB::ColorvecsStorage frozenColorvecsSto =
	  SB::openColorvecStorage(params.named_obj.frozen_colorvec_files);
	for (const auto frozen_t_source : frozen_t_sources)
	{
	  frozen_colorvecs.push_back(
	    SB::getColorvecs<SB::Complex>(frozenColorvecsSto, u, decay_dir, frozen_t_source, 1,
					  frozen_num_vecs, "cxyzXnt", SB::Coor<3>{{}}));
	}
	SB::closeColorvecStorage(frozenColorvecsSto);
      }

      // Gauge field with the links between the left and right domains cut: the operator is
      // block diagonal, so one solver gives D(S0,S0)^-1 and D(S1,S1)^-1 on the full lattice
      QDPIO::cout << "Try the various factories" << std::endl;
      const auto u_dd = cutTemporalLinks(u, left_dom_t0, left_dom_size);
      SB::ChimeraSolver PP{params.param.prop.fermact, params.param.prop.invParam, u_dd};

      {
	StopWatch swatch;
	swatch.reset();

	// Read in the source along with relevant information.
	SB::ColorvecsStorage colorvecsSto =
	  SB::openColorvecStorage(params.named_obj.left_colorvec_files);

	swatch.start();

	//
	// Loop over the source color and spin, creating the source
	// and calling the relevant propagator routines.
	//
	const int num_vecs = params.param.contract.num_vecs;
	const int max_rhs = params.param.contract.max_rhs;

	// Loop over each frozen time source at the interior of the left domain
	for (int frozen_t_source_index = 0; frozen_t_source_index < frozen_t_sources.size();
	     ++frozen_t_source_index)
	{
	  const auto frozen_t_source = frozen_t_sources.at(frozen_t_source_index);
	  const auto frozen_t_source_on_left = frozen_t_source; // global time
	  QDPIO::cout << "frozen t_source = " << frozen_t_source << std::endl;
	  const auto first_t_sink_on_left = first_t_sink; // global time
	  SB::Tensor<Nd + 3, SB::Complex> sink_colorvec = SB::getColorvecs<SB::Complex>(
	    colorvecsSto, u, decay_dir, first_t_sink_on_left, num_t_sinks, num_vecs, "cxyzXnt",
	    SB::Coor<3>{{}}, SB::OnDefaultDevice);

	  for (const auto& it : sink_phasing_pairs)
	  {
	    int phasing_src_idx = it.first;

	    // Get all eigenvectors for `t_source`
	    auto source_colorvec =
	      SB::phaseColorvecs(frozen_colorvecs.at(frozen_t_source_index),
				 frozen_t_source_on_left, phasings[phasing_src_idx]);

	    for (int spin_source = 0; spin_source < Ns; ++spin_source)
	    {
	      // Invert the source for `spin_source` spin and retrieve `num_tslices` tslices starting from tslice `first_tslice`
	      // NOTE: s is spin source, and S is spin sink
	      SB::Tensor<Nd + 5, SB::Complex> quark_solns =
		SB::doInversion(PP, source_colorvec, frozen_t_source_on_left, first_t_sink_on_left,
				num_t_sinks, {spin_source}, max_rhs, "cxyzXnSst");

	      StopWatch snarss1;
	      snarss1.reset();
	      snarss1.start();

	      for (int phasing_snk_idx : it.second)
	      {
		// Phase the sink
		auto colorvec_snk =
		  SB::phaseColorvecs(sink_colorvec, first_t_sink_on_left, phasings[phasing_snk_idx]);

		// Contract the distillation elements
		// NOTE: N: is colorvec in sink, and n is colorvec in source
		SB::Tensor<5, SB::Complex> elems("NnSst",
						 {num_vecs, frozen_num_vecs, Ns, 1, num_t_sinks},
						 SB::OnHost, SB::OnMaster);
		elems.contract(colorvec_snk, {{'n', 'N'}}, SB::Conjugate, quark_solns, {},
			       SB::NotConjugate);

		// Store Q_l = -V^dag D00^-1 H (see `left_piece_sign` in the metadata)
		auto elems_neg = elems.like_this();
		elems.scale(-1).copyTo(elems_neg);

		snarss1.stop();
		QDPIO::cout << "Time to contract for one spin source : "
			    << snarss1.getTimeInSeconds() << " secs" << std::endl;

		snarss1.reset();
		snarss1.start();

		st.kvslice_from_size(
		    {{'s', spin_source},
		     {'p', frozen_t_source},
		     {'P', first_t_sink},
		     {'h', phasing_src_idx},
		     {'H', phasing_snk_idx},
		     {'d', 0 /* left */}},
		    {{'s', 1}, {'p', 1}, {'P', num_t_sinks}, {'h', 1}, {'H', 1}, {'d', 1}})
		  .copyFrom(elems_neg.rename_dims({{'S', 'q'}, {'t', 'P'}}));
	      }

	      snarss1.stop();
	      QDPIO::cout << "Time to store the props : " << snarss1.getTimeInSeconds() << " secs"
			  << std::endl;
	    }
	  }
	}

	// Close colorvecs storage
	SB::closeColorvecStorage(colorvecsSto);

	swatch.stop();
	QDPIO::cout << "Propagators computed: time= " << swatch.getTimeInSeconds() << " secs"
		    << std::endl;
      }

      // ------------------------------------------------------------------------------------
      // Right piece
      //
      //   Q_r[n,q; N,s](t1) = <H_n e_q| D01 D11^-1 |V_N e_s>
      //
      // where H_n e_q is a frozen vector with spin q on a frozen slice tb of the left domain and
      // V_N e_s is a source vector with spin s at t1 in the right domain. By g5-hermiticity
      //
      //   conj(Q_r[n,q; N,s]) = <V_N e_s| g5 D11^-1 D10 g5 |H_n e_q>.
      //
      // The hop D10 from tb to its neighbour tb' in the right domain is the Wilson hopping term,
      // (spin projector) x (temporal link), so it factorizes:
      //
      //   D10 g5 (H_n x e_q) = chi_n x (A e_q),
      //
      // with chi_n the link-transported H_n on tb' and A a 4x4 spin matrix (A is measured below
      // with the fermion action's own operator, and the factorization is checked). Then D11^-1
      // is only needed on spin-diagonal sources chi_n x e_s', which doInversion supports:
      //
      //   Q_r[n,q; N,s] = sum_{S,s'} conj(g5)[s,S] conj(E)[N,n,S,s'] conj(A)[s',q],
      //   E[N,n,S,s'] = sum_x conj(V_N(x,t1)) (D11^-1 (chi_n x e_s'))_S(x,t1).
      //
      // That is 2 x frozen_num_vecs x Ns solves for all the source time-slices at once.
      // Stored with d=1 and the same label convention as the left piece (see `order` above):
      // n/N frozen/source vectors, s/q frozen/source spins, p/P frozen/source time-slices,
      // h/H frozen/source phasings.
      // ------------------------------------------------------------------------------------
      for (const auto& it : source_phasing_pairs)
      {
	const int phasing_src_idx = it.first; // phasing of the frozen vectors
	const int frozen_num_vecs = params.param.contract.frozen_num_vecs;
	const int num_vecs = params.param.contract.num_vecs;
	const int max_rhs = params.param.contract.max_rhs;
	const int g5 = Ns * Ns - 1;

	StopWatch swatch;
	swatch.reset();
	swatch.start();

	// conj(gamma_5) as a 4x4 matrix with labels sS
	SB::Tensor<2, SB::Complex> G5c("sS", {Ns, Ns}, SB::OnHost, SB::OnEveryoneReplicated);
	{
	  SpinMatrix one = 1.0;
	  SpinMatrix g5m = Gamma(g5) * one;
	  for (int i = 0; i < Ns; ++i)
	  {
	    for (int j = 0; j < Ns; ++j)
	    {
	      Complex c = peekSpin(g5m, i, j);
	      G5c.set({i, j}, SB::Complex(toDouble(real(c)), -toDouble(imag(c))));
	    }
	  }
	  // small host tensors are contracted OnMaster, as the rest of the contractions here
	  G5c = G5c.make_sure(SB::none, SB::none, SB::OnMaster);
	}

	// For each boundary: chi_n on the neighbour slice and conj(A) with labels sq
	std::vector<SB::Tensor<Nd + 3, SB::Complex>> chi_colorvecs;
	std::vector<SB::Tensor<2, SB::Complex>> Ac_mats;
	{
	  std::istringstream xml_s(params.param.prop.fermact.xml);
	  XMLReader fermacttop(xml_s);
	  auto S_f(TheFermionActionFactory::Instance().createObject(
	    params.param.prop.fermact.id, fermacttop, params.param.prop.fermact.path));
	  // NOTE: hold the state in a Handle here; genLinOp only takes a Handle by value and the
	  // linear operator does not keep it, so a raw pointer would be freed when genLinOp returns
	  Handle<FermState<LatticeFermion, multi1d<LatticeColorMatrix>, multi1d<LatticeColorMatrix>>>
	    state(S_f->createState(u));
	  Handle<LinearOperator<LatticeFermion>> fLinOp(S_f->genLinOp(state));
	  // links as seen by the operator (boundary conditions and smearing applied); copied so
	  // they do not depend on the lifetime of the state
	  const multi1d<LatticeColorMatrix> uf = state->getLinks();

	  for (int b_idx = 0; b_idx < frozen_t_sources.size(); ++b_idx)
	  {
	    const int tb = frozen_t_sources.at(b_idx);         // frozen slice, left domain
	    const int tbp = right_frozen_t_sources.at(b_idx);  // neighbour slice, right domain
	    const bool forward = (tbp == SB::normalize_coor(tb + 1, Lt));
	    if (!forward && tbp != SB::normalize_coor(tb - 1, Lt))
	      throw std::runtime_error("right piece: the neighbour slice is not next to the frozen slice");

	    LatticeReal mask = zero;
	    {
	      LatticeReal one_r = Real(1);
	      mask = where(Layout::latticeCoordinate(Nd - 1) == Integer(tbp), one_r, mask);
	    }

	    auto frozen_phased =
	      SB::phaseColorvecs(frozen_colorvecs.at(b_idx), tb, phasings[phasing_src_idx]);
	    auto chi = frozen_phased.like_this();
	    chi.set_zero();

	    std::array<std::array<std::complex<double>, Ns>, Ns> A{}; // A[s'][q]
	    double max_rel_res = 0;

	    for (int i = 0; i < frozen_num_vecs; ++i)
	    {
	      // H_i on slice tb, spin component 0
	      LatticeFermion f0 = zero;
	      frozen_phased.kvslice_from_size({{'n', i}}, {{'n', 1}})
		.copyTo(SB::asTensorView(f0).kvslice_from_size({{'t', tb}}, {{'t', 1}}));
	      LatticeColorVector cv = peekSpin(f0, 0);

	      // chi_i: H_i transported to tb' with the temporal link
	      LatticeColorVector chi_i;
	      if (forward)
		chi_i = shift(adj(uf[Nd - 1]) * cv, BACKWARD, Nd - 1);
	      else
		chi_i = uf[Nd - 1] * shift(cv, FORWARD, Nd - 1);
	      chi_i = mask * chi_i;
	      const double chi_norm2 = toDouble(norm2(chi_i));
	      if (!(chi_norm2 > 0))
		throw std::runtime_error("right piece: a transported frozen vector vanishes");

	      for (int q = 0; q < Ns; ++q)
	      {
		// eta = (D g5 (H_i x e_q)) restricted to tb', i.e. D10 g5 (H_i x e_q)
		LatticeFermion src = zero, eta = zero;
		pokeSpin(src, cv, q);
		LatticeFermion g5src = Gamma(g5) * src;
		(*fLinOp)(eta, g5src, PLUS);
		eta = mask * eta;

		// Measure A from the first vector; check the factorization on all of them
		if (i == 0)
		{
		  for (int sp = 0; sp < Ns; ++sp)
		  {
		    LatticeColorVector eta_sp = peekSpin(eta, sp);
		    DComplex c = innerProduct(chi_i, eta_sp);
		    A[sp][q] = std::complex<double>(toDouble(real(c)), toDouble(imag(c))) / chi_norm2;
		  }
		}
		LatticeFermion model = zero;
		for (int sp = 0; sp < Ns; ++sp)
		{
		  Complex a = cmplx(Real(A[sp][q].real()), Real(A[sp][q].imag()));
		  LatticeColorVector tmp = a * chi_i;
		  pokeSpin(model, tmp, sp);
		}
		const double eta_n2 = toDouble(norm2(eta));
		const double res_n2 = toDouble(norm2(eta - model));
		if (eta_n2 > 0)
		  max_rel_res = std::max(max_rel_res, std::sqrt(res_n2 / eta_n2));
	      }

	      // Store chi_i as a colorvec on tb'
	      LatticeFermion chi_f = zero;
	      pokeSpin(chi_f, chi_i, 0);
	      SB::asTensorView(chi_f)
		.kvslice_from_size({{'t', tbp}, {'s', 0}}, {{'t', 1}, {'s', 1}})
		.copyTo(chi.kvslice_from_size({{'n', i}}, {{'n', 1}}));
	    }

	    QDPIO::cout << "Right piece: hop " << tb << " -> " << tbp
			<< ", spin matrix A (rows s', cols q):" << std::endl;
	    for (int sp = 0; sp < Ns; ++sp)
	    {
	      QDPIO::cout << "   ";
	      for (int q = 0; q < Ns; ++q)
		QDPIO::cout << " (" << A[sp][q].real() << "," << A[sp][q].imag() << ")";
	      QDPIO::cout << std::endl;
	    }
	    QDPIO::cout << "Right piece: max relative residual of the hop factorization = "
			<< max_rel_res << std::endl;
	    if (!(max_rel_res < 1e-10))
	      throw std::runtime_error(
		"right piece: the boundary hop does not factorize as chi x (A e_q); is the fermion "
		"action a nearest-neighbour Wilson-type action?");

	    SB::Tensor<2, SB::Complex> Ac("sq", {Ns, Ns}, SB::OnHost, SB::OnEveryoneReplicated);
	    for (int sp = 0; sp < Ns; ++sp)
	      for (int q = 0; q < Ns; ++q)
		Ac.set({sp, q}, SB::Complex(std::conj(A[sp][q])));
	    chi_colorvecs.push_back(chi);
	    Ac_mats.push_back(Ac.make_sure(SB::none, SB::none, SB::OnMaster));
	  }
	}

	// Source distillation vectors on the source time-slices (global times)
	SB::ColorvecsStorage colorvecsSto =
	  SB::openColorvecStorage(params.named_obj.right_colorvec_files);
	SB::Tensor<Nd + 3, SB::Complex> source_colorvec = SB::getColorvecs<SB::Complex>(
	  colorvecsSto, u, decay_dir, first_t_source, num_t_sources, num_vecs, "cxyzXnt",
	  SB::Coor<3>{{}}, SB::OnDefaultDevice);

	for (int b_idx = 0; b_idx < frozen_t_sources.size(); ++b_idx)
	{
	  const int tbp = right_frozen_t_sources.at(b_idx);
	  QDPIO::cout << "frozen t_source = " << frozen_t_sources.at(b_idx)
		      << " (right-domain solves from t = " << tbp << ")" << std::endl;

	  // conj(E)[N,n,S,s',t] for each source phasing
	  std::map<int, SB::Tensor<5, SB::Complex>> Ec;
	  for (int phasing_snk_idx : it.second)
	    Ec.emplace(phasing_snk_idx,
		       SB::Tensor<5, SB::Complex>("NnSst",
						  {num_vecs, frozen_num_vecs, Ns, Ns, num_t_sources},
						  SB::OnHost, SB::OnMaster));

	  for (int spin_source = 0; spin_source < Ns; ++spin_source)
	  {
	    // Solve D11 psi = chi_n x e_s' on the cut field; keep the source time-slices
	    SB::Tensor<Nd + 5, SB::Complex> quark_solns =
	      SB::doInversion(PP, chi_colorvecs.at(b_idx), tbp, first_t_source, num_t_sources,
			      {spin_source}, max_rhs, "cxyzXnSst");

	    StopWatch snarss1;
	    snarss1.reset();
	    snarss1.start();

	    for (int phasing_snk_idx : it.second)
	    {
	      auto colorvec_src =
		SB::phaseColorvecs(source_colorvec, first_t_source, phasings[phasing_snk_idx]);
	      SB::Tensor<5, SB::Complex> elems("NnSst",
					       {num_vecs, frozen_num_vecs, Ns, 1, num_t_sources},
					       SB::OnHost, SB::OnMaster);
	      elems.contract(colorvec_src, {{'n', 'N'}}, SB::NotConjugate, quark_solns, {},
			     SB::Conjugate);
	      elems.copyTo(
		Ec.at(phasing_snk_idx).kvslice_from_size({{'s', spin_source}}, {{'s', 1}}));
	    }

	    snarss1.stop();
	    QDPIO::cout << "Time to contract for one spin source : " << snarss1.getTimeInSeconds()
			<< " secs" << std::endl;
	  }

	  StopWatch snarss1;
	  snarss1.reset();
	  snarss1.start();

	  for (int phasing_snk_idx : it.second)
	  {
	    // Q_r[N,n,t,q,s] = sum_{S,s'} conj(g5)[s,S] conj(E)[N,n,S,s',t] conj(A)[s',q]
	    auto EA = SB::contract<5>(Ec.at(phasing_snk_idx), Ac_mats.at(b_idx), "s"); // NnStq
	    auto Qr_rep = SB::contract<5>(EA, G5c, "S");                              // Nntqs
	    // Relabel to the storage convention: frozen spin q->s, source spin s->q, time t->P
	    auto Qr_lab = Qr_rep.rename_dims({{'q', 'a'}, {'s', 'b'}, {'t', 'P'}})
			    .rename_dims({{'a', 's'}, {'b', 'q'}}); // NnPsq
	    SB::Tensor<5, SB::Complex> Qr("NnPsq",
					  {num_vecs, frozen_num_vecs, num_t_sources, Ns, Ns},
					  SB::OnHost, SB::OnMaster);
	    Qr_lab.copyTo(Qr);

	    st.kvslice_from_size({{'p', frozen_t_sources.at(b_idx)},
				  {'P', first_t_source},
				  {'h', phasing_src_idx},
				  {'H', phasing_snk_idx},
				  {'d', 1 /* right */}},
				 {{'p', 1}, {'P', num_t_sources}, {'h', 1}, {'H', 1}, {'d', 1}})
	      .copyFrom(Qr);
	  }

	  snarss1.stop();
	  QDPIO::cout << "Time to store the props : " << snarss1.getTimeInSeconds() << " secs"
		      << std::endl;
	}

	// Close colorvecs storage
	SB::closeColorvecStorage(colorvecsSto);

	swatch.stop();
	QDPIO::cout << "Propagators computed: time= " << swatch.getTimeInSeconds() << " secs"
		    << std::endl;
      }
      pop(xml_out);  // prop_dist

      snoop.stop();
      QDPIO::cout << name << ": total time = "
		  << snoop.getTimeInSeconds() 
		  << " secs" << std::endl;

      QDPIO::cout << name << ": ran successfully" << std::endl;

      END_CODE();
    }

  }

} // namespace Chroma

#endif // BUILD_SB
