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
    // Extract timeslices [t0,t1) of u_full into a gauge field living on its
    // own (Lx,Ly,Lz,t1-t0) lattice.
    //
    // PRECONDITION:  QDP::Layout is currently set to the FULL lattice size
    //                that u_full lives on.
    // POSTCONDITION: QDP::Layout is set to the SUB lattice size
    //                (Lx,Ly,Lz,t1-t0). The caller is responsible for putting
    //                the Layout back afterwards if it needs the full lattice
    //                again (e.g. before extracting the second window).
    //----------------------------------------------------------------------
    multi1d<LatticeColorMatrix> extractTimeslices(const multi1d<LatticeColorMatrix>& u_full, int t0,
						  int tsize)
    {
      multi1d<int> nrow_full = Layout::lattSize();
      const int Nt_sub = tsize;
      t0 = SB::normalize_coor(t0, nrow_full[Nd - 1]);
      if (Nt_sub <= 0)
      {
	QDPIO::cerr << "extractTimeslices: invalid range" << std::endl;
	QDP_abort(1);
      }

      long spatial_vol = 1;
      for (int mu = 0; mu < Nd - 1; ++mu)
	spatial_vol *= nrow_full[mu];
      long vol_sub = spatial_vol * Nt_sub;

      // Host-side buffer, replicated on every rank (peekSite already does the
      // necessary global communication and returns the same value everywhere).
      multi1d<multi1d<ColorMatrix>> buf(Nd);
      for (int mu = 0; mu < Nd; ++mu)
	buf[mu].resize(vol_sub);

      // --- Step 1: read the requested timeslices out of u_full on the FULL layout ---
      {
	multi1d<int> coord(Nd);
	for (int t = t0, i = 0; i < tsize; ++i)
	{
	  coord[Nd - 1] = SB::normalize_coor(t, nrow_full[Nd - 1]);
	  for (long s = 0; s < spatial_vol; ++s)
	  {
	    long rem = s;
	    for (int mu = 0; mu < Nd - 1; ++mu)
	    {
	      coord[mu] = rem % nrow_full[mu];
	      rem /= nrow_full[mu];
	    }

	    long sub_site = i + Nt_sub * s; // must match Step 2's indexing

	    for (int mu = 0; mu < Nd; ++mu)
	      buf[mu][sub_site] = peekSite(u_full[mu], coord);
	  }
	}
      }

      // --- Step 2: switch the global Layout to the smaller lattice ---
      multi1d<int> nrow_sub = nrow_full;
      nrow_sub[Nd - 1] = Nt_sub;

      Layout::destroy();
      Layout::setLattSize(nrow_sub);
      Layout::create();

      // --- Step 3: re-insert the buffered links on the new (sub) layout ---
      multi1d<LatticeColorMatrix> u_sub(Nd);
      for (int mu = 0; mu < Nd; ++mu)
	u_sub[mu] = zero;

      {
	multi1d<int> coord(Nd);
	for (int t = 0; t < Nt_sub; ++t)
	{
	  coord[Nd - 1] = t;
	  for (long s = 0; s < spatial_vol; ++s)
	  {
	    long rem = s;
	    for (int mu = 0; mu < Nd - 1; ++mu)
	    {
	      coord[mu] = rem % nrow_sub[mu];
	      rem /= nrow_sub[mu];
	    }

	    long sub_site = t + Nt_sub * s;

	    for (int mu = 0; mu < Nd; ++mu)
	      pokeSite(u_sub[mu], buf[mu][sub_site], coord);
	  }
	}
      }

      return u_sub;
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
      const multi1d<int> nrow = Layout::lattSize();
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
	SB::normalize_coor(left_dom_t0 + left_dom_size + 1, Lt)};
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

      {
	StopWatch swatch;
	swatch.reset();
	QDPIO::cout << "Try the various factories" << std::endl;

	// Select the gauge fields on the left domain
	// WARNING: now the lattice layout is restricted to the left domain
	const auto u_left = extractTimeslices(u, params.param.contract.left_dom_t0,
					      params.param.contract.left_dom_size);

	// Initialize fermion action and create the solver
	SB::ChimeraSolver PP{params.param.prop.fermact, params.param.prop.invParam, u_left};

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
	  const auto frozen_t_source_on_left =
	    SB::normalize_coor(frozen_t_source - left_dom_t0, Lt);
	  QDPIO::cout << "frozen t_source = " << frozen_t_source << std::endl;
	  const auto first_t_sink_on_left = SB::normalize_coor(first_t_sink - left_dom_t0, Lt);
	  SB::Tensor<Nd + 3, SB::Complex> sink_colorvec = SB::getColorvecs<SB::Complex>(
	    colorvecsSto, u_left, decay_dir, first_t_sink_on_left, num_t_sinks, num_vecs, "cxyzXnt",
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
		  .copyFrom(elems.rename_dims({{'S', 'q'}, {'t', 'P'}}));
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

	// Restore layout
	Layout::destroy();
	Layout::setLattSize(nrow);
	Layout::create();
      }

      for (const auto& it : source_phasing_pairs)
      {
	const auto right_dom_t0 = SB::normalize_coor(left_dom_t0 + left_dom_size, Lt);
	const auto right_dom_size = Lt - left_dom_size;

	const int phasing_src_idx = it.first;
	const int frozen_num_vecs = params.param.contract.frozen_num_vecs;

	// Replace frozen_colorvecs(t_right) = D^\dagger * frozen_colorvecs(t_left)
	std::vector<SB::Tensor<Nd + 3, SB::ComplexD>> frozen_colorvecs_on_right;
	{
	  std::istringstream xml_s(params.param.prop.fermact.xml);
	  XMLReader fermacttop(xml_s);
	  auto S_f(TheFermionActionFactory::Instance().createObject(
	    params.param.prop.fermact.id, fermacttop, params.param.prop.fermact.path));
	  auto state(S_f->createState(u));
	  LinearOperator<LatticeFermion>* fLinOp = S_f->genLinOp(state);

	  for (int frozen_t_source_index = 0; frozen_t_source_index < frozen_t_sources.size();
	       ++frozen_t_source_index)
	  {
	    const auto frozen_t_source = frozen_t_sources.at(frozen_t_source_index);

	    // Phase the frozen colorvecs
	    auto frozen_source_phased =
	      SB::phaseColorvecs(frozen_colorvecs.at(frozen_t_source_index), frozen_t_source,
				 phasings[phasing_src_idx]);
	    auto frozen_colorvec_on_right = frozen_colorvecs.at(frozen_t_source_index).like_this();
	    frozen_colorvec_on_right.set_zero();
	    frozen_colorvecs_on_right.push_back(frozen_colorvec_on_right);

	    // Multiply the phased frozen colorvecs with D to get them on the right domain
	    LatticeFermion fcl_in = zero, aux;
	    LatticeFermion fcl_out = zero;
	    const int g5 = Ns * Ns - 1;
	    for (int i = 0; i < frozen_num_vecs; ++i)
	    {
	      frozen_source_phased.kvslice_from_size({{'n', i}}, {{'n', 1}})
		.copyTo(
		  SB::asTensorView(fcl_in).kvslice_from_size({{'t', frozen_t_source}}, {{'t', 1}}));
	      fcl_out = zero;
	      aux = Gamma(g5) * fcl_in;
	      (*fLinOp)(fcl_out, aux, PLUS);
	      aux = Gamma(g5) * fcl_out;
	      SB::asTensorView(aux)
		.kvslice_from_size({{'t', right_frozen_t_sources.at(frozen_t_source_index)}},
				   {{'t', 1}})
		.copyTo(frozen_colorvec_on_right.kvslice_from_size({{'n', i}}, {{'n', 1}}));
	    }
	  }

	  delete fLinOp;
	}

	StopWatch swatch;
	swatch.reset();
	QDPIO::cout << "Try the various factories" << std::endl;

	// Select the gauge fields on the left domain
	// WARNING: now the lattice layout is restricted to the right domain
	const auto u_right = extractTimeslices(u, right_dom_t0, right_dom_size);

	// Initialize fermion action and create the solver
	SB::ChimeraSolver PP{params.param.prop.fermact, params.param.prop.invParam, u_right};

	// Read in the source along with relevant information.
	SB::ColorvecsStorage colorvecsSto =
	  SB::openColorvecStorage(params.named_obj.right_colorvec_files);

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
	  const auto frozen_t_source = right_frozen_t_sources.at(frozen_t_source_index);
	  const auto frozen_t_source_on_right =
	    SB::normalize_coor(frozen_t_source - right_dom_t0, Lt);
	  QDPIO::cout << "frozen t_source = " << frozen_t_source << std::endl;
	  const auto first_t_source_on_right =
	    SB::normalize_coor(first_t_source - right_dom_t0, Lt);
	  SB::Tensor<Nd + 3, SB::Complex> sink_colorvec = SB::getColorvecs<SB::Complex>(
	    colorvecsSto, u_right, decay_dir, first_t_source_on_right, num_t_sources, num_vecs,
	    "cxyzXnt", SB::Coor<3>{{}}, SB::OnDefaultDevice);

	  for (int spin_source = 0; spin_source < Ns; ++spin_source)
	  {
	    // Invert the source for `spin_source` spin and retrieve `num_tslices` tslices starting from tslice `first_tslice`
	    // NOTE: s is spin source, and S is spin sink
	    SB::Tensor<Nd + 5, SB::Complex> quark_solns = SB::doInversion(
	      PP, frozen_colorvecs_on_right.at(frozen_t_source_index), frozen_t_source_on_right,
	      first_t_source_on_right, num_t_sources, {spin_source}, max_rhs, "cxyzXnSst");

	    StopWatch snarss1;
	    snarss1.reset();
	    snarss1.start();

	    for (int phasing_snk_idx : it.second)
	    {
	      // Phase the sink
	      auto colorvec_snk = SB::phaseColorvecs(sink_colorvec, first_t_source_on_right,
						     phasings[phasing_snk_idx]);

	      // Contract the distillation elements
	      // NOTE: N: is colorvec in sink, and n is colorvec in source
	      SB::Tensor<5, SB::Complex> elems("NnSst",
					       {num_vecs, frozen_num_vecs, Ns, 1, num_t_sources},
					       SB::OnHost, SB::OnMaster);
	      elems.contract(colorvec_snk, {{'n', 'N'}}, SB::NotConjugate, quark_solns, {},
			     SB::Conjugate);

	      snarss1.stop();
	      QDPIO::cout << "Time to contract for one spin source : " << snarss1.getTimeInSeconds()
			  << " secs" << std::endl;

	      snarss1.reset();
	      snarss1.start();

	      st.kvslice_from_size(
		  {{'q', spin_source},
		   {'P', frozen_t_sources.at(frozen_t_source_index)},
		   {'p', first_t_source},
		   {'H', phasing_src_idx},
		   {'h', phasing_snk_idx},
		   {'d', 1 /* right */}},
		  {{'q', 1}, {'P', 1}, {'p', num_t_sources}, {'h', 1}, {'H', 1}, {'d', 1}})
		.copyFrom(elems.rename_dims({{'S', 's'}, {'t', 'p'}}));
	    }

	    snarss1.stop();
	    QDPIO::cout << "Time to store the props : " << snarss1.getTimeInSeconds() << " secs"
			<< std::endl;
	  }
	}

	// Close colorvecs storage
	SB::closeColorvecStorage(colorvecsSto);

	swatch.stop();
	QDPIO::cout << "Propagators computed: time= " << swatch.getTimeInSeconds() << " secs"
		    << std::endl;

	// Restore layout
	Layout::destroy();
	Layout::setLattSize(nrow);
	Layout::create();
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
