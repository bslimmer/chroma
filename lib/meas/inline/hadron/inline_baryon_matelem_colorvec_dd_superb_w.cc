/*! \file
 * \brief Inline measurement of baryon operators via colorvector matrix elements for domain-decomposed approach
 *
 * Baryon operator via colorvec matrix elements for domain decomposition:
 * Construct the baryons out the color contraction of the distillation basis V(t) and contract them with
 * the propagator pieces computed with PROP_AND_MATELEM_DISTILLATION_DD_SUPERB,
 *   Ql(t1,T)[N,q; n,s] = -<V_N(t1) e_q| D00^-1 |H_n(T) e_s>          (left, sink t1)
 *   Qr(T,t0)[n,s; N,q] =  <H_n(T) e_s| D01 D11^-1 |V_N(t0) e_q>     (right, source t0)
 * so that V(t1)^dag D^-1 V(t0) ~ sum_T sum_{n,s} Ql(t1,T) Qr(T,t0), T running over the two frozen
 * time-slices (left_dom_t0 and left_dom_t0 + left_dom_size - 1).
 *
 * Every quark leg passes independently through either frozen time-slice: the frozen index of each
 * leg is o = b * frozen_num_vecs + n, where b = 0, 1 is the position of T in that list.
 *
 * With Phi(t)_{i',j',k'} = color-contract(deriv_0 V(t), deriv_1 V(t), deriv_2 V(t)), unconjugated:
 * a) left baryons (f = 0, t = sink t1):
 *    Phi(t1)_{i',j',k'} * Ql(t1)[i',U; i,u] * Ql(t1)[j',V; j,v] * Ql(t1)[k',W; k,w]
 * b) right baryons (f = 1, t = source t0):
 *    Phi(t0)_{i',j',k'} * conj(Qr(t0)[i,u; i',U]) * conj(Qr(t0)[j,v; j',V]) * conj(Qr(t0)[k,w; k',W])
 *    i.e. the same form as the left baryons, with legs <V| g5 D11^-1 D10 g5 |H>. As for regular
 *    elementals, the contraction program conjugates the source baryon, which gives the creation
 *    operator conj(Phi) Qr Qr Qr.
 * Spins: lowercase u,v,w are the frozen spins (contracted between left and right baryons);
 * uppercase U,V,W are the sink/source spins (contracted with the operator).
 */

#include "meas/inline/hadron/inline_baryon_matelem_colorvec_dd_superb_w.h"
#include "handle.h"
#include "meas/glue/mesplq.h"
#include "meas/inline/abs_inline_measurement_factory.h"
#include "meas/inline/make_xml_file.h"
#include "meas/smear/disp_colvec_map.h"
#include "meas/smear/link_smearing_aggregate.h"
#include "meas/smear/link_smearing_factory.h"
#include "util/ferm/superb_contractions.h"
#include "util/ferm/superb_options.h"
#include "util/info/proginfo.h"

#include "meas/inline/io/named_objmap.h"

#include <fstream>
#include <set>

#define COLORVEC_MATELEM_TYPE_ZERO 0
#define COLORVEC_MATELEM_TYPE_ONE 1
#define COLORVEC_MATELEM_TYPE_MONE -1
#define COLORVEC_MATELEM_TYPE_GENERIC 10

#ifdef BUILD_SB
namespace Chroma
{
  /*!
   * \ingroup hadron
   *
   * @{
   */
  namespace InlineBaryonMatElemColorVecDDSuperbEnv
  {
    using PropDDStorage =
      std::tuple<SB::StorageTensor<9, SB::ComplexD>, std::vector<std::array<int, 3>>>;

    inline PropDDStorage open_prop_storage(const std::string& filename, int domain_left_t0,
					   int domain_left_size, const std::string& mass_label)
    {
      // NOTE: PROP_AND_MATELEM_DISTILLATION_DD_SUPERB stores the order in `DBMetaData/tensorOrder`.
      // Reading it with `StorageTensor(filename, true, tag)` goes through QDP's XMLReader, which
      // parses on the primary process only and broadcasts; a failure there leaves the processes
      // out of step (hang or MPI collective mismatch). So open without reading the order and get
      // it from the metadata parsed with SB::getOptionsFromXML, which every process does locally.
      // auto st = SB::StorageTensor<9, SB::ComplexD>(filename);
      auto st = SB::StorageTensor<9, SB::ComplexD>(filename, false /* don't read the order */);
      // Read options
      std::shared_ptr<SB::Options> ops = SB::getOptionsFromXML(st.metadata);
      st.order = SB::getOption<std::string>(*ops, "DBMetaData/tensorOrder");
      SB::detail::check_order<9>(st.order);

      // Check the file type
      if (SB::getOption<std::string>(*ops, "DBMetaData/id") != std::string("propElemDDOp"))
      {
	throw std::runtime_error("unsupported prop type in file: " + filename);
      }

      // Check the domain dimensions
      if (SB::getOption<int>(*ops, "DBMetaData/domain_left_t0") != domain_left_t0 ||
	  SB::getOption<int>(*ops, "DBMetaData/domain_left_size") != domain_left_size)
      {
	throw std::runtime_error("incompatible left domain in file: " + filename);
      }

      // Check the lattice size
      const std::vector<int> layout{Layout::lattSize()[0], Layout::lattSize()[1],
				    Layout::lattSize()[2], Layout::lattSize()[3]};
      if (SB::getOption<std::vector<int>>(*ops, "DBMetaData/lattSize") != layout)
      {
	throw std::runtime_error("incompatible lattice size in file: " + filename);
      }

      // Check the mass label
      if (SB::getOption<std::string>(*ops, "DBMetaData/mass_label") != mass_label)
      {
	throw std::runtime_error("incompatible mass label in file: " + filename);
      }

      // Check the sign convention of the left piece (see PROP_AND_MATELEM_DISTILLATION_DD_SUPERB)
      if (SB::getOption<int>(*ops, "DBMetaData/left_piece_sign", 1) != -1)
      {
	throw std::runtime_error(
	  "the left piece in " + filename +
	  " was stored without the minus sign (file written by an older version); regenerate it");
      }

      // Read phasing
      std::vector<std::array<int, 3>> phasings =
	SB::getOption<std::vector<std::array<int, 3>>>(*ops, "DBMetaData/phasings");

      return {st, phasings};
    }

    SB::Tensor<4, SB::ComplexD> read_prop(const PropDDStorage& db,
					  const std::array<int, 3>& frozen_phasing, int frozen_t,
					  int frozen_num_vecs, const std::array<int, 3>& phasing,
					  int t, int num_vecs, int left_or_right)
    {
      const auto& st = std::get<0>(db);
      const auto& phasings = std::get<1>(db);

      if (frozen_num_vecs > st.kvdim().at('n'))
	throw std::runtime_error("prop not found: too many frozen vectors");
      if (num_vecs > st.kvdim().at('N'))
	throw std::runtime_error("prop not found: too many vectors");
      if (left_or_right != 0 && left_or_right != 1)
	throw std::runtime_error("read_prop: left_or_right should be 0 (left) or 1 (right)");
      const int frozen_phasing_index =
	std::find(phasings.begin(), phasings.end(), frozen_phasing) - phasings.begin();
      if (frozen_phasing_index >= phasings.size())
	throw std::runtime_error("prop not found: phasing not found for the frozen leg");
      const int phasing_index =
	std::find(phasings.begin(), phasings.end(), phasing) - phasings.begin();
      if (phasing_index >= phasings.size())
	throw std::runtime_error("prop not found: phasing not found for the dynamical leg");

      // NOTE: `r` uses the file's label `q` for the sink spin; it is renamed to `S` on return.
      // (StorageTensor::rename_dims does not compile, so the rename is done on `r`.)
      SB::Tensor<4, SB::ComplexD> r("Nnqs", {num_vecs, frozen_num_vecs, Ns, Ns}, SB::OnHost,
				    SB::OnMaster);
      if (num_vecs == 0 || frozen_num_vecs == 0)
	return r.rename_dims({{'q', 'S'}});

      // Fill with NaN to detect missing data. NOTE: `Tensor::set(coor, v)` and `get(coor)` are
      // not allowed on OnMaster tensors (they throw), so fill the whole tensor and check the
      // first element on a replicated copy, so that every process takes the same decision.
      const auto nan = SB::detail::NaN<std::complex<double>>::get();
      r.set(nan);
      // File order is `sqnNpPhHd` (see PROP_AND_MATELEM_DISTILLATION_DD_SUPERB):
      //   s/q: frozen/sink spin, n/N: frozen/sink vectors, p/P: frozen/sink time,
      //   h/H: frozen/sink phasing, d: left (0) or right (1) piece.
      // Every stored dimension of size > 1 must exist in `r` with at least the same size, so
      // slice `d`, `n` and `N`.
      st.kvslice_from_size({{'p', frozen_t},
			    {'h', frozen_phasing_index},
			    {'P', t},
			    {'H', phasing_index},
			    {'d', left_or_right},
			    {'n', 0},
			    {'N', 0}},
			   {{'p', 1},
			    {'P', 1},
			    {'h', 1},
			    {'H', 1},
			    {'d', 1},
			    {'n', frozen_num_vecs},
			    {'N', num_vecs}})
	.copyTo(r);
      if (!SB::detail::IsFinite<std::complex<double>>::get(
	    r.make_sure(SB::none, SB::none, SB::OnEveryoneReplicated).get(SB::Coor<4>{{}})))
	throw std::runtime_error("prop not found: either of the time-slices is not present");
      return r.rename_dims({{'q', 'S'}});
    }

    // Reader for input parameters
    void read(XMLReader& xml, const std::string& path,
	      InlineBaryonMatElemColorVecDDSuperbEnv::Params::Param_t::Displacement_t& param)
    {
      XMLReader paramtop(xml, path);

      read(paramtop, "left", param.left);
      read(paramtop, "middle", param.middle);
      read(paramtop, "right", param.right);
    }

    // Writer for input parameters
    void write(XMLWriter& xml, const std::string& path,
	       const InlineBaryonMatElemColorVecDDSuperbEnv::Params::Param_t::Displacement_t& param)
    {
      push(xml, path);

      write(xml, "left", param.left);
      write(xml, "middle", param.middle);
      write(xml, "right", param.right);

      pop(xml);
    }

    //! Phase-mom combo input
    void read(XMLReader& xml, const std::string& path,
	      phase_moms_combo_t& input)
    {
      XMLReader inputtop(xml, path);

      read(inputtop, "phase", input.phase);
      read(inputtop, "mom_list", input.mom_list);
    }

    //! Phase-mom combo output
    void write(XMLWriter& xml, const std::string& path,
	       const phase_moms_combo_t& input)
    {
      push(xml, path);

      write(xml, "phase", input.phase);
      write(xml, "mom_list", input.mom_list);

      pop(xml);
    }


    // Reader for input parameters
    void read(XMLReader& xml, const std::string& path,
	      InlineBaryonMatElemColorVecDDSuperbEnv::Params::Param_t& param)
    {
      XMLReader paramtop(xml, path);

      param.use_derivP = true;
      if (paramtop.count("use_derivP") > 0)
      {
	read(paramtop, "use_derivP", param.use_derivP);
      }

      param.mom2_min = 0;
      if (paramtop.count("mom2_min") > 0)
      {
	read(paramtop, "mom2_min", param.mom2_min);
      }

      param.mom2_max = 0;
      if (paramtop.count("mom2_max") > 0)
      {
	read(paramtop, "mom2_max", param.mom2_max);
      }

      if (paramtop.count("mom_list") > 0)
      {
	read(paramtop, "mom_list", param.mom_list);
      }

      read(paramtop, "displacement_list", param.displacement_list);
      read(paramtop, "num_vecs", param.num_vecs);
      read(paramtop, "frozen_num_vecs", param.frozen_num_vecs);
      read(paramtop, "decay_dir", param.decay_dir);

      if (paramtop.count("phases") == 1)
      {
	read(paramtop, "phases", param.phases);
	for (const auto& phase : param.phases)
	{
	  if (phase.size() != Nd - 1)
	  {
	    throw std::runtime_error(std::string("each element of `phases' should have ") +
				     std::to_string(Nd - 1) + " components");
	  }
	}
      }
      else if (paramtop.count("phase") == 1)
      {
	read(paramtop, "phase", param.phase);
	if (param.phase.size() != Nd - 1)
	{
	  throw std::runtime_error(std::string("phase should have ") + std::to_string(Nd - 1) +
				   " components");
	}
      }
      else if (paramtop.count("combos") == 0)
      {
	param.phase.resize(Nd - 1);
	for (int i = 0; i < Nd - 1; ++i)
	  param.phase[i] = 0;
      }

      if (paramtop.count("frozen_phases") == 1)
      {
	read(paramtop, "frozen_phases", param.frozen_phases);
	for (const auto& phase : param.frozen_phases)
	{
	  if (phase.size() != Nd - 1)
	  {
	    throw std::runtime_error(std::string("each element of `frozen_phases' should have ") +
				     std::to_string(Nd - 1) + " components");
	  }
	}
      }
      else
      {
	param.frozen_phases = std::vector<std::vector<int>>{std::vector<int>(Nd - 1)};
      }

      if (paramtop.count("combos") == 1)
      {
	read(paramtop, "combos", param.alt_phase_moms_combos);
      }

      read(paramtop, "first_t_source", param.first_t_source);
      read(paramtop, "num_t_sources", param.num_t_sources);
      read(paramtop, "first_t_sink", param.first_t_sink);
      read(paramtop, "num_t_sinks", param.num_t_sinks);
      read(paramtop, "mass_label", param.mass_label);
      read(paramtop, "left_dom_t0", param.left_dom_t0);
      read(paramtop, "left_dom_size", param.left_dom_size);

      param.max_tslices_in_contraction = 0;
      if (paramtop.count("max_tslices_in_contraction") == 1)
      {
	read(paramtop, "max_tslices_in_contraction", param.max_tslices_in_contraction);
      }

      param.max_moms_in_contraction = 0;
      if (paramtop.count("max_moms_in_contraction") == 1)
      {
	read(paramtop, "max_moms_in_contraction", param.max_moms_in_contraction);
      }

      param.max_vecs = 0;
      if (paramtop.count("max_vecs") == 1)
      {
	read(paramtop, "max_vecs", param.max_vecs);
      }

      param.use_superb_format = true;
      if( paramtop.count("use_superb_format") == 1 ) {
        read(paramtop, "use_superb_format", param.use_superb_format);
      }

      param.output_file_is_local = false;
      if( paramtop.count("output_file_is_local") == 1 ) {
        read(paramtop, "output_file_is_local", param.output_file_is_local);
      }

      param.link_smearing = readXMLGroup(paramtop, "LinkSmearing", "LinkSmearingType");
    }

    // Writer for input parameters
    void write(XMLWriter& xml, const std::string& path,
	       const InlineBaryonMatElemColorVecDDSuperbEnv::Params::Param_t& param)
    {
      push(xml, path);

      write(xml, "mom2_min", param.mom2_min);
      write(xml, "mom2_max", param.mom2_max);
      write(xml, "mom_list", param.mom_list);
      write(xml, "use_derivP", param.use_derivP);
      write(xml, "displacement_list", param.displacement_list);
      write(xml, "num_vecs", param.num_vecs);
      write(xml, "decay_dir", param.decay_dir);
      write(xml, "phase", param.phase);
      write(xml, "phases", param.phases);
      write(xml, "frozen_phases", param.frozen_phases);
      write(xml, "combos", param.alt_phase_moms_combos);
      write(xml, "first_t_source", param.first_t_source);
      write(xml, "num_t_sources", param.num_t_sources);
      write(xml, "first_t_sink", param.first_t_sink);
      write(xml, "num_t_sinks", param.num_t_sinks);
      write(xml, "mass_label", param.mass_label);
      write(xml, "left_dom_t0", param.left_dom_t0);
      write(xml, "left_dom_size", param.left_dom_size);
      write(xml, "max_tslices_in_contraction", param.max_tslices_in_contraction);
      write(xml, "max_moms_in_contraction", param.max_moms_in_contraction);
      write(xml, "max_vecs", param.max_vecs);
      write(xml, "use_superb_format", param.use_superb_format);
      write(xml, "output_file_is_local", param.output_file_is_local);
      xml << param.link_smearing.xml;

      pop(xml);
    }

    //! Read named objects
    void read(XMLReader& xml, const std::string& path,
	      InlineBaryonMatElemColorVecDDSuperbEnv::Params::NamedObject_t& input)
    {
      XMLReader inputtop(xml, path);

      read(inputtop, "gauge_id", input.gauge_id);
      read(inputtop, "colorvec_files", input.colorvec_files);
      read(inputtop, "prop_file", input.prop_file);
      read(inputtop, "baryon_op_file", input.baryon_op_file);
    }

    //! Write named objects
    void write(XMLWriter& xml, const std::string& path,
	       const InlineBaryonMatElemColorVecDDSuperbEnv::Params::NamedObject_t& input)
    {
      push(xml, path);

      write(xml, "gauge_id", input.gauge_id);
      write(xml, "colorvec_files", input.colorvec_files);
      write(xml, "prop_file", input.prop_file);
      write(xml, "baryon_op_file", input.baryon_op_file);

      pop(xml);
    }

    // Writer for input parameters
    void write(XMLWriter& xml, const std::string& path,
	       const InlineBaryonMatElemColorVecDDSuperbEnv::Params& param)
    {
      param.writeXML(xml, path);
    }
  }

  namespace InlineBaryonMatElemColorVecDDSuperbEnv
  {
    // Anonymous namespace for registration
    namespace
    {
      AbsInlineMeasurement* createMeasurement(XMLReader& xml_in, const std::string& path)
      {
	return new InlineMeas(Params(xml_in, path));
      }

      //! Local registration flag
      bool registered = false;
    }

    const std::string name = "BARYON_MATELEM_COLORVEC_DD_SUPERB";

    //! Register all the factories
    bool registerAll()
    {
      bool success = true;
      if (!registered)
      {
	success &= LinkSmearingEnv::registerAll();
	success &= TheInlineMeasurementFactory::Instance().registerObject(name, createMeasurement);
	registered = true;
      }
      return success;
    }

    //! Anonymous namespace
    /*! Diagnostic stuff */
    namespace
    {
      StandardOutputStream& operator<<(StandardOutputStream& os, const multi1d<int>& d)
      {
	if (d.size() > 0)
	{
	  os << d[0];

	  for (int i = 1; i < d.size(); ++i)
	    os << " " << d[i];
	}

	return os;
      }

      StandardOutputStream& operator<<(StandardOutputStream& os,
				       const Params::Param_t::Displacement_t& d)
      {
	os << "left= " << d.left << " middle= " << d.middle << " right= " << d.right;

	return os;
      }
    }

    //----------------------------------------------------------------------------
    // Param stuff
    Params::Params()
    {
      frequency = 0;
      param.mom2_min = 0;
      param.mom2_max = 0;
    }

    Params::Params(XMLReader& xml_in, const std::string& path)
    {
      try
      {
	XMLReader paramtop(xml_in, path);

	if (paramtop.count("Frequency") == 1)
	  read(paramtop, "Frequency", frequency);
	else
	  frequency = 1;

	// Read program parameters
	read(paramtop, "Param", param);

	// Read in the output propagator/source configuration info
	read(paramtop, "NamedObject", named_obj);

	// Possible alternate XML file pattern
	if (paramtop.count("xml_file") != 0)
	{
	  read(paramtop, "xml_file", xml_file);
	}
      } catch (const std::string& e)
      {
	QDPIO::cerr << __func__ << ": Caught Exception reading XML: " << e << std::endl;
	QDP_abort(1);
      }
    }

    void Params::writeXML(XMLWriter& xml_out, const std::string& path) const
    {
      push(xml_out, path);

      // Parameters for source construction
      write(xml_out, "Param", param);

      // Write out the output propagator/source configuration info
      write(xml_out, "NamedObject", named_obj);

      pop(xml_out);
    }

    //----------------------------------------------------------------------------
    //! Normalize just one displacement array and return std::vector
    std::vector<int> normDisp(const multi1d<int>& orig)
    {
      std::vector<int> r; // path to return

      // NO: a no-displacement is recorded as a zero-length array
      // Convert a length one array with no displacement into a no-displacement array
      if (orig.size() == 1 && orig[0] == 0)
	return r;

      r.resize(orig.size());
      for (int i = 0; i < orig.size(); ++i)
	r[i] = orig[i];

      return r;
    }

    //----------------------------------------------------------------------------
    //! Make sure displacements are something sensible and return std structures
    std::vector<std::array<std::vector<int>, 3>>
    normalizeDisplacements(const multi1d<Params::Param_t::Displacement_t>& displacement_list)
    {
      std::vector<std::array<std::vector<int>, 3>> r(displacement_list.size());
      for (int i = 0; i < displacement_list.size(); ++i)
      {
	r[i][0] = normDisp(displacement_list[i].left);
	r[i][1] = normDisp(displacement_list[i].middle);
	r[i][2] = normDisp(displacement_list[i].right);
      }
      return r;
    }

    //-------------------------------------------------------------------------------
    // Function call
    void InlineMeas::operator()(unsigned long update_no, XMLWriter& xml_out)
    {
      // If xml file not empty, then use alternate
      if (params.xml_file != "")
      {
	std::string xml_file = makeXMLFileName(params.xml_file, update_no);

	push(xml_out, "BaryonMatElemColorSuperbVec");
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

    // Function call
    void InlineMeas::func(unsigned long update_no, XMLWriter& xml_out)
    {
      START_CODE();
      if (Nc != 3)
      { /* Code is specific to Ns=4 and Nc=3. */
	QDPIO::cerr << " code only works for Nc=3 and Ns=4\n";
	QDP_abort(111);
      }
#  if QDP_NC == 3

      StopWatch snoop;
      snoop.reset();
      snoop.start();

      // Test and grab a reference to the gauge field
      XMLBufferWriter gauge_xml;
      try
      {
	TheNamedObjMap::Instance().getData<multi1d<LatticeColorMatrix>>(params.named_obj.gauge_id);
	TheNamedObjMap::Instance().get(params.named_obj.gauge_id).getRecordXML(gauge_xml);
      } catch (std::bad_cast)
      {
	QDPIO::cerr << name << ": caught dynamic cast error" << std::endl;
	QDP_abort(1);
      } catch (const std::string& e)
      {
	QDPIO::cerr << name << ": std::map call failed: " << e << std::endl;
	QDP_abort(1);
      }

      // Cast should be valid now
      const multi1d<LatticeColorMatrix>& u =
	TheNamedObjMap::Instance().getData<multi1d<LatticeColorMatrix>>(params.named_obj.gauge_id);

      //
      // Read in the source along with relevant information.
      //

      SB::ColorvecsStorage colorvecsSto = SB::openColorvecStorage(params.named_obj.colorvec_files);

      push(xml_out, "BaryonMatElemColorVecSuperb");
      write(xml_out, "update_no", update_no);

      QDPIO::cout << name << ": Baryon color-std::vector matrix element" << std::endl;

      proginfo(xml_out); // Print out basic program info

      // Write out the input
      params.writeXML(xml_out, "Input");

      // Write out the config info
      write(xml_out, "Config_info", gauge_xml);

      push(xml_out, "Output_version");
      write(xml_out, "out_version", 1);
      pop(xml_out);

      //First calculate some gauge invariant observables just for info.
      //This is really cheap.
      MesPlq(xml_out, "Observables", u);

      //
      // If a list of momenta has been specified only need phases corresponding to these
      //
      SB::CoorMoms mom_list;
      if (params.param.mom_list.size() == 0)
      {
	mom_list = SB::getMomenta(params.param.mom2_min, params.param.mom2_max);
      }
      else if (params.param.mom_list.size() > 0)
      {
	mom_list = SB::getMomenta(params.param.mom_list);
      }

      // Check the time-slice sinks and sources
      const int Lt = Layout::lattSize()[params.param.decay_dir];
      const int left_dom_t0 = params.param.left_dom_t0;
      const int left_dom_size = params.param.left_dom_size;
      const int first_t_source = params.param.first_t_source;
      const int num_t_sources = params.param.num_t_sources;
      const int first_t_sink = params.param.first_t_sink;
      const int num_t_sinks = params.param.num_t_sinks;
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

      const std::vector<int> frozen_t_sources{
	left_dom_t0, SB::normalize_coor(left_dom_t0 + left_dom_size - 1, Lt)};

      //
      // Smear the gauge field if needed
      //
      multi1d<LatticeColorMatrix> u_smr = u;
      try
      {
	std::istringstream xml_l(params.param.link_smearing.xml);
	XMLReader linktop(xml_l);
	QDPIO::cout << "Link smearing type = " << params.param.link_smearing.id << std::endl;

	Handle<LinkSmearing> linkSmearing(TheLinkSmearingFactory::Instance().createObject(
	  params.param.link_smearing.id, linktop, params.param.link_smearing.path));

	(*linkSmearing)(u_smr);
      } catch (const std::string& e)
      {
	QDPIO::cerr << name << ": Caught Exception link smearing: " << e << std::endl;
	QDP_abort(1);
      }

      MesPlq(xml_out, "Smeared_Observables", u_smr);

      //
      // Parse the phase
      //
      std::vector<SB::Coor<Nd - 1>> phasings;
      if (params.param.phase.size() > 0)
      {
	phasings.push_back(SB::toCoor(params.param.phase));
      }
      else if (params.param.phases.size() > 0)
      {
	std::set<SB::Coor<Nd - 1>> phasings_set;
	for (const auto& phase : params.param.phases)
	  phasings_set.insert(SB::toCoor(phase));
	phasings = std::vector<SB::Coor<Nd - 1>>(phasings_set.begin(), phasings_set.end());
      }
      else if (params.param.alt_phase_moms_combos.size() == 0)
      {
	phasings.push_back(SB::Coor<Nd - 1>{{}});
      }

      std::set<SB::Coor<Nd - 1>> frozen_phasings;
      for (const auto& phase : params.param.frozen_phases)
      {
	const auto p = SB::toCoor(phase);
	frozen_phasings.insert(p);
	if (std::find(phasings.begin(), phasings.end(), p) == phasings.end())
	  phasings.push_back(p);
      }

      // Create the phase-momenta combos
      std::map<std::array<SB::Coor<Nd - 1>, 2>,
	       std::set<SB::Coor<Nd - 1>>>
	phase_moms_combos; ///< map from phase to moms
      if (phasings.size() > 0 && mom_list.size() > 0)
      {
	for (const auto& frozen_phase : frozen_phasings)
	  for (const auto& phase : phasings)
	    phase_moms_combos[{frozen_phase, phase}].insert(mom_list.begin(), mom_list.end());
      }
      for (const auto& it : params.param.alt_phase_moms_combos)
      {
	const auto& moms = SB::getMomenta(it.mom_list);
	for (const auto& frozen_phase : frozen_phasings)
	  phase_moms_combos[{frozen_phase, SB::toCoor(it.phase)}].insert(moms.begin(), moms.end());
      }

      // Create a list of unique phases and momenta (used by superb format storage)
      std::vector<SB::Coor<Nd - 1>> unique_phases;
      std::vector<SB::Coor<Nd - 1>> unique_moms;
      {
	std::set<SB::Coor<Nd - 1>> unique_moms_s;
	std::set<SB::Coor<Nd - 1>> unique_phases_s;
	for (const auto& it : phase_moms_combos)
	{
	  unique_phases_s.insert(it.first.at(0));
	  unique_phases_s.insert(it.first.at(1));
	  unique_moms_s.insert(it.second.begin(), it.second.end());
	}
	unique_moms = std::vector<SB::Coor<Nd - 1>>(unique_moms_s.begin(), unique_moms_s.end());
	unique_phases =
	  std::vector<SB::Coor<Nd - 1>>(unique_phases_s.begin(), unique_phases_s.end());
      }

      // Make sure displacements are something sensible and transform to std objects
      std::vector<std::array<std::vector<int>, 3>> displacement_list =
	normalizeDisplacements(params.param.displacement_list);

      /// DB storage
      /// Superb storage; dimension labels ijkuUvVwWftdmhH:
      /// i,j,k: frozen indices o = b * frozen_num_vecs + n of the quark legs, with b = 0, 1 the
      ///        frozen time-slice (left_dom_t0, left_dom_t0 + left_dom_size - 1), see metadata
      ///        `frozen_tslices`, and n the frozen eigenvector
      /// u,v,w/U,V,W: frozen/sink-or-source spins
      /// f: left (0, sink) or right (1, source) baryon
      /// t: sink (f = 0) or source (f = 1) time slice
      /// d: concatenation of the left, middle and right displacements
      /// m: momentum
      /// h/H: sink-or-source/frozen phasing

      SB::StorageTensor<15, SB::ComplexD> st;
      {
	const char* order = "ijkuUvVwWftdmhH";
	XMLBufferWriter metadata_xml;
	push(metadata_xml, "DBMetaData");
	write(metadata_xml, "id", std::string("baryonElemOpDDSuperb"));
	write(metadata_xml, "lattSize", QDP::Layout::lattSize());
	write(metadata_xml, "domain_left_t0", params.param.left_dom_t0);
	write(metadata_xml, "domain_left_size", params.param.left_dom_size);
	write(metadata_xml, "decay_dir", params.param.decay_dir);
	proginfo(metadata_xml); // Print out basic program info
	write(metadata_xml, "Config_info", gauge_xml);
	write(metadata_xml, "Params", params.param);
	write(metadata_xml, "tensorOrder", order);
	{
	  multi1d<int> frozen_tslices(2);
	  frozen_tslices[0] = frozen_t_sources[0];
	  frozen_tslices[1] = frozen_t_sources[1];
	  write(metadata_xml, "frozen_tslices", frozen_tslices);
	}
	write(metadata_xml, "frozen_num_vecs", params.param.frozen_num_vecs);
	write(metadata_xml, "left_piece_sign", -1);
	std::vector<std::vector<multi1d<int>>>  disps;
	for (const auto& disp : displacement_list)
	{
	  disps.push_back(std::vector<multi1d<int>>{SB::tomulti1d(disp[0]), SB::tomulti1d(disp[1]),
						    SB::tomulti1d(disp[2])});
	}
	write(metadata_xml, "displacements_left_middle_right", disps);
	std::vector<multi1d<int>>  moms;
	for (const auto& mom : unique_moms)
	  moms.push_back(SB::tomulti1d(mom));
	write(metadata_xml, "moms", moms);
	std::vector<multi1d<int>> phasings;
	for (const auto& it : unique_phases)
	  phasings.push_back(SB::tomulti1d(it));
	write(metadata_xml, "phasings", phasings);
	pop(metadata_xml);

	// NOTE: metadata_xml only has a valid value on Master node; so do a broadcast
	std::string metadata = SB::broadcast(metadata_xml.str());

	// NOTE: decide on the master process whether the file exists and broadcast the decision.
	//       The original try-to-open/else-create pattern is a race with superbblas' file layer
	//       (rank 0 opens before a barrier, the rest after it): with no file, rank 0 fails before
	//       the barrier and creates the file while the others then open that new file, so rank 0
	//       ends one barrier ahead of the rest and a later collective mismatches (Frontier jobs
	//       6123131, 6123371, 6123667, 6124027).
	int baryon_file_exists = 0;
	if (Layout::nodeNumber() == 0)
	  baryon_file_exists = std::ifstream(params.named_obj.baryon_op_file).good() ? 1 : 0;
	baryon_file_exists = SB::broadcast(baryon_file_exists);

	// try
	if (baryon_file_exists)
	{
	  // Try to read the file
	  // NOTE: read the order on every process, see `open_prop_storage`
	  // st = SB::StorageTensor<16, SB::ComplexD>(params.named_obj.baryon_op_file, true,
	  //					   "tensorOrder");
	  // NOTE: a file from an older version (order ijkuUvVwWftdmhTH, 16 dims) is rejected here
	  st = SB::StorageTensor<15, SB::ComplexD>(params.named_obj.baryon_op_file,
						   false /* don't read the order */);
	  st.order = SB::getOption<std::string>(*SB::getOptionsFromXML(st.metadata),
						"DBMetaData/tensorOrder");
	  SB::detail::check_order<15>(st.order);
	  // } catch (const std::exception& e)
	} else
	{
	  // Otherwise, create a new file
	  st = SB::StorageTensor<15, SB::ComplexD>(
	    params.named_obj.baryon_op_file, metadata, order,
	    SB::kvcoors<15>(order, {{'i', 2 * params.param.frozen_num_vecs},
				    {'j', 2 * params.param.frozen_num_vecs},
				    {'k', 2 * params.param.frozen_num_vecs},
				    {'u', Ns},
				    {'v', Ns},
				    {'w', Ns},
				    {'U', Ns},
				    {'V', Ns},
				    {'W', Ns},
				    {'t', Lt},
				    {'d', displacement_list.size()},
				    {'m', moms.size()},
				    {'h', phasings.size()},
				    {'H', phasings.size()},
				    {'f', 2}}),
	    SB::Sparse, SB::checksum_type::BlockChecksum,
	    params.param.output_file_is_local ? SB::LocalFSFile : SB::SharedFSFile);
	  // NOTE: preallocation disabled. It is only a hint (the sparse storage grows as blocks are
	  //       written), PROP_AND_MATELEM_DISTILLATION_DD_SUPERB does not preallocate, and the
	  //       collective MPI_File_preallocate is the last MPI operation before the MPI collective
	  //       mismatch seen on Frontier (jobs 6123131, 6123371, 6123667).
	  // int num_moms = 0;
	  // for (const auto& it : phase_moms_combos)
	  //   num_moms += it.second.size();
	  // st.preallocate(params.param.frozen_num_vecs * params.param.frozen_num_vecs *
	  //		 params.param.frozen_num_vecs * displacement_list.size() * num_moms *
	  //		 (params.param.num_t_sources + params.param.num_t_sinks) *
	  //		 sizeof(SB::ComplexD) /
	  //		 (params.param.output_file_is_local ? Layout::numNodes() : 1));
	}
      }

      //
      // Baryon operators
      //
      // The creation and annihilation operators are the same without the
      // spin matrices.
      //
      QDPIO::cout << "Building baryon operators" << std::endl;

      push(xml_out, "ElementalOps");

      // Build the operator
      StopWatch swiss;
      swiss.reset();
      swiss.start();

      // Open the file with the propagators
      // NOTE: moved inside the try block below, so that an error opening the file is reported
      //       ("caught error") instead of unwinding with the output storage open
      // const auto prop_db = open_prop_storage(params.named_obj.prop_file, params.param.left_dom_t0,
      //					     params.param.left_dom_size, params.param.mass_label);

      double time_storing = 0; // total time in writing elementals

      // NOTE: st needs MPI synchronization when closing, so capture exception and abort in that case
      //       to avoid hangs
      try
      {
	const auto prop_db = open_prop_storage(params.named_obj.prop_file, params.param.left_dom_t0,
					       params.param.left_dom_size, params.param.mass_label);

	const int F = params.param.frozen_num_vecs;

	// side 0: left baryons on the sink time-slices; side 1: right baryons on the source ones
	for (int side = 0; side < 2; ++side)
	{
	  const int first_t = (side == 0 ? first_t_sink : first_t_source);
	  const int num_t = (side == 0 ? num_t_sinks : num_t_sources);
	  if (num_t <= 0)
	    continue;
	  QDPIO::cout << name << ": computing " << (side == 0 ? "left" : "right")
		      << " baryons" << std::endl;

	  const int max_tslices_in_contraction = params.param.max_tslices_in_contraction == 0
						   ? num_t
						   : params.param.max_tslices_in_contraction;

	  // Iterate over time-slices
	  for (int tfrom0 = 0, this_tsize = std::min(num_t, max_tslices_in_contraction);
	       tfrom0 < num_t; tfrom0 += this_tsize,
		   this_tsize = std::min(max_tslices_in_contraction, num_t - tfrom0))
	  {
	    int this_tfrom = SB::normalize_coor(first_t + tfrom0, Lt);

	    // Get num_vecs colorvecs on the time-slices
	    SB::Tensor<Nd + 3, SB::Complex> colorvec =
	      SB::getColorvecs<SB::Complex>(colorvecsSto, u, params.param.decay_dir, this_tfrom,
					    this_tsize, params.param.num_vecs, "cxyzXnt");

	    for (const auto& combos : phase_moms_combos)
	    {
	      const auto& frozen_phase_and_phase = combos.first;
	      const auto& moms_set = combos.second;

	      const auto frozen_phase = frozen_phase_and_phase[0];
	      const auto phase = frozen_phase_and_phase[1];

	      const int frozen_phase_index =
		std::find(unique_phases.begin(), unique_phases.end(), frozen_phase) -
		unique_phases.begin();
	      const int phase_index =
		std::find(unique_phases.begin(), unique_phases.end(), phase) - unique_phases.begin();
	      SB::Tensor<Nd + 3, SB::Complex> source_colorvec =
		SB::phaseColorvecs(colorvec, this_tfrom, phase);
	      // Call for storing the baryons
	      const auto& moms = SB::CoorMoms(moms_set.begin(), moms_set.end());
	      SB::ColorContractionFn<SB::Complex> call(
		[&](SB::Tensor<5, SB::Complex> tensor, int disp, int first_tslice, int first_mom) {
		  StopWatch tstoring;
		  tstoring.reset();
		  tstoring.start();

		  for (int m = 0, numm = tensor.kvdim()['m']; m < numm; ++m)
		  {
		    int mom_idx =
		      std::find(unique_moms.begin(), unique_moms.end(), moms.at(first_mom + m)) -
		      unique_moms.begin();
		    if (mom_idx == unique_moms.size())
		      throw std::runtime_error("this shouldn't happen");
		    for (int t = 0, numt = tensor.kvdim()['t']; t < numt; ++t)
		    {
		      const auto t0 = SB::normalize_coor(first_tslice + t, Lt);

		      // Read the perambulator legs through both frozen time-slices and concatenate
		      // them on the frozen index, o = b * F + n. Left legs: Ql[N,S; n,s]; right
		      // legs: conj(Qr[n,s; N,S]), stored by read_prop with the same labels.
		      SB::Tensor<4, SB::ComplexD> prop2(
			"NnSs", {params.param.num_vecs, 2 * F, Ns, Ns}, SB::OnHost, SB::OnMaster);
		      for (int bi = 0; bi < 2; ++bi)
		      {
			auto pb = read_prop(prop_db, frozen_phase, frozen_t_sources[bi], F, phase, t0,
					    params.param.num_vecs, side);
			(side == 0 ? pb : pb.conj())
			  .copyTo(prop2.kvslice_from_size({{'n', bi * F}}, {{'n', F}}));
		      }
		      const auto prop_t =
			prop2.rename_dims({{'N', 'v'}, {'n', 'w'}, {'s', 's'}, {'S', 'S'}});

		      // Contract the baryon with the first two legs
		      auto baryon_t =
			tensor.kvslice_from_size({{'t', t}, {'m', m}}, {{'t', 1}, {'m', 1}});
		      const auto bar_q = SB::contract<5 + 2>(
			baryon_t.rename_dims({{'i', '$'}}),
			prop_t.rename_dims({{'v', '$'}, {'w', 'i'}, {'s', 'u'}, {'S', 'U'}}), "$");
		      const auto bar_qq = SB::contract<5 + 4>(
			bar_q.rename_dims({{'j', '$'}}),
			prop_t.rename_dims({{'v', '$'}, {'w', 'j'}, {'s', 'v'}, {'S', 'V'}}), "$");

		      // Third leg and storage, one sink/source spin W at a time to bound the memory:
		      // a full block is (2F)^3 Ns^6 complex numbers and sits on one process
		      for (int W = 0; W < Ns; ++W)
		      {
			const auto bar_qqq = SB::contract<5 + 6>(
			  bar_qq.rename_dims({{'k', '$'}}),
			  prop_t.kvslice_from_size({{'S', W}}, {{'S', 1}})
			    .rename_dims({{'v', '$'}, {'w', 'k'}, {'s', 'w'}, {'S', 'W'}}),
			  "$");

			// Sum the baryon with previous baryons stored
			auto st_t = st.kvslice_from_size({{'t', t0},
							  {'d', disp},
							  {'m', mom_idx},
							  {'h', phase_index},
							  {'H', frozen_phase_index},
							  {'f', side},
							  {'W', W}},
							 {{'t', 1},
							  {'d', 1},
							  {'m', 1},
							  {'h', 1},
							  {'H', 1},
							  {'f', 1},
							  {'W', 1}});
			auto b = bar_qqq.like_this();
			b.set_zero();
			st_t.copyTo(b);
			bar_qqq.addTo(b);
			st_t.copyFrom(b);
		      }
		    }
		  }

		  tstoring.stop();
		  time_storing += tstoring.getTimeInSeconds();
		});

	      // Do the color-contraction
	      SB::doMomDisp_colorContractions(
		u_smr, source_colorvec, moms, this_tfrom, displacement_list,
		params.param.use_derivP, call, 0 /* it means to do all */,
		params.param.max_moms_in_contraction, params.param.max_vecs, SB::none,
		SB::OnDefaultDevice, SB::none);
	    }
	  }
	}
      } catch (const std::exception& e)
      {
	std::cerr << "caught error: " << e.what() << std::endl;
	QDP_abort(1);
      }

      // Close colorvecs storage
      SB::closeColorvecStorage(colorvecsSto);

      swiss.stop();

      QDPIO::cout << "All baryon operators computed in time= "
		  << swiss.getTimeInSeconds() - time_storing << " secs, writing time "
		  << time_storing << " secs " << std::endl;
      pop(xml_out); // ElementalOps

      // Close the namelist output file XMLDAT
      pop(xml_out); // BaryonMatElemColorVector

      snoop.stop();
      QDPIO::cout << name << ": total time = " << snoop.getTimeInSeconds() << " secs" << std::endl;

      QDPIO::cout << name << ": ran successfully" << std::endl;

#  endif

      END_CODE();
    } // func
  }   // namespace InlineBaryonMatElemColorVecDDSuperbEnv

  /*! @} */ // end of group hadron

} // namespace Chroma

#endif // BUILD_SB
