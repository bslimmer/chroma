/*! \file
 * \brief Inline measurement for compute correlation functions
 */

#include "chroma_config.h"

#ifdef BUILD_SB
// Activate the MPI support in Superbblas
#  define SUPERBBLAS_USE_MPI

// Activate redstar-datalib support for superbblas and with gpus
#  define USE_SUPERBBLAS
#  define USE_SUPERBBLAS_WITH_GPU_SUPPORT

#  ifdef BUILD_REDSTAR_DATALIB
#    include "algs/superb_contractions.h"
#    include "hadron/process_corrs.h"
#    include "io/adat_xmlio.h"
#    include "io/baryon_superb.h"
#    include "io/disco_superb.h"
#    include "io/genprop4.h"
#    include "io/meson_superb.h"
#    include "io/prop_superb.h"

#    include "handle.h"
#    include "meas/glue/mesplq.h"
#    include "meas/inline/abs_inline_measurement_factory.h"
#    include "meas/inline/hadron/inline_corr_superb_w.h"
#    include "meas/inline/io/named_objmap.h"
#    include "meas/inline/make_xml_file.h"
#    include "meas/smear/link_smearing_aggregate.h"
#    include "meas/smear/link_smearing_factory.h"
#    include "util/ferm/mgproton.h"
#    include "util/ferm/superb_contractions.h"
#    include "util/info/proginfo.h"

namespace Chroma
{
  /*!
   * \ingroup hadron
   *
   * @{
   */
  namespace InlineCorrSuperbDDEnv
  {
    // Reader for input parameters
    void read(XMLReader& xml, const std::string& path,
	      InlineCorrSuperbDDEnv::Params::Param_t::FlavorToMass& param)
    {
      XMLReader paramtop(xml, path);

      read(paramtop, "flavor", param.flavor);
      read(paramtop, "mass", param.mass);
      const std::set<char> flavors{'c', 'e', 'l', 's', 'y', 'x'};
      if (flavors.count(param.flavor) == 0)
      {
	QDPIO::cerr << "invalid flavor: " << std::string{param.flavor} << std::endl;
	QDP_abort(1);
      }
    }

    // Writer for input parameters
    void write(XMLWriter& xml, const std::string& path,
	       const InlineCorrSuperbDDEnv::Params::Param_t::FlavorToMass& param)
    {
      push(xml, path);

      write(xml, "flavor", param.flavor);
      write(xml, "mass", param.mass);

      pop(xml);
    }

    // Reader for input parameters
    void read(XMLReader& xml, const std::string& path,
	      InlineCorrSuperbDDEnv::Params::Param_t& param)
    {
      XMLReader paramtop(xml, path);

      param.frozen_num_vecs = 0;
      read(paramtop, "frozen_num_vecs", param.frozen_num_vecs);
      param.average_1pt_diagrams=false;
      if(paramtop.count("average_1pt_diagrams"))read(paramtop,"average_1pt_diagrams",param.average_1pt_diagrams);
      param.zeroUnsmearedGraphsP=true;
      if(paramtop.count("zeroUnsmearedGraphsP"))read(paramtop,"zeroUnsmearedGraphsP",param.zeroUnsmearedGraphsP);

      if (paramtop.count("flavor_to_mass") > 0)
      {
	read(paramtop, "flavor_to_mass", param.flavor_to_mass);
      }

      param.t_origin = 0;
      if (paramtop.count("t_origin") > 0)
      {
	read(paramtop, "t_origin", param.t_origin);
      }

      if (paramtop.count("mesons") > 0)
      {
	read(paramtop, "mesons", param.meson_files);
      }

      if (paramtop.count("baryons") > 0)
      {
	read(paramtop, "baryons", param.baryon_files);
      }

      if (paramtop.count("genprops") > 0)
      {
	read(paramtop, "genprops", param.genprop_files);
      }

      if (paramtop.count("discos") > 0) read(paramtop, "discos", param.disco_files);

      param.decay_dir = 3;

      if (paramtop.count("ensemble") > 0)
      {
	read(paramtop, "ensemble", param.ensemble);
      }

      read(paramtop, "left_dom_t0", param.left_dom_t0);
      read(paramtop, "left_dom_size", param.left_dom_size);
      read(paramtop, "first_t_sink", param.first_t_sink);
      read(paramtop, "num_t_sinks", param.num_t_sinks);
    }

    // Writer for input parameters
    void write(XMLWriter& xml, const std::string& path,
	       const InlineCorrSuperbDDEnv::Params::Param_t& param)
    {
      push(xml, path);

      write(xml, "frozen_num_vecs", param.frozen_num_vecs);
      write(xml,"zeroUnsmearedGraphsP",param.zeroUnsmearedGraphsP);
      write(xml,"average_1pt_diagrams",param.average_1pt_diagrams);
      write(xml, "flavor_to_mass", param.flavor_to_mass);
      write(xml, "t_origin", param.t_origin);
      write(xml, "mesons", param.meson_files);
      write(xml, "baryons", param.baryon_files);
      write(xml, "genprops", param.genprop_files);
      write(xml, "discos", param.disco_files);
      write(xml, "ensemble", param.ensemble);
      write(xml, "left_dom_t0", param.left_dom_t0);
      write(xml, "left_dom_size", param.left_dom_size);
      write(xml, "first_t_sink", param.first_t_sink);
      write(xml, "num_t_sinks", param.num_t_sinks);

      pop(xml);
    }

    //! Read named objects
    void read(XMLReader& xml, const std::string& path,
	      InlineCorrSuperbDDEnv::Params::NamedObject_t& input)
    {
      XMLReader inputtop(xml, path);

      read(inputtop, "gauge_id", input.gauge_id);
      read(inputtop, "corr_file", input.corr_file);
      read(inputtop, "corr_graph_file", input.corr_graph_file);
    }

    //! Write named objects
    void write(XMLWriter& xml, const std::string& path,
	       const InlineCorrSuperbDDEnv::Params::NamedObject_t& input)
    {
      push(xml, path);

      write(xml, "gauge_id", input.gauge_id);
      write(xml, "corr_file", input.corr_file);
      write(xml, "corr_graph_file", input.corr_graph_file);

      pop(xml);
    }

    // Writer for input parameters
    void write(XMLWriter& xml, const std::string& path, const InlineCorrSuperbDDEnv::Params& param)
    {
      param.writeXML(xml, path);
    }

    using Disp = std::array<std::vector<int>, 3>;
    using Disps = std::vector<Disp>;
    struct BaryonDDStorage {
      SB::StorageTensor<20, SB::ComplexD> st;
      Disps disps;				///> left, middle, right displacements
      std::vector<std::array<int, 3>> moms;	///> momenta
      std::vector<std::array<int, 3>> phasings; ///> phasings
      std::string mass_label;			///> mass label
      std::vector<int> frozen_t_source;		///> frozen_t_sources
      int nev;					///> number of eigenvectors for each frozen source
    };

    inline BaryonDDStorage open_baryon_storage(const std::string& filename, int domain_left_t0,
					       int domain_left_size,
					       const std::vector<int>& frozen_t_sources, int nev)
    {
      auto st = SB::StorageTensor<16, SB::ComplexD>(filename);

	// Check the number of eigenvectors
      if (st.kvdim.at('i') < nev)
	throw std::runtime_error("not enough stored distillation rank");

      // Read options
      std::shared_ptr<SB::Options> ops = SB::getOptionsFromXML(st.metadata);

      // Check the file type
      if (SB::getOption<std::string>(*ops, "DBMetaData/id") != std::string("baryonElemOpDDSuperb"))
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

      // Get mass label
      const auto mass_label = SB::getOption<std::string>(*ops, "DBMetaData/mass_label");

      // Read phasing
      const auto phasings =
	SB::getOption<std::vector<std::array<int, 3>>>(*ops, "DBMetaData/phasings");

      // Read moms
      const auto moms = SB::getOption<std::vector<std::array<int, 3>>>(*ops, "DBMetaData/moms");

      // Read disps
      const auto disps = SB::getOption<Disps>(*ops, "DBMetaData/displacements_left_middle_right");

      return {st, disps, moms, phasings, mass_label, frozen_t_sources, nev};
    }

    /// Return the displacement matching in database and the indices permutation and the sign
    /// \param disp: requested displacement
    /// \return std::tuple{disp, perm, sign}:
    ///  - disp: iterator to an existing displacement in the database
    ///  - perm: permutation to apply to the returning 3d tensor
    ///  - sign: sign to apply to the returning 3d tensor

    static std::tuple<int, std::array<int, 3>, int>
    get_permutation(const Disps& disps, const std::array<std::vector<int>, 3>& disp)
    {
      // List all permutation of three elements; and the sign is the evenness of the number of single exchanges
      std::vector<std::pair<std::array<int, 3>, int>> perm_and_sign_list{
	{std::array<int, 3>{0, 1, 2}, 1},  //
	{std::array<int, 3>{0, 2, 1}, -1}, //
	{std::array<int, 3>{1, 0, 2}, -1}, //
	{std::array<int, 3>{1, 2, 0}, 1},  //
	{std::array<int, 3>{2, 0, 1}, 1},  //
	{std::array<int, 3>{2, 1, 0}, -1}  //
      };
      for (const auto& it : perm_and_sign_list)
      {
	const auto& perm = it.first;
	const auto& sign = it.second;
	std::array<int, 3> perm_rev;
	for (int i = 0; i < 3; ++i)
	  perm_rev[perm[i]] = i;
	auto it_disps =
	  std::find(disps.begin(), disps.end(),
		    std::array<std::vector<int>, 3>{disp[perm_rev[0]], disp[perm_rev[1]], disp[perm_rev[2]]});
	if (it_disps != disps.end())
	  return {it_disps - dists.begin(), perm, sign};
      }
      throw std::runtime_error("displacement was not found on the baryon storage");
    }

    inline SB::Tensor<9, SB::ComplexD> read_baryon(const auto BaryonDDStorage& db, const Disp& disp,
						   const std::array<int, 3>& mom,
						   const std::array<int, 3>& phasing,
						   const std::array<int>& frozen_phasing,
						   int t_slice, int nev)
    {
      if (nev > db.nev * db.frozen_t_sources.size())
	throw std::runtime_error("read_baryon: invalid value for nev");

      // FIXME:
      if (nev != db.nev * db.frozen_t_sources.size())
	throw std::runtime_error("unsupported case");

      const auto [disps_idx, perm, sign] = get_permutation(db.disps, disp);

      const int mom_idx = std::find(db.moms.begin(), db.moms.end(), mom) - db.moms.begin();
      if (mom_idx >= db.moms.size())
	throw std::runtime_error("read_baryon: mom was not found on the baryon storage");

      // If no phasing restrictions is given but multiple phases are stored, just not use this file
      if (this_key.phasing.size() == 0 && store.phasings.size() != 1)
	return false;
      int phasing_idx = 0;
      if (this_key.phasing.size() > 0)
      {
	auto it_phasing =
	  std::find(store.phasings.begin(), store.phasings.end(), toCoor(this_key.phasing));
	if (it_phasing == store.phasings.end())
	  return false;
	phasing_idx = it_phasing - store.phasings.begin();
      }

      // NOTE: val is Array3D with dims ijk (slowest index to fastest index), so
      // k is right, j is middle, and i is left
      val.data().type_of_data = COLORVEC_MATELEM_TYPE_GENERIC;
      val.data().op.resize(n, n, n);
      std::array<char, 3> indices{'i', 'j', 'k'};
      std::string val_order_str{indices[perm[2]], indices[perm[1]], indices[perm[0]]}; // from fast to slow (right to left)
      std::array<int, 3> val_from{{}};
      std::array<int, 3> val_size{{n, n, n}};
      std::array<std::array<int, 3>, 2> val_partition{{val_from, val_size}};
      T* val_ptr = (T*)val.data().op;
      val_ptr[0] = NaN<T>::get();

    }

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

    const std::string name = "CORR_DD_SUPERB";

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

    //----------------------------------------------------------------------------
    // Param stuff
    Params::Params()
    {
      frequency = 0;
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

    //-------------------------------------------------------------------------------
    // Function call
    void InlineMeas::operator()(unsigned long update_no, XMLWriter& xml_out)
    {
      // If xml file not empty, then use alternate
      if (params.xml_file != "")
      {
	std::string xml_file = makeXMLFileName(params.xml_file, update_no);

	push(xml_out, "CorrSuperbVec");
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

#    if defined(USE_SUPERBBLAS) && !defined(SUPERBNOVA_DEBUG)
    const std::vector<int>& get_local_ranks()
    {
      static const auto ranks = [] { return SBN::detail::get_ranks(MPI_COMM_SELF); }();
      return ranks;
    }

    const std::vector<int>& get_global_ranks()
    {
      static const auto ranks = [] {
	return SBN::detail::get_ranks(SB::detail::getDefaultComm());
      }();
      return ranks;
    }

    const SBN::Comm& get_global_comm()
    {
      static const auto comm = [] {
	return SBN::get_comm_from_mpi_comm(SB::detail::getDefaultComm());
      }();
      return comm;
    }

    template <std::size_t N>
    SBN::superbblas_implementation::detail::Distribution
    get_sbn_distribution(const std::string& order, const SB::Distribution& dist,
			 const SB::detail::TensorPartition<N>& p)
    {
      const auto kind = SBN::superbblas_implementation::detail::Distribution::Distributed;
      const auto comm = p.isLocal ? MPI_COMM_SELF : SB::detail::getDefaultComm();
      const auto& ranks = p.isLocal ? get_local_ranks() : get_global_ranks();
      const auto dim = SBN::Coor(p.dim.begin(), p.dim.end());
      std::vector<unsigned char> distributed_directions;
      if (!p.isLocal)
      {
	if (dist != SB::OnMaster && !(dist.size() > 2 && dist.at(0) == '_' && dist.at(1) == '_'))
	{
	  for (char d : dist)
	  {
	    auto s = std::find(order.begin(), order.end(), d);
	    if (s != order.end())
	      distributed_directions.push_back(s - order.begin());
	  }
	}
      }
      SBN::superbblas_implementation::detail::Distribution::Fs fs(
	{(int)dim.size(), 2, (int)p.p.size()});
      for (int proc = 0; proc < (int)p.p.size(); ++proc)
      {
	for (int i = 0; i < 2; ++i)
	{
	  std::copy(p.p.at(proc).at(i).begin(), p.p.at(proc).at(i).end(), fs.begin({0, i, proc}));
	}
      }
      return SBN::superbblas_implementation::detail::Distribution(kind, dim, distributed_directions,
								  fs, ranks, comm);
    }
#    endif // defined(USE_SUPERBBLAS) && !defined(SUPERBNOVA_DEBUG)

    /// Return a view of the tensor object
    /// \param t: tensor

    template <std::size_t N>
    SBN::Tensor toTensor(const SB::Tensor<N, SB::ComplexD>& t, bool allow_copy = true)
    {
      // Check that the input tensor is not fake complex or example gratia
      if (t.complexLabel != 0 || t.eg || t.dist == SB::Glocal)
	throw std::runtime_error("toTensor: unsupported tensor");

      const SBN::Coor from(t.from.begin(), t.from.end());
      const SBN::Coor size(t.size.begin(), t.size.end());
      const SBN::Coor dim(t.dim.begin(), t.dim.end());
      static_assert(std::is_same<SB::ComplexD, SBN::value_type>::value,
		    "superbnova has an invalid type");
#    if defined(USE_SUPERBBLAS) && !defined(SUPERBNOVA_DEBUG)
      auto op_ptr = t.data();
      const auto dev = t.getDev();
      const auto ctx =
	(dev == SB::OnHost ? SBN::superbblas_implementation::detail::getCpuContext()
			   : SBN::superbblas_implementation::detail::getGpuContext());
      auto alloc =
	std::make_shared<SBN::superbblas_implementation::detail::Allocation<SBN::value_type>>(
	  op_ptr, ctx);
      auto p = std::make_shared<SBN::superbblas_implementation::detail::Distribution>(
	get_sbn_distribution(t.order, t.dist, *t.p));
      return SBN::Tensor{from, size, dim, t.order, alloc, p, t.scalar, t.conjugate, 0, 0, {}};
#    else
      if (!allow_copy)
	throw std::runtime_error("unsupported");
      const auto trep = t.make_sure(SB::none, SB::OnHost, SB::OnEveryoneReplicated);
      auto p = (const std::complex<double>*)trep.data();
      auto alloc = std::make_shared<std::vector<std::complex<double>>>(p, p + SBN::volume(dim));
      return SBN::Tensor{from, size, dim, trep.order, alloc, trep.scalar, trep.conjugate, 0, 0, {}};
#    endif
    }

    /// Return the mesons without spins
    /// \param db: meson storage
    /// \param colorvecsSto: colorvec storage
    /// \param u: original gauge field
    /// \param u_smr: smeared original gauge field
    /// \param meson_keys: list of mesons keys
    /// \param perms: list of permutations, one for each meson key
    /// \param do_conj: list of whether to conjugate the meson, one for each meson key
    /// \param ev_from: first eigenvector to return
    /// \param ev_size: number of eigenvectors to return
    /// \param dist_labels: dimensions to be distributed, some of "vwi"
    /// \param alloc: allocation for the returned tensor

    inline SBN::Tensor
    get_meson_elementals(const ADATIO::StorageMeson& db, const SB::ColorvecsStorage& colorvecsSto,
			 ColorvecCache& colorvecCache, const multi1d<LatticeColorMatrix>& u,
			 const multi1d<LatticeColorMatrix>& u_smr,
			 const std::vector<Hadron::KeyMesonElementalOperator_t>& meson_keys,
			 const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
			 const SBN::Coor& ev_from, const SBN::Coor& ev_size,
			 const std::string& dist_labels)
    {
      throw std::runtime_error("unsupported");
    }

    inline std::tuple<Hadron::KeyBaryonElementalOperator_t, int>
    get_perm_baryon_key(const Hadron::KeyBaryonElementalOperator_t& key, const SBN::Coor& perm)
    {
      // Get the new key
      auto disps = std::array<std::vector<int>, 3>{key.left, key.middle, key.right};
      auto perm_key = key;
      perm_key.left = std::move(disps.at(perm.at(0)));
      perm_key.middle = std::move(disps.at(perm.at(1)));
      perm_key.right = std::move(disps.at(perm.at(2)));

      // List all permutation of three elements; and the sign is the evenness of the number of single exchanges
      const std::vector<std::pair<SBN::Coor, int>> perm_and_sign_list{
	{SBN::Coor{0, 1, 2}, 1},  //
	{SBN::Coor{0, 2, 1}, -1}, //
	{SBN::Coor{1, 0, 2}, -1}, //
	{SBN::Coor{1, 2, 0}, 1},  //
	{SBN::Coor{2, 0, 1}, 1},  //
	{SBN::Coor{2, 1, 0}, -1}  //
      };

      // Find scalar
      int scalar = 0;
      for (const auto& it : perm_and_sign_list)
      {
	if (it.first == perm)
	{
	  scalar = it.second;
	  break;
	}
      }
      if (scalar == 0)
	throw std::runtime_error("wtf");

      return {perm_key, scalar};
    }

    /// Return the baryons without spins
    /// \param db: baryon storage
    /// \param colorvecsSto: colorvec storage
    /// \param u: original gauge field
    /// \param u_smr: smeared original gauge field
    /// \param baryon_keys: list of baryons keys
    /// \param perms: list of permutations, one for each baryon key
    /// \param do_conj: list of whether to conjugate the baryon, one for each baryon key
    /// \param ev_from: first eigenvector to return for "vwx"
    /// \param ev_size: number of eigenvectors to return for "vwx"
    /// \param dist_labels: dimensions to be distributed, some of "vwxi"
    /// \param alloc: allocation for the returned tensor

    inline SBN::Tensor
    get_baryon_elementals(const ADATIO::StorageBaryon& db, const SB::ColorvecsStorage& colorvecsSto,
			  ColorvecCache& colorvecCache, const multi1d<LatticeColorMatrix>& u,
			  const multi1d<LatticeColorMatrix>& u_smr,
			  const std::vector<Hadron::KeyBaryonElementalOperator_t>& baryon_keys,
			  const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
			  const SBN::Coor& ev_from, const SBN::Coor& ev_size,
			  const std::string& dist_labels, const int max_moms_in_contraction,
			  const int max_vecs, bool testing)
    {
      SB::Tracker _t("generate baryons");
      QDPIO::cout << "reading/generating baryons..." << std::endl;

      if (baryon_keys.size() != perms.size() || baryon_keys.size() != do_conj.size())
	throw std::runtime_error("invalid input");
      if (ev_from.size() != 3 || ev_size.size() != 3)
	throw std::runtime_error("invalid input");
      if (SBN::detail::get_debug_level() > 0)
      {
	for (const auto& it : perms)
	{
	  if (it.size() != 3)
	    throw std::runtime_error("invalid input");
	  for (const auto& i : it)
	    if (i < 0 || i >= 3)
	      throw std::runtime_error("invalid input");
	}
      }

      const auto toCoor3 = [=](const SBN::Coor& v) {
	return SB::Coor<3>{v.at(0), v.at(1), v.at(2)};
      };

      const int num_vecs =
	std::max(std::max(ev_from.at(0) + ev_size.at(0), ev_from.at(1) + ev_size.at(1)),
		 ev_from.at(2) + ev_size.at(2));

      // Create output tensor
      SBN::Tensor baryons = SBN::create_tensor_with_local_components(
	SBN::concat(ev_size, {-(int)baryon_keys.size()}), "vwxrstRSTi", dist_labels,
	SBN::Options::Alloc::Device, 0, 0, SBN::Options::IsEg::False, {}, get_global_comm());

      // Try to get the mesons from the storage and annotate the missing keys
      std::vector<std::tuple<Hadron::KeyBaryonElementalOperator_t, int, bool, int>>
	local_missing_baryons;
      {
	local_missing_baryons.reserve(baryon_keys.size());
	const auto first_local_baryon = SBN::get_local_srange(baryons).at(0).at('i');
	const auto& local_baryons =
	  SBN::slice_kv(SBN::get_local_tensor(baryons), {{'i', first_local_baryon}},
			{{'i', (int)baryon_keys.size()}});
	ADATIO::SerialDBData<Hadron::ValBaryonElementalOperator_t> val;
	for (std::size_t i = 0; i < baryon_keys.size(); ++i)
	{
	  const auto& baryon_i = SBN::slice_kv(local_baryons, {{'i', i}}, {{'i', 1}});
	  if (!has_local_support(baryon_i))
	    continue;
	  const auto& key = baryon_keys.at(i);
	  if (db.get(key, val) != 0)
	  {
	    // We can't miss keys when testing
	    if (testing)
	    {
	      throw std::runtime_error(std::string("doing testing and missing baryon: ") +
				       ::SB::getXML(key));
	    }

	    // Record missing baryon
	    const auto& [norm_key, scalar] = get_perm_baryon_key(key, perms.at(i));
	    local_missing_baryons.push_back(
	      {norm_key, scalar, do_conj.at(i), first_local_baryon + i});
	  }
	  else
	  {
	    if (val.data().op.size1() < num_vecs || val.data().op.size2() < num_vecs ||
		val.data().op.size3() < num_vecs)
	      throw std::runtime_error("got a baryon with insufficient number of vectors");
	    auto ti = SBN::toTensor(val.data().op, "vwx");
	    ti = Hadron::detail::apply_vertex_perm(ti, perms.at(i), "vwx");
	    ti = SBN::slice_kv(ti, SBN::get_scoor("vwx", ev_from), SBN::get_scoor("vwx", ev_size));
	    SBN::copyTo(do_conj.at(i) ? SBN::conj(ti) : ti, baryon_i);

	    // If testing, also record it as a missing baryon
	    if (testing)
	    {
	      const auto& [norm_key, scalar] = get_perm_baryon_key(key, perms.at(i));
	      local_missing_baryons.push_back(
		{norm_key, scalar, do_conj.at(i), first_local_baryon + i});
	    }
	  }
	}
      }

      // If testing, save the output tensor and set it to zero
      SBN::Tensor true_baryons;
      if (testing)
      {
	true_baryons = baryons;
	baryons = SBN::like_this(baryons);
      }

      // Recompile for each missing time slice, the phases, momenta, and displacement to compute
      using displacement_t = std::array<std::vector<int>, 3>;
      using tslice_phase = std::tuple<int, SB::Coor<3>>;
      using momenta_displacements_indices = std::tuple<
	Hadron::detail::unordered_map<SB::Coor<3>, int>,
	Hadron::detail::unordered_map<displacement_t, int>,
	Hadron::detail::unordered_multimap<std::array<int, 2>, std::tuple<int, bool, int>>>;
      Hadron::detail::unordered_map<tslice_phase, momenta_displacements_indices>
	from_tslice_and_phase_to_momenta_displacement;
      const auto get_index = [=](auto& map, const auto& value) {
	const auto s = map.size();
	if (map.count(value) == 0)
	  map[value] = s;
	return map.at(value);
      };
      const auto get_vector = [=](const auto& map) {
	std::vector<typename std::remove_reference<decltype(map)>::type::key_type> r(map.size());
	for (const auto& it : map)
	  r.at(it.second) = it.first;
	return r;
      };
      std::vector<int> missing_tslices;
      for (const auto& missing_baryons_in_some_process :
	   SBN::gather(local_missing_baryons, SB::detail::getDefaultComm()))
      {
	for (const auto& [baryon_key, scalar, do_conj, index] : missing_baryons_in_some_process)
	{
	  const auto& k =
	    tslice_phase{baryon_key.t_slice, ADATIO::detail::toCoor(baryon_key.phasing)};
	  if (from_tslice_and_phase_to_momenta_displacement.count(k) == 0)
	    missing_tslices.push_back(baryon_key.t_slice);
	  auto& v = from_tslice_and_phase_to_momenta_displacement[k];
	  auto mom_index = get_index(std::get<0>(v), ADATIO::detail::toCoor(baryon_key.mom));
	  auto disp_index = get_index(
	    std::get<1>(v), displacement_t{baryon_key.left, baryon_key.middle, baryon_key.right});
	  std::get<2>(v).insert({{mom_index, disp_index}, {scalar, do_conj, index}});
	}
      }

      prefetch_colorvec(colorvecCache, colorvecsSto, u, missing_tslices, num_vecs);
      for (const auto& it : from_tslice_and_phase_to_momenta_displacement)
      {
	const int t_slice = std::get<0>(it.first);
	const auto& phase = std::get<1>(it.first);
	const auto& moms = get_vector(std::get<0>(it.second));
	const auto& disps = get_vector(std::get<1>(it.second));
	const auto& mom_disp_to_index = std::get<2>(it.second);

	// Get num_vecs colorvecs on time-slice t_slice
	const int decay_dir = 3;
	SB::Tensor<Nd + 3, SB::Complex> source_colorvec =
	  get_colorvec(colorvecCache, colorvecsSto, u, t_slice, num_vecs);
	source_colorvec = SB::phaseColorvecs(source_colorvec, t_slice, phase);

	// Callback
	const auto call = SB::ColorContractionFn<SB::Complex>(
	  [&](SB::Tensor<5, SB::ComplexD> tensor, int disp, int first_tslice, int first_mom) {
	    const int num_mom = tensor.kvdim().at('m');
	    for (int m = 0; m < num_mom; ++m)
	    {
	      auto range = mom_disp_to_index.equal_range({first_mom + m, disp});
	      for (auto it = range.first; it != range.second; ++it)
	      {
		const auto& [scalar, do_conj, index] = it->second;
		auto ti = SBN::relabel(toTensor(tensor.kvslice_from_size({{'m', m}}, {{'m', 1}})),
				       {{'i', 'v'}, {'j', 'w'}, {'k', 'x'}});
		ti =
		  SBN::slice_kv(ti, //
				{{'v', ev_from.at(0)}, {'w', ev_from.at(1)}, {'x', ev_from.at(2)}},
				{{'v', ev_size.at(0)}, {'w', ev_size.at(1)}, {'x', ev_size.at(2)}});
		if (do_conj)
		  ti = SBN::conj(ti);
		SBN::copyTo(SBN::scale(ti, (double)scalar),
			    SBN::slice_kv(baryons, {{'i', index}}, {{'i', 1}}));
	      }
	    }
	  });

	// Do the contractions
	const bool use_derivP = true;
	SB::doMomDisp_colorContractions(u_smr, source_colorvec.make_sure<SB::ComplexD>(), moms,
					t_slice, disps, use_derivP, call,
					0 /* it means to do all */, max_moms_in_contraction,
					max_vecs, SB::none, SB::OnDefaultDevice, SB::OnEveryone);

	release_from_colorvec_cache(colorvecCache, t_slice);
      }

      // If testing, make sure that recomputed baryons are similar to the ones got from storage
      if (testing)
      {
	for (int i = 0, n = SBN::get_kv_size(baryons).at('i'); i < n; ++i)
	{
	  const auto e_i = SBN::slice_kv(baryons, {{'i', i}}, {{'i', 1}});
	  const auto true_e_i = SBN::slice_kv(true_baryons, {{'i', i}}, {{'i', 1}});
	  auto diff = SBN::clone(e_i);
	  SBN::addTo(SBN::scale(true_e_i, -1), diff);
	  if (SBN::frob(true_e_i) * 1e-5 < SBN::frob(diff))
	    throw std::runtime_error("baryons not passing test");
	}
      }

      QDPIO::cout << "reading/generating baryons took " << _t.stopAndGetElapsedTime() << " s"
		  << std::endl;

      return SBN::get_local_tensor_tight(baryons);
    }

    /// Return the genprops
    /// \param db: genprop storage
    /// \param colorvecsSto: colorvec storage
    /// \param u: original gauge field
    /// \param get_genprop: get solver from mass label
    /// \param genprop_keys: list of genprops keys
    /// \param max_rhs: maximum RHS to solve at once
    /// \param cache: inversions cache
    /// \param perms: list of permutations, one for each genprop key
    /// \param do_conj: list of whether to conjugate the genprop, one for each genprop key
    /// \param ev_from: first eigenvector to return for "vwx"
    /// \param ev_size: number of eigenvectors to return for "vwx"
    /// \param dist_labels: dimensions to be distributed, some of "vwxi"
    /// \param alloc: allocation for the returned tensor

    inline SBN::Tensor get_genprop_elementals(
      const ADATIO::StorageGenprop4& db, const SB::ColorvecsStorage& colorvecsSto,
      ColorvecCache& colorvecCache, const multi1d<LatticeColorMatrix>& u,
      const std::function<SB::ChimeraSolver(std::string)>& get_prop, int max_rhs, Cache& cache,
      const int max_cache_size, bool zero_values_for_outside_t_slices, int max_moms_in_contraction,
      int max_tslices_in_contraction,
      const std::vector<Hadron::KeyGenProp4ElementalOperator_t>& genprop_keys,
      const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
      const SBN::Coor& ev_from, const SBN::Coor& ev_size, const std::string& dist_labels)
    {
      throw std::runtime_error("unsupported");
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
#    if QDP_NC == 3

      StopWatch snoop;
      snoop.reset();
      snoop.start();

      //
      // Read in the source along with relevant information.
      //

      push(xml_out, "CorrDDSuperb");
      write(xml_out, "update_no", update_no);

      QDPIO::cout << name << ": compute correlation functions" << std::endl;

      proginfo(xml_out); // Print out basic program info

      // Write out the input
      params.writeXML(xml_out, "Input");

      // Write out the config info
      write(xml_out, "Config_info", gauge_xml);

      push(xml_out, "Output_version");
      write(xml_out, "out_version", 1);
      pop(xml_out);

      // Check the time-slice sinks and sources
      const int Lt = Layout::lattSize()[params.param.decay_dir];
      const int left_dom_t0 = params.param.left_dom_t0;
      const int left_dom_size = params.param.left_dom_size;
      const int t_origin = params.param.t_origin;
      const int first_t_sink = params.param.first_t_sink;
      const int num_t_sinks = params.param.num_t_sinks;
      if (left_dom_size < 1 || left_dom_size > Lt)
	throw std::runtime_error("Invalid value of left_dom_size: it should be greater than zero "
				 "and smaller than the full lattice extension");

      if (SB::normalize_coor(t_origin - left_dom_t0, Lt) < left_dom_size)
	throw std::runtime_error(
	  "Invalid value of first_t_source: it should be outside the left domain");
      if (SB::normalize_coor(first_t_sink - left_dom_t0, Lt) >= left_dom_size)
	throw std::runtime_error(
	  "Invalid value of first_t_sink: it should be inside the left domain");
      if (SB::normalize_coor(first_t_sink - left_dom_t0, Lt) + num_t_sinks > left_dom_size)
	throw std::runtime_error(
	  "Invalid value of num_t_sinks: some sink time-slices are not on the left domain");

      const std::vector<int> frozen_t_sources{
	left_dom_t0, SB::normalize_coor(left_dom_t0 + left_dom_size - 1, Lt)};

      const auto for_nnn = [](int n, auto fun) {
	const superbblas::Coor<3> size{n, n, n};
	for (int i = 0; i < n * n * n; ++i)
	{
	  const auto& coor = superbblas::detail::indexToCoor(i, size);
	  fun(coor);
	}
      };

      const auto nev = params.param.frozen_num_vecs * (int)frozen_t_sources.size();

      std::map<char, std::string> flavor_to_mass;
      for (const auto& it : params.param.flavor_to_mass)
	flavor_to_mass[it.flavor] = it.mass;

      QDPIO::cout << "Opening corr graph " << params.named_obj.corr_graph_file << std::endl;
      Hadron::CorrGraphMap_t corr_graph;
      ADATIO::BinaryFileReader bin(params.named_obj.corr_graph_file);
      read(bin, corr_graph);
      bin.close();

      // Check that the corr graph lattice size coincides with chroma's
      if (SB::tovector(QDP::Layout::lattSize()) != corr_graph.layout.latt_size)
      {
	QDPIO::cerr << "The lattice size of the corr graph file does not coincide" << std::endl;
	QDP_abort(1);
      }

      QDPIO::cout << "Opening mesons" << std::endl;
      Hadron::StorageMeson storage_meson;
      storage_meson.open(params.param.meson_files, nev);
      QDPIO::cout << "Opening baryons" << std::endl;
      Hadron::StorageBaryon storage_baryon;
      storage_baryon.open(params.param.baryon_files, nev);
      QDPIO::cout << "Opening genprops" << std::endl;
      Hadron::StorageGenprop4 storage_genprop;
      const bool zero_values_for_outside_t_slices = true;
      storage_genprop.open(params.param.genprop_files, nev, zero_values_for_outside_t_slices);

      ADATIO::StorageDisco storage_disco;
      storage_disco.open(params.param.disco_files);
      const Hadron::disco_elementals_callback disco_callback =
        [&](const Hadron::KeyTwoQuarkDiscoOperator_t& key) {
          Hadron::ValTwoQuarkDiscoOperator_t value;
          if (storage_disco.get(key, value) != 0) {
            std::ostringstream message;
            message << "DISCO key missing or incomplete: " << key;
            throw std::runtime_error(message.str());
          }
          return value;
        };

      const auto meson_callback =
	[&](const std::vector<Hadron::KeyMesonElementalOperator_t>& meson_keys,
	    const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
	    const SBN::Coor& ev_from, const SBN::Coor& ev_size, const std::string& dist_labels,
	    const SBN::Tensor& guide) {
	  if (SBN::get_comm(guide).ranks != SBN::get_local_comm().ranks)
	    throw std::runtime_error("unsupported case");
	  return get_meson_elementals(storage_meson, colorvecsSto, colorvecCache, u, u_smr,
				      meson_keys, perms, do_conj, ev_from, ev_size, dist_labels,
				      params.param.testing);
	};
      const auto baryon_callback =
	[&](const std::vector<Hadron::KeyBaryonElementalOperator_t>& baryon_keys,
	    const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
	    const SBN::Coor& ev_from, const SBN::Coor& ev_size, const std::string& dist_labels,
	    const SBN::Tensor& guide) {
	  if (SBN::get_comm(guide).ranks != SBN::get_local_comm().ranks)
	    throw std::runtime_error("unsupported case");
	  return get_baryon_elementals(
	    storage_baryon, colorvecsSto, colorvecCache, u, u_smr, baryon_keys, perms, do_conj,
	    ev_from, ev_size, dist_labels, params.param.max_moms_in_contraction_for_baryons,
	    params.param.max_vecs_in_contraction_for_baryons, params.param.testing);
	};
      const auto genprop_callback =
	[&](const std::vector<Hadron::KeyGenProp4ElementalOperator_t>& genprop_keys,
	    const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
	    const SBN::Coor& ev_from, const SBN::Coor& ev_size, const std::string& dist_labels,
	    const SBN::Tensor& guide) {
	  if (SBN::get_comm(guide).ranks != SBN::get_local_comm().ranks)
	    throw std::runtime_error("unsupported case");
	  return get_genprop_elementals(
	    storage_genprop, colorvecsSto, colorvecCache, u, get_prop, params.param.max_rhs, cache,
	    max_cache_size, zero_values_for_outside_t_slices,
	    params.param.max_moms_in_contraction_for_genprops,
	    params.param.max_tslices_in_contraction_for_genprops, genprop_keys, perms, do_conj,
	    ev_from, ev_size, dist_labels, params.param.testing);
	};

      const bool zeroUnsmearedGraphsP = params.param.zeroUnsmearedGraphsP;
#      if defined(QDP_IS_QDPJIT) && defined(SUPERBBLAS_USE_GPU)
      // Set default device
      SBN::get_default_gpu_device() = SB::detail::get_default_gpu_device();
#      endif
#      if defined(USE_SUPERBBLAS) && !defined(SUPERBNOVA_DEBUG)
      // Gather the current rank and the other ranks participating in this chroma
      // NOTE: they first time they are invoked may involve communications, please do it before calling the previous callbacks
      get_local_ranks();
      get_global_ranks();
      get_global_comm();
#      endif
      auto evaluate = [&](Hadron::CorrGraphMap_t& graphs, int origin) {
	return Hadron::evaluate_graphs_with_superb(
	  graphs, zeroUnsmearedGraphsP, {}, baryon_callback, meson_callback, {}, flavor_to_mass,
	  nev, origin, params.param.Nt_forward, QDPIO::cout, SB::detail::getDefaultComm(),
	  disco_callback, true /* do domain decomposition */);
      };
      auto corr = [&]() {
        if (!params.param.average_1pt_diagrams) return evaluate(corr_graph, params.param.t_origin);
        // Preserve legacy NPT's average of products: shift every one-point
        // component together, and never average the connected/mixed diagrams.
        auto regular = corr_graph;
        auto averaged = corr_graph;
        regular.corr_graph_map.clear();
        averaged.corr_graph_map.clear();
        for (const auto& item : corr_graph.corr_graph_map) {
          auto ordinary = item.second;
          auto onept = item.second;
          ordinary.diagrams.clear();
          onept.diagrams.clear();
          for (const auto& diagram : item.second.diagrams) {
            bool all_onept = !diagram.first.empty();
            for (int index : diagram.first)
              all_onept = all_onept && corr_graph.int_graph_list.at(index).stich.num_npt == 1;
            if (all_onept) onept.diagrams.insert(diagram.first, diagram.second);
            else ordinary.diagrams.insert(diagram.first, diagram.second);
          }
          if (ordinary.diagrams.size() != 0) regular.corr_graph_map.insert(item.first, ordinary);
          if (onept.diagrams.size() != 0) averaged.corr_graph_map.insert(item.first, onept);
        }
        decltype(evaluate(corr_graph, params.param.t_origin)) result;
        if (regular.corr_graph_map.size() != 0) result = evaluate(regular, params.param.t_origin);
        if (averaged.corr_graph_map.size() != 0) {
          const int Lt = QDP::Layout::lattSize()[params.param.decay_dir];
          for (int shift = 0; shift < Lt; ++shift) {
            auto part = evaluate(averaged, (params.param.t_origin + shift) % Lt);
            for (const auto& item : part) {
              if (!result.exist(item.first)) {
                ENSEM::VectorComplex zero;
                zero.resizeObs(params.param.Nt_forward);
                zero = ENSEM::Real(0);
                result.insert(item.first, zero);
              }
              result[item.first] += item.second / ENSEM::Real(Lt);
            }
          }
        }
        // Empty diagram selections are exact zeros, not absent output keys.
        if (QDP::Layout::primaryNode()) {
          for (const auto& item : corr_graph.corr_graph_map) {
            if (!result.exist(item.first)) {
              if (item.second.diagrams.size() != 0)
                throw std::runtime_error("Missing nonempty correlator after diagram averaging");
              ENSEM::VectorComplex zero;
              zero.resizeObs(params.param.Nt_forward);
              zero = ENSEM::Real(0);
              result.insert(item.first, zero);
            }
          }
        }
        return result;
      }();

      // Store the correlation functions
      // NOTE: only process zero have the values for the correlation functions
      if (corr.size() > 0)
      {
	QDPIO::cout << "Storing the correlation functions" << std::endl;
	const int decay_dir = 3;
	Hadron::writeCorrMap(corr, params.param.ensemble, corr_graph.layout.latt_size, decay_dir,
			     params.param.t_origin, params.named_obj.corr_file);
      }

      // Close the namelist output file XMLDAT
      pop(xml_out); // CorrSuperb

      snoop.stop();
      QDPIO::cout << name << ": total time = " << snoop.getTimeInSeconds() << " secs" << std::endl;

      QDPIO::cout << name << ": ran successfully" << std::endl;
#    endif

      END_CODE();
    } // func
  } // namespace InlineCorrSuperbDDEnv

  /*! @} */ // end of group hadron

} // namespace Chroma

#  endif // BUILD_REDSTAR_DATALIB
#endif	 // BUILD_SB
