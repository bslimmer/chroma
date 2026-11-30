// -*- C++ -*-
/*! \file
 * \brief Child-local factorized baryon tensors (LEFT sink bracket / RIGHT source bracket),
 *        overlapping-domain factorization
 *
 * Computes one of the two bracketed tensors of the factorized baryon two-point function
 * on one child sub-lattice of a split fixed-boundary configuration. The design is
 * described in specs/hier/factorized_baryon_tensors.md; the solve chains follow the
 * parent-lattice prototype in inline_prop_and_matelem_distillation_superb_w.cc.
 */

#ifndef __inline_factorized_baryon_tensor_distillation_superb_w_h__
#define __inline_factorized_baryon_tensor_distillation_superb_w_h__

#include "chromabase.h"
#include "io/qprop_io.h"
#include "io/xml_group_reader.h"
#include "meas/inline/abs_inline_measurement.h"

#include <vector>

#ifdef BUILD_SB

namespace Chroma
{
  /*! \ingroup inlinehadron */
  namespace InlineFactorizedBaryonTensorDistillationSuperbEnv
  {
    bool registerAll();

    //! Parameter structure
    /*! \ingroup inlinehadron */
    struct Params {
      Params();
      Params(XMLReader& xml_in, const std::string& path);

      unsigned long frequency;

      struct Param_t {
	//! Distillation settings shared with PROP_AND_MATELEM_DISTILLATION_SUPERB
	struct Contract_t {
	  int num_vecs;			   /*!< Number of distillation vectors */
	  int decay_dir;		   /*!< Decay direction (must be Nd-1) */
	  std::string mass_label;	   /*!< Mass label */
	  int max_rhs;			   /*!< Maximum number of simultaneous right-hand sides */
	  bool use_device_for_contractions; /*!< Use the device for contractions if available */
	  bool use_superb_format;	   /*!< Must be true */
	  bool output_file_is_local;	   /*!< Whether the output file is not on a shared FS */
	};

	//! Baryon elemental settings shared with BARYON_MATELEM_COLORVEC_SUPERB
	struct BaryonElemental_t {
	  struct Displacement_t {
	    multi1d<int> left;	 /*!< Left quark displacement array */
	    multi1d<int> middle; /*!< Middle quark displacement array */
	    multi1d<int> right;	 /*!< Right quark displacement array */
	  };

	  struct PhaseMomsCombo_t {
	    std::vector<int> phase;
	    std::vector<std::vector<int>> mom_list;
	  };

	  bool use_derivP;			  /*!< Use derivatives */
	  int mom2_min;				  /*!< (mom)^2 >= mom2_min */
	  int mom2_max;				  /*!< (mom)^2 <= mom2_max */
	  std::vector<std::vector<int>> mom_list; /*!< Alternative array of momenta */
	  multi1d<Displacement_t> displacement_list; /*!< Displacements */
	  GroupXML_t link_smearing;		  /*!< Link smearing for the displacements */
	  multi1d<int> t_slices;		  /*!< Parent-global slices to write (optional) */
	  multi1d<int> phase;			  /*!< Phase to apply to colorvecs */
	  std::vector<std::vector<int>> phases;	  /*!< Alternative list of phasings */
	  std::vector<PhaseMomsCombo_t> combos;	  /*!< Alternative phase-momenta combos */
	  int max_tslices_in_contraction; /*!< Max. number of time-slices contracted at once */
	  int max_moms_in_contraction;	  /*!< Max. number of momenta contracted at once */
	  int max_vecs; /*!< Max. number of columns in the color contraction */
	};

	//! Factorized tensor settings
	struct FactorizedTensor_t {
	  std::string side;		   /*!< LEFT (sink bracket) or RIGHT (source bracket) */
	  std::string projector_type;	   /*!< distillation_vecs or singular_vectors */
	  int num_intermediate_projectors; /*!< Nproj (per spin) or R vectors per boundary */
	  multi1d<int> projector_phase;	   /*!< Phase of the distillation projector vectors */
	  double max_output_gb;		   /*!< Abort if the estimated output is larger */
	  bool write_baryon_tensor;	   /*!< If false, only the intermediate file is written */
	  std::string spin_components;	   /*!< all, dp_upper or dp_lower (requirement R1) */
	  bool antisymmetric_packing;	   /*!< Store block triples only (requirement R2) */
	  int packing_block_size;	   /*!< Block size Bo (divides M); 0 = automatic */
	};

	ChromaProp_t prop;
	Contract_t contract;
	BaryonElemental_t baryon;
	FactorizedTensor_t factorized;
      };

      struct NamedObject_t {
	std::string gauge_id;			   /*!< Child gauge field */
	std::vector<std::string> colorvec_files;   /*!< Child-local distillation vectors */
	std::vector<std::string> projector_colorvec_files; /*!< Parent-lattice colorvec file (distillation_vecs) */
	std::string svd_basis_file;  /*!< Parent EDGE_SVD_PROJECTORS_SUPERB file (singular_vectors) */
	std::string frozen_boundary_sidecar_file;  /*!< Split sidecar */
	int frozen_boundary_child_id;		   /*!< Child id of this run (0 or 1) */
	std::string factorized_tensor_file;	   /*!< Output LEFT/RIGHT tensor file */
	std::string factorized_intermediate_file;  /*!< Optional L~ / R~ output file */
      };

      Param_t param;
      NamedObject_t named_obj;
      std::string xml_file; /*!< Alternate XML file pattern */
    };

    //! Inline task for the child-local factorized baryon tensors
    /*! \ingroup inlinehadron */
    class InlineMeas : public AbsInlineMeasurement
    {
    public:
      ~InlineMeas() {}
      InlineMeas(const Params& p) : params(p) {}
      InlineMeas(const InlineMeas& p) : params(p.params) {}

      unsigned long getFrequency(void) const { return params.frequency; }

      //! Do the measurement
      void operator()(const unsigned long update_no, XMLWriter& xml_out);

    protected:
      //! Do the measurement
      void func(const unsigned long update_no, XMLWriter& xml_out);

    private:
      Params params;
    };

  } // namespace InlineFactorizedBaryonTensorDistillationSuperbEnv
}

#endif // BUILD_SB

#endif
