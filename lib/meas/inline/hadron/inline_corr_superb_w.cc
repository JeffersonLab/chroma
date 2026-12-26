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

#    include <cctype>

namespace Chroma
{
  /*!
   * \ingroup hadron
   *
   * @{
   */
  namespace InlineCorrSuperbEnv
  {
    std::vector<std::string> split_on_whitespace(std::string_view s)
    {
      std::vector<std::string> result;
      std::size_t i = 0;
      const std::size_t n = s.size();

      while (i < n)
      {
	// Skip a run of whitespace
	while (i < n && std::isspace(static_cast<unsigned char>(s[i])))
	  ++i;

	// Collect a run of non-whitespace
	std::size_t start = i;
	while (i < n && !std::isspace(static_cast<unsigned char>(s[i])))
	  ++i;

	if (i > start)
	  result.emplace_back(s.substr(start, i - start));
      }
      return result;
    }

    /// Return whether the intersection between two intervals on a periodic dimension is nonempty
    /// \param from0: start of the first interval
    /// \param size0: size of the first interval
    /// \param from1: start of the second interval
    /// \param size1: size of the second interval
    /// \param dim: size of the periodic region

    bool intersection_is_nonempty(int from0, int size0, int from1, int size1, int dim)
    {
      if (size0 <= 0 || size1 <= 0 || dim <= 0)
	return false;
      if (size0 >= dim || size1 >= dim)
	return true;

      // Position of the start of the second interval relative to the start of the first one
      int d = SB::normalize_coor(from1 - from0, dim);

      // Either the second interval starts inside the first one, or it wraps around and
      // reaches the start of the first one
      return d < size0 || d + size1 > dim;
    }

    /// Return whether the intersection between two intervals is nonempty
    /// \param from0: start of the first interval
    /// \param size0: size of the first interval
    /// \param from1: start of the second interval
    /// \param size1: size of the second interval

    bool intersection_is_nonempty(int from0, int size0, int from1, int size1)
    {
      if (size0 <= 0 || size1 <= 0)
	return false;

      // Each interval starts before the other one ends
      return from0 < from1 + size1 && from1 < from0 + size0;
    }

    // Reader for input parameters
    void read(XMLReader& xml, const std::string& path,
	      InlineCorrSuperbEnv::Params::Param_t::FlavorToMass& param)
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
	       const InlineCorrSuperbEnv::Params::Param_t::FlavorToMass& param)
    {
      push(xml, path);

      write(xml, "flavor", param.flavor);
      write(xml, "mass", param.mass);

      pop(xml);
    }

    // Reader for input parameters
    void read(XMLReader& xml, const std::string& path,
	      InlineCorrSuperbEnv::Params::Param_t::FlavorToProp& param)
    {
      XMLReader paramtop(xml, path);

      read(paramtop, "flavor", param.flavor);
      read(paramtop, "Propagator", param.prop);
      const std::set<char> flavors{'c', 'e', 'l', 's', 'y', 'x'};
      if (flavors.count(param.flavor) == 0)
      {
	QDPIO::cerr << "invalid flavor: " << std::string{param.flavor} << std::endl;
	QDP_abort(1);
      }
    }

    // Writer for input parameters
    void write(XMLWriter& xml, const std::string& path,
	       const InlineCorrSuperbEnv::Params::Param_t::FlavorToProp& param)
    {
      push(xml, path);

      write(xml, "flavor", param.flavor);
      write(xml, "Propagator", param.prop);

      pop(xml);
    }

    // Reader for input parameters
    void read(XMLReader& xml, const std::string& path, InlineCorrSuperbEnv::Params::Param_t& param)
    {
      XMLReader paramtop(xml, path);

      param.num_vecs = 0;
      read(paramtop, "num_vecs", param.num_vecs);
      param.average_1pt_diagrams=false;
      if(paramtop.count("average_1pt_diagrams"))read(paramtop,"average_1pt_diagrams",param.average_1pt_diagrams);
      param.zeroUnsmearedGraphsP=true;
      if(paramtop.count("zeroUnsmearedGraphsP"))read(paramtop,"zeroUnsmearedGraphsP",param.zeroUnsmearedGraphsP);

      param.max_rhs = 1;
      if (paramtop.count("max_rhs") > 0)
      {
	read(paramtop, "max_rhs", param.max_rhs);
      }

      if (paramtop.count("flavor_to_mass") > 0)
      {
	read(paramtop, "flavor_to_mass", param.flavor_to_mass);
      }

      if (paramtop.count("flavor_to_prop") > 0)
      {
	read(paramtop, "flavor_to_prop", param.flavor_to_prop);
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

      if (paramtop.count("props") > 0)
      {
	read(paramtop, "props", param.prop_files);
      }

      if (paramtop.count("genprops") > 0)
      {
	read(paramtop, "genprops", param.genprop_files);
      }

      if (paramtop.count("discos") > 0) read(paramtop, "discos", param.disco_files);

      param.decay_dir = 3;

      param.Nt_forward = 0;
      if (paramtop.count("Nt_forward") > 0)
      {
	read(paramtop, "Nt_forward", param.Nt_forward);
      }

      param.max_invert_cache_items = 3;
      if (paramtop.count("max_invert_cache_items") > 0)
      {
	read(paramtop, "max_invert_cache_items", param.max_invert_cache_items);
      }

      if (paramtop.count("ensemble") > 0)
      {
	read(paramtop, "ensemble", param.ensemble);
      }

      param.max_vecs_in_contraction_for_baryons = 4;
      if (paramtop.count("max_vecs_in_contraction_for_baryons") > 0)
      {
	read(paramtop, "max_vecs_in_contraction_for_baryons",
	     param.max_vecs_in_contraction_for_baryons);
      }

      param.max_moms_in_contraction_for_baryons = 1;
      if (paramtop.count("max_moms_in_contraction_for_baryons") > 0)
      {
	read(paramtop, "max_moms_in_contraction_for_baryons",
	     param.max_moms_in_contraction_for_baryons);
      }

      param.max_moms_in_contraction_for_genprops = 1;
      if (paramtop.count("max_moms_in_contraction_for_genprops") > 0)
      {
	read(paramtop, "max_moms_in_contraction_for_genprops",
	     param.max_moms_in_contraction_for_genprops);
      }

      param.max_tslices_in_contraction_for_genprops = 1;
      if (paramtop.count("max_tslices_in_contraction_for_genprops") > 0)
      {
	read(paramtop, "max_tslices_in_contraction_for_genprops",
	     param.max_tslices_in_contraction_for_genprops);
      }

      param.zero_values_for_outside_t_slices = false;
      if (paramtop.count("zero_values_for_outside_t_slices") > 0)
      {
	read(paramtop, "zero_values_for_outside_t_slices",
	     param.zero_values_for_outside_t_slices);
      }

      param.testing = false;
      if (paramtop.count("testing") > 0)
      {
	read(paramtop, "testing", param.testing);
      }

      param.link_smearing = readXMLGroup(paramtop, "LinkSmearing", "LinkSmearingType");
    }

    // Writer for input parameters
    void write(XMLWriter& xml, const std::string& path,
	       const InlineCorrSuperbEnv::Params::Param_t& param)
    {
      push(xml, path);

      write(xml, "num_vecs", param.num_vecs);
      write(xml,"zeroUnsmearedGraphsP",param.zeroUnsmearedGraphsP);
      write(xml,"average_1pt_diagrams",param.average_1pt_diagrams);
      write(xml, "max_rhs", param.max_rhs);
      write(xml, "max_vecs_in_contraction_for_baryons", param.max_vecs_in_contraction_for_baryons);
      write(xml, "max_moms_in_contraction_for_baryons", param.max_moms_in_contraction_for_baryons);
      write(xml, "max_moms_in_contraction_for_genprops",
	    param.max_moms_in_contraction_for_genprops);
      write(xml, "max_tslices_in_contraction_for_genprops",
	    param.max_tslices_in_contraction_for_genprops);
      write(xml, "zero_values_for_outside_t_slices", param.zero_values_for_outside_t_slices);
      write(xml, "flavor_to_mass", param.flavor_to_mass);
      write(xml, "flavor_to_prop", param.flavor_to_prop);
      write(xml, "t_origin", param.t_origin);
      write(xml, "mesons", param.meson_files);
      write(xml, "baryons", param.baryon_files);
      write(xml, "props", param.prop_files);
      write(xml, "genprops", param.genprop_files);
      write(xml, "discos", param.disco_files);
      write(xml, "Nt_forward", param.Nt_forward);
      write(xml, "max_invert_cache_items", param.max_invert_cache_items);
      write(xml, "ensemble", param.ensemble);
      write(xml, "testing", param.testing);
      xml << param.link_smearing.xml;

      pop(xml);
    }

    //! Read named objects
    void read(XMLReader& xml, const std::string& path,
	      InlineCorrSuperbEnv::Params::NamedObject_t& input)
    {
      XMLReader inputtop(xml, path);

      read(inputtop, "gauge_id", input.gauge_id);
      read(inputtop, "colorvec_files", input.colorvec_files);
      read(inputtop, "corr_file", input.corr_file);
      read(inputtop, "corr_graph_file", input.corr_graph_file);
    }

    //! Write named objects
    void write(XMLWriter& xml, const std::string& path,
	       const InlineCorrSuperbEnv::Params::NamedObject_t& input)
    {
      push(xml, path);

      write(xml, "gauge_id", input.gauge_id);
      write(xml, "colorvec_files", input.colorvec_files);
      write(xml, "corr_file", input.corr_file);
      write(xml, "corr_graph_file", input.corr_graph_file);

      pop(xml);
    }

    // Writer for input parameters
    void write(XMLWriter& xml, const std::string& path, const InlineCorrSuperbEnv::Params& param)
    {
      param.writeXML(xml, path);
    }
  }

  namespace InlineCorrSuperbEnv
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

    const std::string name = "CORR_SUPERB";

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

    struct ColorvecCache {
      const int max_invert_cache_items;	   // max tslices entries
      int num_vecs;			   // max vecs
      std::vector<int> from_pos_to_tslice; // from position in v to tslice
      std::vector<int> hits;		   // number of hist in each position
      std::vector<unsigned int> in_use;	   // whether the position is in use
      SB::Tensor<Nd + 3, SB::ComplexD> v;  // cache of colorvecs
    };

    /// Return the distillation vectors on a time-slice
    /// \param colorvecCache: cache of distillation vectors
    /// \param colrovecSto:  distillation vectors storage
    /// \param u: unsmeared links (for computing distillation vector on the fly)
    /// \param tslice: the timeslice of the distillation of vectors to return
    /// \param num_vecs: the first distillation vectors to return
    /// NOTE: the function caches requested distillation vectors to avoid recomputing them

    inline SB::Tensor<Nd + 3, SB::ComplexD> get_colorvec(ColorvecCache& colorvecCache,
							 const SB::ColorvecsStorage& colorvecsSto,
							 const multi1d<LatticeColorMatrix>& u,
							 int tslice, int num_vecs)
    {
      // Invalidate the whole cache if the number of vectors is different
      if (colorvecCache.num_vecs < num_vecs)
      {
	colorvecCache.from_pos_to_tslice.resize(0);
	colorvecCache.hits.resize(0);
	colorvecCache.in_use.resize(0);
	colorvecCache.v = SB::Tensor<Nd + 3, SB::ComplexD>();
      }

      // Initialize the cache if it is empty
      if (colorvecCache.from_pos_to_tslice.size() == 0)
      {
	colorvecCache.num_vecs = num_vecs;
	const auto order = "cxyztXn";
	colorvecCache.v = SB::Tensor<Nd + 3, SB::ComplexD>(
	  order,
	  SB::latticeSize<Nd + 3>(
	    order, {{'t', colorvecCache.max_invert_cache_items}, {'n', colorvecCache.num_vecs}}),
	  SB::OnDefaultDevice);
      }

      // Look for the tslice
      for (std::size_t i = 0; i < colorvecCache.from_pos_to_tslice.size(); ++i)
      {
	if (colorvecCache.from_pos_to_tslice.at(i) == tslice)
	{
	  colorvecCache.hits.at(i)++;
	  colorvecCache.in_use.at(i)++;
	  return colorvecCache.v.kvslice_from_size({{'t', (int)i}}, {{'t', 1}, {'n', num_vecs}});
	}
      }

      // Look for the entry with less hits or add a new entry
      std::size_t pos_with_less_hits = 0;
      if (colorvecCache.from_pos_to_tslice.size() >= colorvecCache.max_invert_cache_items)
      {
	for (std::size_t i = 1; i < colorvecCache.hits.size(); ++i)
	{
	  if (colorvecCache.in_use.at(i) == 0 &&
	      colorvecCache.hits.at(pos_with_less_hits) > colorvecCache.hits.at(i))
	    pos_with_less_hits = i;
	}
	if (colorvecCache.in_use.at(pos_with_less_hits) > 0)
	  throw std::runtime_error("get_colorvec: too small number of entries");
      }
      else
      {
	pos_with_less_hits = colorvecCache.from_pos_to_tslice.size();
	colorvecCache.from_pos_to_tslice.push_back(-1);
	colorvecCache.hits.push_back(0);
	colorvecCache.in_use.push_back(0);
      }

      // Fill the selected entry with the colorvec
      colorvecCache.from_pos_to_tslice.at(pos_with_less_hits) = tslice;
      colorvecCache.hits.at(pos_with_less_hits) = 0;
      colorvecCache.in_use.at(pos_with_less_hits)++;
      const auto decay_dir = 3;
      const auto colorvec = SB::getColorvecs<SB::Complex>(colorvecsSto, u, decay_dir, tslice, 1,
							  colorvecCache.num_vecs, SB::none);
      colorvec.copyTo(
	colorvecCache.v.kvslice_from_size({{'t', (int)pos_with_less_hits}}, {{'t', 1}}));
      return colorvecCache.v.kvslice_from_size({{'t', (int)pos_with_less_hits}},
					       {{'t', 1}, {'n', num_vecs}});
    }

    /// Pre-compute distillation vectors on the requested time-slices if needed
    /// \param colorvecCache: cache of distillation vectors
    /// \param colrovecSto:  distillation vectors storage
    /// \param u: unsmeared links (for computing distillation vector on the fly)
    /// \param tslices: the timeslices of the distillation of vectors to return
    /// \param num_vecs: the first distillation vectors to return
    /// NOTE: the function caches requested distillation vectors to avoid recomputing them

    inline void prefetch_colorvec(ColorvecCache& colorvecCache,
				  const SB::ColorvecsStorage& colorvecsSto,
				  const multi1d<LatticeColorMatrix>& u, std::vector<int> tslices,
				  int num_vecs)
    {
      const auto decay_dir = 3;
      const int Lt = Layout::lattSize()[decay_dir];

      // Invalidate the whole cache if the number of vectors is different
      if (colorvecCache.num_vecs < num_vecs)
      {
	colorvecCache.from_pos_to_tslice.resize(0);
	colorvecCache.hits.resize(0);
	colorvecCache.in_use.resize(0);
	colorvecCache.v = SB::Tensor<Nd + 3, SB::ComplexD>();
      }

      // Initialize the cache if it is empty
      if (colorvecCache.from_pos_to_tslice.size() == 0)
      {
	colorvecCache.num_vecs = num_vecs;
	const auto order = "cxyztXn";
	colorvecCache.v = SB::Tensor<Nd + 3, SB::ComplexD>(
	  order,
	  SB::latticeSize<Nd + 3>(
	    order, {{'t', colorvecCache.max_invert_cache_items}, {'n', colorvecCache.num_vecs}}),
	  SB::OnDefaultDevice);
      }

      // Look for the tslices not present on the cache and sort them
      std::vector<int> new_tslices;
      for (const auto tslice : tslices)
      {
	if (std::find(colorvecCache.from_pos_to_tslice.begin(),
		      colorvecCache.from_pos_to_tslice.end(),
		      tslice) == colorvecCache.from_pos_to_tslice.end())
	{
	  new_tslices.push_back(tslice);
	}
      }
      std::sort(new_tslices.begin(), new_tslices.end());
      new_tslices.erase(std::unique(new_tslices.begin(), new_tslices.end()), new_tslices.end());

      // Look for consecutive sequences of time-slices and compute them all at once
      for (auto it = new_tslices.begin(); it != new_tslices.end();)
      {
	// Look for consecutive time-slices
	int num_tslices = 1;
	for (auto it0 = it + 1;
	     it0 != new_tslices.end() && *it0 == SB::normalize_coor(*it + num_tslices, Lt);
	     ++it0, ++num_tslices)
	  ;

	// Compute them
	const auto colorvec = SB::getColorvecs<SB::Complex>(
	  colorvecsSto, u, decay_dir, *it, num_tslices, colorvecCache.num_vecs, SB::none);

	for (int t = 0; t < num_tslices; ++t, ++it)
	{
	  // Look for the entry with less hits or add a new entry
	  std::size_t pos_with_less_hits = 0;
	  if (colorvecCache.from_pos_to_tslice.size() >= colorvecCache.max_invert_cache_items)
	  {
	    for (std::size_t i = 1; i < colorvecCache.hits.size(); ++i)
	    {
	      if (colorvecCache.in_use.at(i) == 0 &&
		  colorvecCache.hits.at(pos_with_less_hits) > colorvecCache.hits.at(i))
		pos_with_less_hits = i;
	    }
	    if (colorvecCache.in_use.at(pos_with_less_hits) > 0)
	      throw std::runtime_error("prefetch_colorvec: too small number of entries");
	  }
	  else
	  {
	    pos_with_less_hits = colorvecCache.from_pos_to_tslice.size();
	    colorvecCache.from_pos_to_tslice.push_back(-1);
	    colorvecCache.hits.push_back(0);
	    colorvecCache.in_use.push_back(0);
	  }

	  // Fill the selected entry with the colorvec
	  colorvecCache.from_pos_to_tslice.at(pos_with_less_hits) = *it;
	  colorvecCache.hits.at(pos_with_less_hits) = 0;
	  colorvecCache.in_use.at(pos_with_less_hits) = 0;
	  colorvec.kvslice_from_size({{'t', t}}, {{'t', 1}})
	    .copyTo(
	      colorvecCache.v.kvslice_from_size({{'t', (int)pos_with_less_hits}}, {{'t', 1}}));
	}
      }
    }

    inline void release_from_colorvec_cache(ColorvecCache& colorvecCache, int tslice)
    {
      for (std::size_t i = 0; i < colorvecCache.from_pos_to_tslice.size(); ++i)
      {
	if (colorvecCache.from_pos_to_tslice.at(i) == tslice)
	{
	  if (colorvecCache.in_use.at(i) == 0)
	    throw std::runtime_error("release_from_colorvec_cache: tslice not in use");
	  colorvecCache.in_use.at(i)--;
	  return;
	}
      }
      throw std::runtime_error("release_from_colorvec_cache: invalid tslice");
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
			 const std::string& dist_labels, bool testing)
    {
      SB::Tracker _t("generate mesons");
      QDPIO::cout << "reading/generating mesons..." << std::endl;

      // Check input
      if (meson_keys.size() != perms.size())
	throw std::runtime_error("invalid input");
      if (ev_from.size() != 2 || ev_size.size() != 2)
	throw std::runtime_error("invalid input");
      if (superbblas::getDebugLevel() > 0)
      {
	for (const auto& it : perms)
	{
	  if (it.size() != 2)
	    throw std::runtime_error("invalid input");
	  for (const auto& i : it)
	    if (i < 0 || i >= 2)
	      throw std::runtime_error("invalid input");
	}
      }

      const int num_vecs = std::max(ev_from.at(0) + ev_size.at(0), ev_from.at(1) + ev_size.at(1));

      // Create output tensor
      SBN::Tensor mesons = SBN::create_tensor_with_local_components(
	{ev_size.at(0), ev_size.at(1), -(int)meson_keys.size()}, "vwi", dist_labels,
	SBN::Options::Alloc::Device, 0, 0, SBN::Options::IsEg::False, {}, get_global_comm());
      const auto first_local_meson = SBN::get_local_srange(mesons).at(0).at('i');

      // Try to get the mesons from the storage and annotate the missing keys
      std::vector<std::tuple<Hadron::KeyMesonElementalOperator_t, SBN::Coor, int>>
	local_missing_mesons;
      {
	local_missing_mesons.reserve(meson_keys.size());
	const auto& local_mesons =
	  SBN::slice_kv(SBN::get_local_tensor(mesons), {{'i', first_local_meson}},
			{{'i', (int)meson_keys.size()}});
	Hadron::ValMesonElementalOperator_t val;
	for (std::size_t i = 0; i < meson_keys.size(); ++i)
	{
	  const auto& key = meson_keys.at(i);
	  const auto& p = perms.at(i);
	  if (do_conj.at(i))
	    throw std::runtime_error("unsupported case");
	  if (db.get(key, val) != 0)
	  {
	    // We can't miss keys when testing
	    if (testing)
	    {
	      throw std::runtime_error(std::string("doing testing and missing meson: ") +
				       ::SB::getXML(key));
	    }

	    // Record missing meson
	    local_missing_mesons.push_back({key, p, first_local_meson + i});
	  }
	  else
	  {
	    if (val.op.size1() < num_vecs || val.op.size2() < num_vecs)
	      throw std::runtime_error("got a meson with insufficient number of vectors");
	    auto ti = SBN::toTensor(val.op, "vw");
	    ti = Hadron::detail::apply_vertex_perm(ti, p, "vw");
	    ti = SBN::slice_kv(ti, //
			       {{'v', ev_from.at(0)}, {'w', ev_from.at(0)}},
			       {{'v', ev_size.at(1)}, {'w', ev_size.at(1)}});
	    SBN::copyTo(ti, SBN::slice_kv(local_mesons, {{'i', i}}, {{'i', 1}}));

	    // If testing, also record it as a missing meson
	    if (testing)
	      local_missing_mesons.push_back({key, p, first_local_meson + i});
	  }
	}
      }

      // If testing, save the output tensor and set it to zero
      SBN::Tensor true_mesons;
      if (testing)
      {
	true_mesons = mesons;
	mesons = SBN::like_this(mesons);
      }

      // Recompile for each missing time slice, the phases, momenta, and displacement to compute
      using displacement_t = std::vector<int>;
      using tslice_left_right_phases = std::tuple<int, SB::Coor<3>, SB::Coor<3>>;
      using momenta_displacements_indices = std::tuple<
	Hadron::detail::unordered_map<SB::Coor<3>, int>,
	Hadron::detail::unordered_map<displacement_t, int>,
	Hadron::detail::unordered_multimap<std::array<int, 2>, std::tuple<SBN::Coor, int>>>;
      Hadron::detail::unordered_map<tslice_left_right_phases, momenta_displacements_indices>
	from_tslice_left_right_phases_to_momenta_displacement;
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
      for (const auto& missing_mesons_in_some_process :
	   SBN::gather(local_missing_mesons, SB::detail::getDefaultComm()))
      {
	for (const auto& [meson_key, perm, index] : missing_mesons_in_some_process)
	{
	  const auto& k = tslice_left_right_phases{
	    meson_key.t_slice, ADATIO::detail::toCoor(meson_key.phasing_sink),
	    ADATIO::detail::toCoor(meson_key.phasing_source)};
	  if (from_tslice_left_right_phases_to_momenta_displacement.count(k) == 0)
	    missing_tslices.push_back(meson_key.t_slice);
	  auto& v = from_tslice_left_right_phases_to_momenta_displacement[k];
	  auto mom_index = get_index(std::get<0>(v), ADATIO::detail::toCoor(meson_key.mom));
	  auto disp_index = get_index(std::get<1>(v), meson_key.displacement);
	  std::get<2>(v).insert({{mom_index, disp_index}, {perm, index}});
	}
      }

      prefetch_colorvec(colorvecCache, colorvecsSto, u, missing_tslices, num_vecs);
      for (const auto& it : from_tslice_left_right_phases_to_momenta_displacement)
      {
	const auto& [t_source, left_phase, right_phase] = it.first;
	const auto& moms = get_vector(std::get<0>(it.second));
	const auto& disps = get_vector(std::get<1>(it.second));
	const auto& mom_disp_to_index = std::get<2>(it.second);

	// Get num_vecs colorvecs on time-slice t_source
	const int decay_dir = 3;
	SB::Tensor<Nd + 3, SB::Complex> source_colorvec =
	  get_colorvec(colorvecCache, colorvecsSto, u, t_source, num_vecs);

	// Callback
	const auto call = [&](SB::Tensor<4, SB::ComplexD> tensor, int disp, int first_tslice,
			      int first_mom) {
	  if (tensor.kvdim().at('m') != 1 || tensor.kvdim().at('t') != 1)
	    throw std::runtime_error("wtf");
	  auto range = mom_disp_to_index.equal_range({first_mom, disp});
	  for (auto it = range.first; it != range.second; ++it)
	  {
	    const auto& [p, index] = it->second;
	    auto ti = SBN::relabel(toTensor(tensor), {{'i', 'w'}, {'j', 'v'}});
	    ti = Hadron::detail::apply_vertex_perm(ti, p, "vw");
	    ti = SBN::slice_kv(ti, //
			       {{'v', ev_from.at(0)}, {'w', ev_from.at(1)}},
			       {{'v', ev_size.at(0)}, {'w', ev_size.at(1)}});
	    SBN::copyTo(ti, SBN::slice_kv(mesons, {{'i', index}}, {{'i', 1}}));
	  }
	};

	// Do the contractions
	const bool use_derivP = true;
	SB::doMomDisp_contractions<Nd + 3, SB::ComplexD>(
	  u_smr, source_colorvec.make_sure<SB::ComplexD>(), left_phase, right_phase, moms, t_source,
	  disps, use_derivP, call, SB::none, SB::OnDefaultDevice, SB::OnEveryone,
	  0 /* max_tslices_in_contraction==0 means to do all */, 1 /* max_moms_in_contraction */);

	release_from_colorvec_cache(colorvecCache, t_source);
      }

      // If testing, make sure that recomputed mesons are similar to the ones got from storage
      if (testing)
      {
	for (int i = 0, n = SBN::get_kv_size(mesons).at('i'); i < n; ++i)
	{
	  const auto e_i = SBN::slice_kv(mesons, {{'i', i}}, {{'i', 1}});
	  const auto true_e_i = SBN::slice_kv(true_mesons, {{'i', i}}, {{'i', 1}});
	  auto diff = SBN::clone(e_i);
	  SBN::addTo(SBN::scale(true_e_i, -1), diff);
	  if (SBN::frob(true_e_i) * 1e-5 < SBN::frob(diff))
	    throw std::runtime_error("mesons not passing test");
	}
      }

      QDPIO::cout << "reading/generating mesons took " << _t.stopAndGetElapsedTime() << " s"
		  << std::endl;

      return SBN::get_local_tensor_tight(mesons);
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
	SBN::concat(ev_size, {-(int)baryon_keys.size()}), "vwxi", dist_labels,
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
					max_vecs, SB::none, SB::OnDefaultDevice, SB::OnMaster);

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

    using mass_phase_tsource_slices_spin_ev_from_size_conj_tensor =
      std::tuple<std::string, SB::Coor<3>, int, int, int, int, int, int, int, bool,
		 SB::Tensor<Nd + 5, SB::Complex>>;
    using Cache =
      std::vector<std::pair<int, mass_phase_tsource_slices_spin_ev_from_size_conj_tensor>>;

    /// Reserve space in the cache for a new element
    /// \param cache: cache
    /// \param max_invert_cache_items: maximum number of elements in the cache

    void make_space_to_add_entry_in_cache(Cache& cache, std::size_t max_invert_cache_items,
					  const std::string& mass_label, const SB::Coor<3>& phase,
					  int t_source, int first_tslice, int num_tslices,
					  int spin_from, int spin_size, bool conj, int ev_from,
					  int ev_size)
    {
      if (max_invert_cache_items <= 1)
      {
	cache.resize(0);
	return;
      }

      for (std::size_t cache_idx = 0; cache_idx < cache.size(); cache_idx++)
      {
	const auto& [cache_mass_label, cache_phase, cache_tsource, cache_first_tslice,
		     cache_num_slices, cache_spin_from, cache_spin_size, cache_ev_from,
		     cache_ev_size, cache_conj, t] = cache.at(cache_idx).second;
	if (cache_mass_label == mass_label && cache_phase == phase && cache_tsource == t_source &&
	    cache_conj == conj &&
	    intersection_is_nonempty(cache_spin_from, cache_spin_size, spin_from, spin_size, Ns) &&
	    intersection_is_nonempty(cache_ev_from, cache_ev_size, ev_from, ev_size))
	{
	  std::swap(cache.at(cache_idx), cache.back());
	  cache.pop_back();
	  return;
	}
      }

      while (cache.size() + 1 > max_invert_cache_items)
      {
	std::size_t index = 0;
	for (std::size_t i = 1; i < cache.size(); ++i)
	  if (cache.at(i).first > cache.at(index).first)
	    index = i;
	std::swap(cache.at(index), cache.back());
	cache.pop_back();
      }
    }

    /// Find an element into the cache of inverted distillation vectors
    /// \param cache: cache
    /// \param mass_label: mass label
    /// \param t_source: time source to invert
    /// \param first_tslice: first time-slice to store
    /// \param num_tslices: number of time-slices stored
    /// \param spin_from: first spin inverted
    /// \param spin_size: number of spins inverted
    /// \param conj: whether \gamma_5 was applied
    /// \param ev_from: index of the first distillation vector inverted
    /// \param ev_size: number of distillation vectors inverted
    /// \param Lt: lattice time extend

    SB::Tensor<Nd + 5, SB::Complex> find_entry_in_cache(Cache& cache, const std::string& mass_label,
							const SB::Coor<3>& phase, int t_source,
							int first_tslice, int num_tslices,
							int spin_from, int spin_size, bool conj,
							int ev_from, int ev_size, int Lt)
    {
      for (std::size_t cache_idx = 0; cache_idx < cache.size(); cache_idx++)
      {
	const auto& [cache_mass_label, cache_phase, cache_tsource, cache_first_tslice,
		     cache_num_slices, cache_spin_from, cache_spin_size, cache_ev_from,
		     cache_ev_size, cache_conj, t] = cache.at(cache_idx).second;
	const auto norm_first_tslice = SB::normalize_coor(first_tslice - cache_first_tslice, Lt);
	if (cache_mass_label == mass_label && cache_phase == phase && cache_tsource == t_source &&
	    norm_first_tslice < cache_num_slices &&
	    cache_num_slices >= norm_first_tslice + num_tslices && cache_conj == conj &&
	    cache_spin_from <= spin_from &&
	    cache_spin_from + cache_spin_size >= spin_from + spin_size &&
	    cache_ev_from <= ev_from && cache_ev_from + cache_ev_size >= ev_from + ev_size)
	{
	  for (auto& it : cache)
	    it.first++;
	  cache.at(cache_idx).first = 0;
	  return t.kvslice_from_size({{'t', norm_first_tslice},
				      {'s', spin_from - cache_spin_from},
				      {'n', ev_from - cache_ev_from}},
				     {{'t', num_tslices}, {'s', spin_size}, {'n', ev_size}});
	}
      }

      // Report the cache entry that is missing
      QDPIO::cout << "Cache miss for inversion: mass_label=" << mass_label << " phase=("
		  << phase[0] << "," << phase[1] << "," << phase[2] << ")"
		  << " t_source=" << t_source << " first_tslice=" << first_tslice
		  << " num_tslices=" << num_tslices << " spin_from=" << spin_from
		  << " spin_size=" << spin_size << " conj=" << (conj ? "yes" : "no")
		  << " ev_from=" << ev_from << " ev_size=" << ev_size << std::endl;

      return {};
    }

    /// Find an element into the cache of inverted distillation vectors
    /// \param cache: cache
    /// \param max_invert_cache_items: maximum number of elements in the cache
    /// \param mass_label: mass label
    /// \param t_source: time source to invert
    /// \param first_tslice: first time-slice to store
    /// \param num_tslices: number of time-slices stored
    /// \param spin_from: first spin inverted
    /// \param spin_size: number of spins inverted
    /// \param conj: whether \gamma_5 was applied
    /// \param ev_from: index of the first distillation vector inverted
    /// \param ev_size: number of distillation vectors inverted
    /// \param tensor: inverted distillation vectors

    void insert_entry_in_cache(Cache& cache, std::size_t max_invert_cache_items,
			       const std::string& mass_label, const SB::Coor<3>& phase,
			       int t_source, int first_tslice, int num_tslices, int spin_from,
			       int spin_size, bool conj, int ev_from, int ev_size,
			       SB::Tensor<Nd + 5, SB::Complex> tensor)
    {
      make_space_to_add_entry_in_cache(cache, max_invert_cache_items, mass_label, phase, t_source,
				       first_tslice, num_tslices, spin_from, spin_size, conj,
				       ev_from, ev_size);
      for (auto& it : cache)
	it.first++;
      if (max_invert_cache_items > 0)
      {
	cache.push_back({0, mass_phase_tsource_slices_spin_ev_from_size_conj_tensor{
			      mass_label, phase, t_source, first_tslice, num_tslices, spin_from,
			      spin_size, ev_from, ev_size, conj, tensor}});
      }
    }

    /// Return the smallest periodic window of time slices that contains the oriented interval
    /// from t_source to t_sink and also all the given time slices
    /// \param t_source: first time-slice of the interval
    /// \param t_sink: last time-slice of the interval
    /// \param t_slices: extra time slices to cover
    /// \param Lt: lattice time extent
    /// \return: pair of the first time-slice and the number of time slices in the window

    std::pair<int, int> get_tslice_window_covering(int t_source, int t_sink,
						    const std::vector<int>& t_slices, int Lt)
    {
      // Offsets relative to t_source of the end of the interval, the slices outside of
      // the interval, and the next t_source
      const int L0 = SB::normalize_coor(t_sink - t_source, Lt);
      std::vector<int> offsets{L0, Lt};
      for (int t : t_slices)
      {
	const int o = SB::normalize_coor(t - t_source, Lt);
	if (o > L0)
	  offsets.push_back(o);
      }
      std::sort(offsets.begin(), offsets.end());

      // Leave out the largest gap between consecutive offsets
      std::size_t j = 0;
      for (std::size_t i = 1; i + 1 < offsets.size(); ++i)
	if (offsets[i + 1] - offsets[i] > offsets[j + 1] - offsets[j])
	  j = i;
      const int first_tslice = SB::normalize_coor(t_source + offsets[j + 1], Lt);
      const int num_tslices = Lt - (offsets[j + 1] - offsets[j]) + 1;
      return {first_tslice, num_tslices};
    }

    /// Return the props
    /// \param db: prop storage
    /// \param colorvecsSto: colorvec storage
    /// \param u: original gauge field
    /// \param get_prop: get solver from mass label
    /// \param prop_keys: list of props keys
    /// \param max_rhs: maximum RHS to solve at once
    /// \param cache: inversions cache
    /// \param perms: list of permutations, one for each prop key
    /// \param do_conj: list of whether to conjugate the prop, one for each prop key
    /// \param ev_from: first eigenvector to return for "vwx"
    /// \param ev_size: number of eigenvectors to return for "vwx"
    /// \param dist_labels: dimensions to be distributed, some of "vwxi"
    /// \param alloc: allocation for the returned tensor

    inline SBN::Tensor
    get_prop_elementals(const ADATIO::StorageProp4& db, const SB::ColorvecsStorage& colorvecsSto,
			ColorvecCache& colorvecCache, const multi1d<LatticeColorMatrix>& u,
			const std::function<SB::ChimeraSolver(std::string)>& get_prop, int max_rhs,
			Cache& cache, const int max_invert_cache_items,
			const std::vector<Hadron::KeyProp4ElementalOperator_t>& prop_keys,
			const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
			const SBN::Coor& ev_from, const SBN::Coor& ev_size,
			const std::string& dist_labels, bool testing)
    {
      SB::Tracker _t("generate props");
      QDPIO::cout << "reading/generating props..." << std::endl;

      if (prop_keys.size() != perms.size() || prop_keys.size() != do_conj.size())
	throw std::runtime_error("invalid input");
      if (ev_from.size() != 4 || ev_size.size() != 4)
	throw std::runtime_error("invalid input");
      if (SBN::detail::get_debug_level() > 0)
      {
	for (const auto& it : perms)
	{
	  if (it != SBN::Coor{0, 1, 2, 3} && it != SBN::Coor{1, 0, 3, 2})
	    throw std::runtime_error("invalid input");
	}
      }

      const int num_vecs = std::max(ev_from.at(0) + ev_size.at(0), ev_from.at(1) + ev_size.at(1));
      if (max_rhs == 0)
	max_rhs = num_vecs;

      // This object is in the DR basis; create matrices to convert it to DP
      const auto& dr_left_global =
	SBN::slice_kv(Hadron::detail::adjForSpins(Hadron::detail::getDiracToDRMat(
			SBN::Options::Distribution::Replicated, get_global_comm())), //
		      {{'s', ev_from.at(2)}}, {{'s', ev_size.at(2)}});
      const auto& dr_left = SBN::get_local_tensor(dr_left_global);
      const auto& dr_right = SBN::slice_kv(Hadron::detail::getDiracToDRMat(),
					   {{'S', ev_from.at(3)}}, {{'S', ev_size.at(3)}});

      // Create matrices to convert it to DP and with pre/post applying \gamma_5
      const auto dr_g5_left_global = Hadron::detail::contractSpins(
	dr_left_global,
	Hadron::detail::chromaGamma5(SBN::Options::Distribution::Replicated, get_global_comm()));
      const auto& dr_g5_left = SBN::get_local_tensor(dr_g5_left_global);
      const auto dr_g5_right =
	Hadron::detail::contractSpins(Hadron::detail::chromaGamma5(), dr_right);

      // Create chroma versions of dr_right and dr_g5_right
      auto dr_right_chroma = SB::Tensor<2, SB::Complex>("Ss", {{Ns, ev_size.at(3)}}, SB::OnHost,
							SB::OnEveryoneReplicated);
      SBN::copyTo(SBN::relabel(dr_right, {{'S', 's'}, {'s', 'S'}}),
		  SBN::get_local_tensor(toTensor(dr_right_chroma, false /* don't copy */)));
      auto dr_g5_right_chroma = SB::Tensor<2, SB::Complex>("Ss", {{Ns, ev_size.at(3)}}, SB::OnHost,
							   SB::OnEveryoneReplicated);
      SBN::copyTo(SBN::relabel(dr_g5_right, {{'S', 's'}, {'s', 'S'}}),
		  SBN::get_local_tensor(toTensor(dr_g5_right_chroma, false /* don't copy */)));

      // Create output tensor
      SBN::Tensor props = SBN::create_tensor_with_local_components(
	SBN::concat(ev_size, {-(int)prop_keys.size()}), "vwrsi", dist_labels,
	SBN::Options::Alloc::Device, 0, 0, SBN::Options::IsEg::False, {}, get_global_comm());

      // Try to get the mesons from the storage and annotate the missing keys
      std::vector<std::tuple<Hadron::KeyProp4ElementalOperator_t, bool, int>> local_missing_props;
      {
	local_missing_props.reserve(prop_keys.size());
	const auto first_local_prop = SBN::get_local_srange(props).at(0).at('i');
	const auto& local_props = //
	  SBN::relabel(		  //
	    SBN::slice_kv(	  //
	      SBN::get_local_tensor(props), {{'i', first_local_prop}},
	      {{'i', (int)prop_keys.size()}}),
	    {{'r', 's'}, {'s', 'S'}});
	Hadron::ValProp4ElementalOperator_t val;
	const auto record_missing_key = [&](Hadron::KeyProp4ElementalOperator_t key, bool this_conj,
					    bool is_swap, int local_index) {
	  // Don't record requiring doing sink-source swapping, just whether to apply \gamma_5
	  if (is_swap)
	  {
	    std::swap(key.t_slice, key.t_source);
	    key.phasing_sink = -key.phasing_sink;
	    std::swap(key.phasing_source, key.phasing_sink);
	    key.phasing_sink = -key.phasing_sink;
	    is_swap = !is_swap;
	    this_conj = !this_conj;
	  }

	  // Record missing prop
	  local_missing_props.push_back({key, this_conj, first_local_prop + local_index});
	};
	for (std::size_t i = 0; i < prop_keys.size(); ++i)
	{
	  const auto& prop_i = SBN::slice_kv(local_props, {{'i', i}}, {{'i', 1}});
	  if (!has_local_support(prop_i))
	    continue;
	  auto key = prop_keys.at(i);
	  bool is_swap = (perms.at(i) != SBN::Coor{0, 1, 2, 3});
	  bool this_conj = do_conj.at(i);
	  bool gotit = false;
	  for (int attempt = 0; attempt < 2; ++attempt)
	  {
	    if (db.get(key, val) == 0)
	    {
	      gotit = true;
	      break;
	    }
	    if (attempt == 0)
	    {
	      // If it fails, try reversing sink and source
	      std::swap(key.t_slice, key.t_source);
	      key.phasing_sink = -key.phasing_sink;
	      std::swap(key.phasing_source, key.phasing_sink);
	      key.phasing_sink = -key.phasing_sink;
	      is_swap = !is_swap;
	      this_conj = !this_conj;
	    }
	    else
	    {
	      // We can't miss keys when testing
	      if (testing)
	      {
		throw std::runtime_error(std::string("doing testing and missing prop: ") +
					 ::SB::getXML(key));
	      }

	      // Record missing prop
	      record_missing_key(key, this_conj, is_swap, i);
	      break;
	    }
	  }
	  if (gotit)
	  {
	    if (val.op.size3() < num_vecs || val.op.size4() < num_vecs)
	    {
	      throw std::runtime_error("got a propagator with insufficient number of vectors");
	    }
	    // If sink and source are swapped, then conjugate and apply \gamma_5 left and right:
	    // V_t0' D^{-1} V_t1 =
	    //          [(V_t0' D^{-1} V_t1)']' =
	    //          [V_t1' D^{-\dagger} V_t0]' =
	    //          [\g_5 V_t1' D^{-1} V_t0 \g_5]' =
	    //          \g_5 [V_t1' D^{-1} V_t0]' \g_5
	    const auto& ti0 = SBN::toTensor(val.op, is_swap ? "wvSs" : "vwsS");
	    auto ti = SBN::slice_kv(is_swap ? SBN::conj(ti0) : ti0, //
				    {{'v', ev_from.at(0)}, {'w', ev_from.at(1)}},
				    {{'v', ev_size.at(0)}, {'w', ev_size.at(1)}});

	    // If the propagator is conjugated, then applied \gamma_5 left and right
	    // NOTE: \g_5 (V' D^{-1} V) \g_5 = V' \g_5 D^{-1} \g_5 V = V' D^{-\dagger} V
	    // NOTE: colorvec function gamma5Herm also adjoint the matrix; we do that just above
	    if (this_conj)
	    {
	      ti = Hadron::detail::contractSpins(Hadron::detail::contractSpins(dr_g5_left, ti),
						 dr_g5_right);
	    }
	    else
	    {
	      ti =
		Hadron::detail::contractSpins(Hadron::detail::contractSpins(dr_left, ti), dr_right);
	    }

	    SBN::copyTo(ti, prop_i);

	    // If testing, also record it as a missing meson
	    if (testing)
	      record_missing_key(key, this_conj, is_swap, i);
	  }
	}
      }

      // If testing, save the output tensor and set it to zero
      SBN::Tensor true_props;
      if (testing)
      {
	true_props = props;
	props = SBN::like_this(props);
      }

      // Recompile for each missing time slice, the phases, momenta, and displacement to compute
      using mass_tsource_source_sink_phases_conj =
	std::tuple<std::string, int, SB::Coor<3>, SB::Coor<3>, bool>;
      using tsink_vs_indices_t = Hadron::detail::unordered_multimap<int, int>;
      Hadron::detail::unordered_map<mass_tsource_source_sink_phases_conj, tsink_vs_indices_t>
	from_mass_tsource_source_sink_phases_conj_to_tsink_and_indices;
      const auto get_keys = [=](const auto& map) {
	using T = typename std::remove_reference<decltype(map)>::type::key_type;
	std::set<T> r;
	for (const auto& it : map)
	  r.insert(it.first);
	return std::vector<T>(r.begin(), r.end());
      };
      for (const auto& missing_props_in_some_process :
	   SBN::gather(local_missing_props, SB::detail::getDefaultComm()))
      {
	for (const auto& [prop_key, do_conj, index] : missing_props_in_some_process)
	{
	  const auto& k = mass_tsource_source_sink_phases_conj{
	    prop_key.mass_label, prop_key.t_source, ADATIO::detail::toCoor(prop_key.phasing_source),
	    ADATIO::detail::toCoor(prop_key.phasing_sink), do_conj};
	  from_mass_tsource_source_sink_phases_conj_to_tsink_and_indices[k].insert(
	    {prop_key.t_slice, index});
	}
      }

      for (const auto& it : from_mass_tsource_source_sink_phases_conj_to_tsink_and_indices)
      {
	const auto& [mass_label_, t_source_, source_phase, sink_phase, do_conj_] = it.first;
	const auto& t_source = t_source_;
	const auto& mass_label = mass_label_;
	const auto& do_conj = do_conj_;
	const auto& from_tsink_to_indices = it.second;
	const auto& t_sinks = get_keys(from_tsink_to_indices);

	// Get num_vecs colorvecs on time-slice t_source
	const int decay_dir = 3;
	SB::Tensor<Nd + 3, SB::Complex> source_colorvec =
	  get_colorvec(colorvecCache, colorvecsSto, u, t_source, num_vecs);
	source_colorvec =
	  source_colorvec.kvslice_from_size({{'n', ev_from.at(1)}}, {{'n', ev_size.at(1)}});
	source_colorvec = SB::phaseColorvecs(source_colorvec, t_source, source_phase);

	// Get num_vecs colorvecs on time-slice t_sink
	SB::Tensor<Nd + 3, SB::Complex> sinks_colorvecs =
	  source_colorvec.like_this(SB::none, {{'n', ev_size.at(0)}, {'t', t_sinks.size()}});
	prefetch_colorvec(colorvecCache, colorvecsSto, u, t_sinks, num_vecs);
	for (int t_sink_index = 0; t_sink_index < t_sinks.size(); ++t_sink_index)
	{
	  SB::Tensor<Nd + 3, SB::Complex> sink_colorvec =
	    get_colorvec(colorvecCache, colorvecsSto, u, t_sinks.at(t_sink_index), num_vecs);
	  sink_colorvec =
	    sink_colorvec.kvslice_from_size({{'n', ev_from.at(0)}}, {{'n', ev_size.at(0)}});
	  SB::phaseColorvecs(sink_colorvec, t_sinks.at(t_sink_index), sink_phase)
	    .copyTo(sinks_colorvecs.kvslice_from_size({{'t', t_sink_index}}, {{'t', 1}}));
	  release_from_colorvec_cache(colorvecCache, t_sinks.at(t_sink_index));
	}
	sinks_colorvecs = sinks_colorvecs.rename_dims({{'n', 'N'}, {'t', 'T'}});

	// Function to contract with all sinks
	const int Lt = Layout::lattSize()[decay_dir];
	const auto contract_with_sink = [&](SB::Tensor<Nd + 5, SB::Complex> tensor,
					    int first_spin_src, int first_n) {
	  for (int t_sink_index = 0; t_sink_index < t_sinks.size(); ++t_sink_index)
	  {
	    const auto& r =
	      SB::contract<6>(
		sinks_colorvecs.kvslice_from_size({{'T', t_sink_index}}, {{'T', 1}}).conj(),
		tensor.kvslice_from_size(
		  {{'t', SB::normalize_coor(t_sinks.at(t_sink_index) - t_source, Lt)}}, {{'t', 1}}),
		"cXxyz")
		.rename_dims({{'s', 'S'}, {'S', 's'}});
	    const auto& ti = Hadron::detail::contractSpins(
	      !do_conj ? dr_left_global : dr_g5_left_global, toTensor(r));
	    auto range = from_tsink_to_indices.equal_range(t_sinks.at(t_sink_index));
	    for (auto it = range.first; it != range.second; ++it)
	    {
	      const auto& index = it->second;
	      auto tii = SBN::relabel(ti, {{'n', 'w'}, {'N', 'v'}, {'s', 'r'}, {'S', 's'}});
	      SBN::copyTo(tii, SBN::slice_kv(props,
					     {{'s', first_spin_src}, {'w', first_n}, {'i', index}},
					     {{'s', SBN::get_kv_size(tii).at('s')},
					      {'w', SBN::get_kv_size(tii).at('w')},
					      {'i', 1}}));
	    }
	  }
	};

	// Look into the cache
	int num_tslices = 0;
	for (const auto t_sink : t_sinks)
	  num_tslices = std::max(num_tslices, 1 + SB::normalize_coor(t_sink - t_source, Lt));
	auto cache_tensor = find_entry_in_cache(cache, mass_label, source_phase, t_source, t_source,
						num_tslices, ev_from.at(3), ev_size.at(3), do_conj,
						ev_from.at(1), ev_size.at(1), Lt);
	if (cache_tensor)
	{
	  contract_with_sink(cache_tensor, 0, 0);
	}
	else
	{
	  // Create the tensor for the cache
	  SB::Tensor<Nd + 5, SB::Complex> cache_tensor;
	  if (max_invert_cache_items > 0)
	  {
	    const auto order_out = "cSxyztXns";
	    make_space_to_add_entry_in_cache(
	      cache, max_invert_cache_items, mass_label, source_phase, t_source, t_source,
	      num_tslices, ev_from.at(3), ev_size.at(3), do_conj, ev_from.at(1), ev_size.at(1));
	    cache_tensor = SB::Tensor<Nd + 5, SB::Complex>(
	      order_out,
	      SB::latticeSize<Nd + 5>(
		order_out,
		{{'t', num_tslices}, {'S', Ns}, {'s', ev_size.at(3)}, {'n', ev_size.at(1)}}),
	      SB::OnDefaultDevice);
	  }

	  // Callback
	  const auto call = [&](SB::Tensor<Nd + 5, SB::Complex> tensor, int src_spin, int first_n) {
	    const auto tensor_from_tsource =
	      tensor.kvslice_from_size({{'t', t_source}}, {{'t', num_tslices}});
	    contract_with_sink(tensor_from_tsource, src_spin, first_n);
	    if (cache_tensor)
	    {
	      tensor_from_tsource.copyTo(cache_tensor.kvslice_from_size(
		{{'s', src_spin}, {'n', first_n}},
		{{'s', tensor.kvdim().at('s')}, {'n', tensor.kvdim().at('n')}}));
	    }
	  };

	  // Do the inversions
	  doInversion<SB::Complex>(get_prop(mass_label), source_colorvec, t_source,
				   !do_conj ? dr_right_chroma : dr_g5_right_chroma, max_rhs, call);

	  // Insert the solution into the cache
	  if (cache_tensor)
	  {
	    insert_entry_in_cache(cache, max_invert_cache_items, mass_label, source_phase, t_source,
				  t_source, num_tslices, ev_from.at(3), ev_size.at(3), do_conj,
				  ev_from.at(1), ev_size.at(1), cache_tensor);
	  }
	}

	release_from_colorvec_cache(colorvecCache, t_source);
      }

      // If testing, make sure that recomputed mesons are similar to the ones got from storage
      if (testing)
      {
	for (int i = 0, n = SBN::get_kv_size(props).at('i'); i < n; ++i)
	{
	  const auto e_i = SBN::slice_kv(props, {{'i', i}}, {{'i', 1}});
	  const auto true_e_i = SBN::slice_kv(true_props, {{'i', i}}, {{'i', 1}});
	  auto diff = SBN::clone(e_i);
	  SBN::addTo(SBN::scale(true_e_i, -1), diff);
	  if (SBN::frob(true_e_i) * 1e-5 < SBN::frob(diff))
	    throw std::runtime_error("props not passing test");
	}
      }

      QDPIO::cout << "reading/generating props took " << _t.stopAndGetElapsedTime() << " s"
		  << std::endl;

      return SBN::get_local_tensor_tight(props);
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
      const int max_invert_cache_items, bool zero_values_for_outside_t_slices, int max_moms_in_contraction,
      int max_tslices_in_contraction,
      const std::vector<Hadron::KeyGenProp4ElementalOperator_t>& genprop_keys,
      const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
      const SBN::Coor& ev_from, const SBN::Coor& ev_size, const std::string& dist_labels,
      bool testing)
    {
      SB::Tracker _t("generate genprops");
      QDPIO::cout << "reading/generating genprops..." << std::endl;

      if (genprop_keys.size() != perms.size() || genprop_keys.size() != do_conj.size())
	throw std::runtime_error("invalid input");
      if (ev_from.size() != 4 || ev_size.size() != 4)
	throw std::runtime_error("invalid input");
      if (SBN::detail::get_debug_level() > 0)
      {
	for (const auto& it : perms)
	{
	  if (it != SBN::Coor{0, 1, 2, 3} && it != SBN::Coor{1, 0, 3, 2})
	    throw std::runtime_error("invalid input");
	}
      }

      const int num_vecs = std::max(ev_from.at(0) + ev_size.at(0), ev_from.at(1) + ev_size.at(1));
      if (max_rhs == 0)
	max_rhs = num_vecs;

      // This object is in the DR basis; create matrices to convert it to DP
      const auto& dr_left_global =
	SBN::slice_kv(Hadron::detail::adjForSpins(Hadron::detail::getDiracToDRMat(
			SBN::Options::Distribution::Replicated, get_global_comm())), //
		      {{'s', ev_from.at(2)}}, {{'s', ev_size.at(2)}});
      const auto& dr_left = SBN::get_local_tensor(dr_left_global);
      const auto& dr_right = SBN::slice_kv(Hadron::detail::getDiracToDRMat(),
					   {{'S', ev_from.at(3)}}, {{'S', ev_size.at(3)}});

      // Create matrices to convert it to DP and with pre/post applying \gamma_5
      const auto dr_g5_left_global = Hadron::detail::contractSpins(
	dr_left_global,
	Hadron::detail::chromaGamma5(SBN::Options::Distribution::Replicated, get_global_comm()));
      const auto& dr_g5_left = SBN::get_local_tensor(dr_g5_left_global);

      // Create chroma versions of dr_right and dr_g5_left
      auto dr_right_chroma = SB::Tensor<2, SB::Complex>("Ss", {{Ns, ev_size.at(3)}}, SB::OnHost,
							SB::OnEveryoneReplicated);
      SBN::copyTo(SBN::relabel(dr_right, {{'S', 's'}, {'s', 'S'}}),
		  SBN::get_local_tensor(toTensor(dr_right_chroma, false /* don't copy */)));
      auto dr_g5_left_conj_chroma = SB::Tensor<2, SB::Complex>(
	"Ss", {{Ns, ev_size.at(2)}}, SB::OnHost, SB::OnEveryoneReplicated);
      SBN::copyTo(SBN::relabel(SBN::conj(dr_g5_left), {{'s', 's'}, {'S', 'S'}}),
		  SBN::get_local_tensor(toTensor(dr_g5_left_conj_chroma, false /* don't copy */)));

      const int decay_dir = 3;
      const int Lt = Layout::lattSize()[decay_dir];

      // Create output tensor
      SBN::Tensor genprops = SBN::create_tensor_with_local_components(
	SBN::concat(ev_size, {-(int)genprop_keys.size()}), "vwrsi", dist_labels,
	SBN::Options::Alloc::Device, 0, 0, SBN::Options::IsEg::False, {}, get_global_comm());

      // Set all genprops to zero as the default value for the keys with tslice outside of t_source and t_sink
      SBN::set_zero(genprops);

      // Try to get the mesons from the storage and annotate the missing keys
      std::vector<std::tuple<Hadron::KeyGenProp4ElementalOperator_t, int>> local_missing_genprops;
      {
	local_missing_genprops.reserve(genprop_keys.size());
	const auto first_local_genprop = SBN::get_local_srange(genprops).at(0).at('i');
	const auto& local_genprops = //
	  SBN::relabel(		     //
	    SBN::slice_kv(	     //
	      SBN::get_local_tensor(genprops), {{'i', first_local_genprop}},
	      {{'i', (int)genprop_keys.size()}}),
	    {{'r', 's'}, {'s', 'S'}});
	auto val = SBN::create_tensor({ev_size.at(0), ev_size.at(1), ENSEM::Ns, ENSEM::Ns}, "vwsS",
				      SBN::Options::Distribution::Local, SBN::Options::Alloc::Host);
	auto toCoor4 = [](const SBN::Coor& coor) {
	  if (coor.size() != 4)
	    throw std::runtime_error("wtf");
	  std::array<int, 4> r;
	  std::copy_n(coor.begin(), 4, r.begin());
	  return r;
	};
	for (std::size_t i = 0; i < genprop_keys.size(); ++i)
	{
	  const auto& genprop_i = SBN::slice_kv(local_genprops, {{'i', i}}, {{'i', 1}});
	  if (!has_local_support(genprop_i))
	    continue;

	  const auto& key = genprop_keys.at(i);
	  if (zero_values_for_outside_t_slices &&
	      SB::normalize_coor(key.t_slice - key.t_source, Lt) >
		SB::normalize_coor(key.t_sink - key.t_source, Lt))
	  {
	    continue;
	  }

	  bool is_swap = (perms.at(i) != SBN::Coor{0, 1, 2, 3});
	  bool this_conj = do_conj.at(i);
	  if (is_swap || this_conj)
	    throw std::runtime_error(
	      "get_genprop_elementals: unsupported permuting or conjugated genprops");
	  const auto& val_from =
	    toCoor4(SBN::get_coor(val.order, {{'v', ev_from.at(0)}, {'w', ev_from.at(1)}}, 0));
	  const auto& val_size = toCoor4(val.size);
	  const auto& val_order =
	    SBN::relabel(SBN::remap{{'v', 'N'}, {'w', 'n'}, {'s', 'q'}, {'S', 's'}}, val.order);
          bool reversed = false;
          int lookup_status = db.get(key, val_from, toCoor4(val.size), val_order, data(val));
          auto reverse_key = key;
          if (lookup_status != 0) {
            std::swap(reverse_key.t_source, reverse_key.t_sink);
            reverse_key.phasing_sink = -reverse_key.phasing_sink;
            std::swap(reverse_key.phasing_source, reverse_key.phasing_sink);
            reverse_key.phasing_sink = -reverse_key.phasing_sink;
            reverse_key.displacement = Hadron::detail::reverseDisp(key.displacement);
            reverse_key.mom = -key.mom;
            const auto reverse_order = SBN::relabel(
              SBN::remap{{'v','n'}, {'w','N'}, {'s','s'}, {'S','q'}}, val.order);
            lookup_status = db.get(reverse_key, val_from, toCoor4(val.size), reverse_order, data(val));
            reversed = lookup_status == 0;
          }
          if (lookup_status != 0)
	  {
	    // We can't miss keys when testing
	    if (testing)
	    {
	      throw std::runtime_error(std::string("doing testing and missing genprops: ") +
				       ::SB::getXML(key));
	    }

	    local_missing_genprops.push_back({key, first_local_genprop + i});
	  }
	  else
	  {
            auto ti = Hadron::detail::contractSpins(
              Hadron::detail::contractSpins(dr_left, val), dr_right);
            if (reversed) {
              const int eta[] = {1,-1,-1,-1,-1,-1,-1,1,-1,-1,-1,1,-1,1,1,1};
              ADAT::Array<int> lattice(Nd);
              for (int mu=0; mu<Nd; ++mu) lattice[mu] = Layout::lattSize()[mu];
              const auto phase = double(eta[key.g]) * Hadron::momPhase(
                Hadron::constructMom4d(reverse_key.mom),
                Hadron::dispMomMask(reverse_key.displacement), lattice);
              const auto left_g5 = Hadron::detail::contractSpins(dr_left,
                Hadron::detail::chromaGamma5());
              const auto right_g5 = Hadron::detail::contractSpins(
                Hadron::detail::chromaGamma5(), dr_right);
              ti = Hadron::detail::contractSpins(Hadron::detail::contractSpins(
                left_g5, SBN::scale(SBN::conj(val), phase)), right_g5);
            }
	    SBN::copyTo(ti, genprop_i);

	    // If testing, also record it as a missing genprop
	    if (testing)
	      local_missing_genprops.push_back({key, first_local_genprop + i});
	  }
	}
      }

      // If testing, save the output tensor and set it to zero
      SBN::Tensor true_genprops;
      if (testing)
      {
	true_genprops = genprops;
	genprops = SBN::like_this(genprops);
	SBN::set_zero(genprops);
      }

      // Recompile for each missing time slice, the phases, momenta, and displacement to compute
      using displacement_t = std::vector<int>;
      using mass_tsource_sink_phase_source_sink_t =
	std::tuple<std::string, int, int, SB::Coor<3>, SB::Coor<3>>;
      using mom_disp_gamma_tslice_vs_indices_t =
	Hadron::detail::unordered_multimap<SB::Coor<4>, int>;
      using moms_disps_and_gamma_vs_indices_t =
	std::tuple<Hadron::detail::unordered_map<SB::Coor<3>, int>,    // moms
		   Hadron::detail::unordered_map<displacement_t, int>, // disps
		   Hadron::detail::unordered_map<int, int>,	       // gammas
		   mom_disp_gamma_tslice_vs_indices_t // mom, disp, gamma, tslice to index
		   >;
      Hadron::detail::unordered_map<mass_tsource_sink_phase_source_sink_t,
				    moms_disps_and_gamma_vs_indices_t>
	from_mass_tsource_sink_phase_source_sink_to_moms_disps_gammas_and_tslides_vs_indices;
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
      for (const auto& missing_genprops_in_some_process :
	   SBN::gather(local_missing_genprops, SB::detail::getDefaultComm()))
      {
	for (const auto& [genprop_key, index] : missing_genprops_in_some_process)
	{
	  const auto& k = mass_tsource_sink_phase_source_sink_t{
	    genprop_key.mass, genprop_key.t_source, genprop_key.t_sink,
	    ADATIO::detail::toCoor(genprop_key.phasing_source),
	    ADATIO::detail::toCoor(genprop_key.phasing_sink)};
	  auto& v =
	    from_mass_tsource_sink_phase_source_sink_to_moms_disps_gammas_and_tslides_vs_indices[k];
	  const auto mom_index = get_index(std::get<0>(v), ADATIO::detail::toCoor(genprop_key.mom));
	  const auto disp_index = get_index(std::get<1>(v), genprop_key.displacement);
	  const auto gamma_index = get_index(std::get<2>(v), genprop_key.g);
	  std::get<3>(v).insert({{mom_index, disp_index, gamma_index, genprop_key.t_slice}, index});
	}
      }

      for (const auto& it :
	   from_mass_tsource_sink_phase_source_sink_to_moms_disps_gammas_and_tslides_vs_indices)
      {
	const auto& [mass_label_, t_source_, t_sink, source_phase, sink_phase] = it.first;
	const auto& mass_label = mass_label_;
	const auto& t_source = t_source_;
	const auto& moms = get_vector(std::get<0>(it.second));
	const auto& disps = get_vector(std::get<1>(it.second));
	const auto& gammas = get_vector(std::get<2>(it.second));
	const auto& mom_disp_gamma_tslice_to_index = std::get<3>(it.second);

	// Get the time slices to compute: the interval from t_source to t_sink and the requested
	// time slices outside of it
	std::vector<int> t_slices;
	t_slices.reserve(mom_disp_gamma_tslice_to_index.size());
	for (const auto& kv : mom_disp_gamma_tslice_to_index)
	  t_slices.push_back(kv.first[3]);
	const auto [first_tslice, num_tslices] =
	  get_tslice_window_covering(t_source, t_sink, t_slices, Lt);

	const auto& PP = get_prop(mass_label);

	// Invert a source and get the time slices
	const auto& get_inv_tslice = [&](int t_slice, const SB::Coor<3>& phase,
					 const SB::Tensor<2, SB::Complex>& spins, int spin_from,
					 int spin_size, int ev_from, int ev_size, bool do_conj) {
	  // Look at the cache
	  SB::Tensor<Nd + 5, SB::Complex> cache_tensor;
	  cache_tensor =
	    find_entry_in_cache(cache, mass_label, phase, t_slice, first_tslice, num_tslices,
				spin_from, spin_size, do_conj, ev_from, ev_size, Lt);
	  if (cache_tensor)
	    return cache_tensor;

	  // Get num_vecs colorvecs on time-slice t_slice
	  const int decay_dir = 3;
	  SB::Tensor<Nd + 3, SB::Complex> source_colorvec =
	    get_colorvec(colorvecCache, colorvecsSto, u, t_slice, ev_from + ev_size);
	  source_colorvec = source_colorvec.kvslice_from_size({{'n', ev_from}}, {{'n', ev_size}});
	  source_colorvec = SB::phaseColorvecs(source_colorvec, t_slice, phase);

	  // Create the tensor for the cache
	  const auto order_out = "cSxyztXns";
	  make_space_to_add_entry_in_cache(cache, max_invert_cache_items, mass_label, phase,
					   t_slice, first_tslice, num_tslices, spin_from, spin_size,
					   do_conj, ev_from, ev_size);
	  cache_tensor = SB::Tensor<Nd + 5, SB::Complex>(
	    order_out,
	    SB::latticeSize<Nd + 5>(
	      order_out,
	      {{'t', num_tslices}, {'S', Ns}, {'s', spins.kvdim().at('s')}, {'n', ev_size}}),
	    SB::OnDefaultDevice);

	  // Do the inversions and copy the time slices into the cache tensor
	  const auto call = [&](SB::Tensor<Nd + 5, SB::Complex> tensor, int first_spin,
				int first_n) {
	    tensor.kvslice_from_size({{'t', first_tslice}}, {{'t', num_tslices}})
	      .copyTo(cache_tensor.kvslice_from_size(
		{{'s', first_spin}, {'n', first_n}},
		{{'s', tensor.kvdim().at('s')}, {'n', tensor.kvdim().at('n')}}));
	  };
	  doInversion<SB::Complex>(PP, source_colorvec, t_slice, spins, max_rhs, call);
	  release_from_colorvec_cache(colorvecCache, t_slice);

	  // Insert the solution into the cache
	  insert_entry_in_cache(cache, max_invert_cache_items, mass_label, phase, t_slice,
				first_tslice, num_tslices, spin_from, spin_size, do_conj, ev_from,
				ev_size, cache_tensor);

	  return cache_tensor;
	};

	// Get num_vecs colorvecs on time-slice t_source
	auto inv_src =
	  get_inv_tslice(t_source, source_phase, dr_right_chroma, ev_from.at(3), ev_size.at(3),
			 ev_from.at(1), ev_size.at(1), false /*no conj */);

	// Get num_vecs colorvecs on time-slice t_sink
	auto inv_snk = get_inv_tslice(t_sink, sink_phase, dr_g5_left_conj_chroma, ev_from.at(2),
				      ev_size.at(2), ev_from.at(0), ev_size.at(0), true /* conj */)
			 .rename_dims({{'n', 'N'}, {'s', 'q'}, {'S', 'Q'}});

	// Get the gamma matrices, premultiplied by g5
	const int g5 = Ns * Ns - 1;
	std::vector<SB::Tensor<2, SB::Complex>> gamma_mats;
	{
	  for (const int g : gammas)
	  {
	    SpinMatrix gmat = Gamma(g5) * (Gamma(g) * SB::SpinMatrixIdentity());
	    gamma_mats.push_back(SB::asTensorView(gmat).cloneOn<SB::Complex>(SB::OnDefaultDevice));
	  }
	}

	auto call = [&](SB::Tensor<7, SB::Complex> r_chroma_, int disp_index, int tfrom,
			int mfrom) {
	  const auto& r_chroma = r_chroma_.toComplex().template cast<SB::ComplexD>();
	  const int tsize = r_chroma.kvdim().at('t');
	  const int msize = r_chroma.kvdim().at('m');
	  const auto& r =
	    SBN::relabel(toTensor(r_chroma), {{'N', 'v'}, {'n', 'w'}, {'q', 'r'}, {'s', 's'}});
	  for (int t = 0; t < tsize; ++t)
	  {
	    for (int g = 0; g < gammas.size(); ++g)
	    {
	      for (int m = 0; m < msize; ++m)
	      {
		const auto& ti =
		  SBN::slice_kv(r, {{'g', g}, {'m', m}, {'t', t}}, {{'g', 1}, {'m', 1}, {'t', 1}});
		const int this_t = SB::normalize_coor(tfrom + t, Lt);
		const auto& k = SB::Coor<4>{mfrom + m, disp_index, g, this_t};
		auto range = mom_disp_gamma_tslice_to_index.equal_range(k);
		for (auto it = range.first; it != range.second; ++it)
		{
		  SBN::copyTo(ti, SBN::slice_kv(genprops, {{'i', it->second}}, {{'i', 1}}));
		}
	      }
	    }
	  }
	};

	const auto use_derivP = false;
	SB::doMomGammaDisp_contractions<7, Nd + 5, Nd + 5, SB::Complex>(
	  u, inv_snk, inv_src, first_tslice, 0, num_tslices, moms, gamma_mats, disps, use_derivP, call,
	  "qgmNnst", max_tslices_in_contraction, max_moms_in_contraction, inv_src.getDev());
      }

      // If testing, make sure that recomputed genprops are similar to the ones got from storage
      if (testing)
      {
	for (int i = 0, n = SBN::get_kv_size(genprops).at('i'); i < n; ++i)
	{
	  const auto e_i = SBN::slice_kv(genprops, {{'i', i}}, {{'i', 1}});
	  const auto true_e_i = SBN::slice_kv(true_genprops, {{'i', i}}, {{'i', 1}});
	  auto diff = SBN::clone(e_i);
	  SBN::addTo(SBN::scale(true_e_i, -1), diff);
	  if (SBN::frob(true_e_i) * 1e-5 < SBN::frob(diff))
	    throw std::runtime_error("genprops not passing test");
	}
      }

      QDPIO::cout << "reading/generating genprops took " << _t.stopAndGetElapsedTime() << " s"
		  << std::endl;

      return SBN::get_local_tensor_tight(genprops);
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

      push(xml_out, "CorrSuperb");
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

      //First calculate some gauge invariant observables just for info.
      //This is really cheap.
      MesPlq(xml_out, "Observables", u);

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

      const auto nev = params.param.num_vecs;

      std::map<char, std::string> flavor_to_mass;
      for (const auto& it : params.param.flavor_to_mass)
	flavor_to_mass[it.flavor] = it.mass;

      std::map<std::string, ChromaProp_t> mass_to_prop_options;
      for (const auto& it : params.param.flavor_to_prop)
      {
	if (flavor_to_mass.count(it.flavor) == 0)
	  flavor_to_mass[it.flavor] = std::string{'_', it.flavor};
	mass_to_prop_options[flavor_to_mass.at(it.flavor)] = it.prop;
      }

      std::map<std::string, SB::ChimeraSolver> mass_to_prop;
      const auto& get_prop = [&](const std::string& mass) {
	if (mass_to_prop.count(mass) == 0)
	{
	  if (mass_to_prop_options.count(mass) == 0)
	  {
	    QDPIO::cout << "Unspecified mass or flavor: " << mass << std::endl;
	    QDP_abort(1);
	  }
	  QDPIO::cout << "Initializing propagator for mass " << mass << std::endl;
	  const auto& prop_options = mass_to_prop_options.at(mass);
	  mass_to_prop.insert(
	    {mass, SB::ChimeraSolver{prop_options.fermact, prop_options.invParam, u}});
	}
	return mass_to_prop.at(mass);
      };

      QDPIO::cout << "Opening mesons" << std::endl;
      Hadron::StorageMeson storage_meson;
      storage_meson.open(params.param.meson_files, nev);
      QDPIO::cout << "Opening baryons" << std::endl;
      Hadron::StorageBaryon storage_baryon;
      storage_baryon.open(params.param.baryon_files, nev);
      QDPIO::cout << "Opening props" << std::endl;
      Hadron::StorageProp4 storage_prop;
      storage_prop.open(params.param.prop_files, nev);
      QDPIO::cout << "Opening genprops" << std::endl;
      Hadron::StorageGenprop4 storage_genprop;
      const bool zero_values_for_outside_t_slices = params.param.zero_values_for_outside_t_slices;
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

      /// Inverted distillation vectors cache
      Cache cache;

      // Initialize the colorvec cache
      ColorvecCache colorvecCache{params.param.Nt_forward + 1, 0};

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
      const auto prop_callback =
	[&](const std::vector<Hadron::KeyProp4ElementalOperator_t>& prop_keys,
	    const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
	    const SBN::Coor& ev_from, const SBN::Coor& ev_size, const std::string& dist_labels,
	    const SBN::Tensor& guide) {
	  if (SBN::get_comm(guide).ranks != SBN::get_local_comm().ranks)
	    throw std::runtime_error("unsupported case");
	  return get_prop_elementals(storage_prop, colorvecsSto, colorvecCache, u, get_prop,
				     params.param.max_rhs, cache,
				     params.param.max_invert_cache_items, prop_keys, perms, do_conj,
				     ev_from, ev_size, dist_labels, params.param.testing);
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
	    params.param.max_invert_cache_items, zero_values_for_outside_t_slices,
	    params.param.max_moms_in_contraction_for_genprops,
	    params.param.max_tslices_in_contraction_for_genprops, genprop_keys, perms, do_conj,
	    ev_from, ev_size, dist_labels, params.param.testing);
	};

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

      ADAT::MapObject<Hadron::KeyHadronSUNClassNPartNPtCorr_t, ENSEM::VectorComplex> corr;
      ADAT::Array<int> latt_size;
      for (const auto& corr_graph_file : split_on_whitespace(params.named_obj.corr_graph_file))
      {
	const auto& [this_corr, this_latt_size] = Hadron::evaluate_graphs_with_superb(
	  corr_graph_file, params.param.zeroUnsmearedGraphsP, params.param.average_1pt_diagrams,
	  prop_callback, baryon_callback, meson_callback, genprop_callback, flavor_to_mass, nev,
	  params.param.t_origin, params.param.Nt_forward, QDPIO::cout, SB::detail::getDefaultComm(),
	  disco_callback);

	// Check that the corr graph lattice size coincides with chroma's
	const auto& qdp_layout = QDP::Layout::lattSize();
	if (					//
	  qdp_layout[0] != this_latt_size[0] || //
	  qdp_layout[1] != this_latt_size[1] || //
	  qdp_layout[2] != this_latt_size[2] || //
	  qdp_layout[3] != this_latt_size[3]	//
	)
	{
	  QDPIO::cerr << "The lattice size of the corr graph file does not coincide" << std::endl;
	  QDP_abort(1);
	}

	// Merge the correlation functions
	corr.insert(this_corr.begin(), this_corr.end());

	// Set the lattice
	latt_size = this_latt_size;
      }

      // Clear cache
      cache.clear();

      // Store the correlation functions
      // NOTE: only process zero have the values for the correlation functions
      if (corr.size() > 0)
      {
	QDPIO::cout << "Storing the correlation functions" << std::endl;
	const int decay_dir = 3;
	Hadron::writeCorrMap(corr, params.param.ensemble, latt_size, decay_dir,
			     params.param.t_origin, params.named_obj.corr_file);
      }

      // Close colorvecs storage
      SB::closeColorvecStorage(colorvecsSto);

      // Close the namelist output file XMLDAT
      pop(xml_out); // CorrSuperb

      snoop.stop();
      QDPIO::cout << name << ": total time = " << snoop.getTimeInSeconds() << " secs" << std::endl;

      QDPIO::cout << name << ": ran successfully" << std::endl;
#    endif

      END_CODE();
    } // func
  } // namespace InlineCorrSuperbEnv

  /*! @} */ // end of group hadron

} // namespace Chroma

#  endif // BUILD_REDSTAR_DATALIB
#endif	 // BUILD_SB
