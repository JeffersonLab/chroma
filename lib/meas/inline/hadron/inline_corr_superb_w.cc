/*! \file
 * \brief Inline measurement for compute correlation functions
 */

#include "chroma_config.h"

#if defined(BUILD_SB) && defined(BUILD_REDSTAR_DATALIB)
// Activate the MPI support in Superbblas
#  ifndef CHROMA_SB_SINGLE
#ifndef SUPERBBLAS_USE_MPI
#    define SUPERBBLAS_USE_MPI
#endif
#  endif

// Activate redstar-datalib support for superbblas and with gpus
#  define USE_SUPERBBLAS
#  define USE_SUPERBBLAS_WITH_GPU_SUPPORT

// Keep QDP's XMLArray definitions at the Chroma boundary.
#include <xml_array.h>
#include <xml_array2d.h>
#include <xml_array3d.h>
#include <xml_array4d.h>
#include "datalib/superb/superb_contractions.h"
#include "datalib/storage/corr_output.h"
#include "datalib/superb/baryon_superb.h"
#include "datalib/superb/disco_superb.h"
#include "datalib/superb/genprop4.h"
#include "datalib/superb/meson_superb.h"
#include "datalib/superb/prop_superb.h"

#include "meas/inline/hadron/pfaffian_superb.h"
#include <filesystem>

#include "handle.h"
#include "meas/glue/mesplq.h"
#include "meas/inline/abs_inline_measurement_factory.h"
#include "meas/inline/hadron/inline_corr_superb_w.h"
#include "meas/inline/io/named_objmap.h"
#include "meas/inline/make_xml_file.h"
#include "meas/smear/link_smearing_aggregate.h"
#include "meas/smear/link_smearing_factory.h"
#include "util/ferm/mgproton.h"
#include "util/ferm/superb_contractions.h"
#include "util/info/proginfo.h"

namespace Chroma
{
  /*!
   * \ingroup hadron
   *
   * @{
   */
  namespace InlineCorrSuperbEnv
  {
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
    void read(XMLReader& xml, const std::string& path,
	      InlineCorrSuperbEnv::Params::Param_t& param)
    {
      XMLReader paramtop(xml, path);

      // Required: this changes the interpretation of disconnected diagrams.
      read(paramtop, "average_1pt_diagrams", param.average_1pt_diagrams);
      if (param.average_1pt_diagrams)
        throw std::string("average_1pt_diagrams=true is unsupported");

      if (paramtop.count("propagator_lookup"))
        read(paramtop, "propagator_lookup", param.propagator_lookup);
      param.num_vecs = 0;
      read(paramtop, "num_vecs", param.num_vecs);
      param.zeroUnsmearedGraphsP=true;
      if(paramtop.count("zeroUnsmearedGraphsP"))read(paramtop,"zeroUnsmearedGraphsP",param.zeroUnsmearedGraphsP);

      param.max_rhs = 0;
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

      if (paramtop.count("ensemble") > 0)
      {
	read(paramtop, "ensemble", param.ensemble);
      }

      param.link_smearing = readXMLGroup(paramtop, "LinkSmearing", "LinkSmearingType");
    }

    // Writer for input parameters
    void write(XMLWriter& xml, const std::string& path,
	       const InlineCorrSuperbEnv::Params::Param_t& param)
    {
      push(xml, path);

      write(xml, "average_1pt_diagrams", param.average_1pt_diagrams);
      if (!param.propagator_lookup.empty())
        write(xml, "propagator_lookup", param.propagator_lookup);
      write(xml, "num_vecs", param.num_vecs);
      write(xml,"zeroUnsmearedGraphsP",param.zeroUnsmearedGraphsP);
      write(xml, "max_rhs", param.max_rhs);
      write(xml, "flavor_to_mass", param.flavor_to_mass);
      write(xml, "flavor_to_prop", param.flavor_to_prop);
      write(xml, "t_origin", param.t_origin);
      write(xml, "mesons", param.meson_files);
      write(xml, "baryons", param.baryon_files);
      write(xml, "props", param.prop_files);
      write(xml, "genprops", param.genprop_files);
      write(xml, "discos", param.disco_files);
      write(xml, "Nt_forward", param.Nt_forward);
      write(xml, "ensemble", param.ensemble);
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
      if (input.pfaffian)
      {
        if (inputtop.count("corr_graph_file"))
          throw std::string("PFAFFIAN_SUPERB requires corr_pfaffian_file alone");
        read(inputtop, "corr_pfaffian_file", input.corr_pfaffian_file);
      }
      else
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
      if (input.pfaffian)
        write(xml, "corr_pfaffian_file", input.corr_pfaffian_file);
      else
        write(xml, "corr_graph_file", input.corr_graph_file);

      pop(xml);
    }

    // Writer for input parameters
    void write(XMLWriter& xml, const std::string& path,
	       const InlineCorrSuperbEnv::Params& param)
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

      AbsInlineMeasurement* createPfaffianMeasurement(XMLReader& xml_in, const std::string& path)
      {
        return new InlineMeas(Params(xml_in, path, true));
      }

      //! Local registration flag
      bool registered = false;
    }

    const std::string name = "CORR_SUPERB";
    const std::string pfaffianName = "PFAFFIAN_SUPERB";

    //! Register all the factories
    bool registerAll()
    {
      bool success = true;
      if (!registered)
      {
	success &= LinkSmearingEnv::registerAll();
	success &= TheInlineMeasurementFactory::Instance().registerObject(name, createMeasurement);
        success &= TheInlineMeasurementFactory::Instance().registerObject(
          pfaffianName, createPfaffianMeasurement);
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

    Params::Params(XMLReader& xml_in, const std::string& path, bool pfaffian)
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
        named_obj.pfaffian = pfaffian;
        if (pfaffian)
        {
          if (!paramtop.count("Param/zeroUnsmearedGraphsP"))
            param.zeroUnsmearedGraphsP = false;
          if (!paramtop.count("Param/propagator_lookup"))
            param.propagator_lookup = "redstar";
          if (param.propagator_lookup != "redstar" && param.propagator_lookup != "direct")
            throw std::string("PFAFFIAN_SUPERB propagator_lookup must be redstar or direct");
        }
        else if (!param.propagator_lookup.empty())
          throw std::string("Only PFAFFIAN_SUPERB accepts propagator_lookup");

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

	push(xml_out, params.named_obj.pfaffian ? "PfaffianSuperbVec" : "CorrSuperbVec");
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

#  if defined(USE_SUPERBBLAS) && !defined(SUPERBNOVA_DEBUG)
    template <std::size_t N>
    SBN::superbblas_implementation::detail::Distribution
    get_sbn_distribution(const std::string& order, const SB::Distribution& dist,
			 const SB::detail::TensorPartition<N>& p)
    {
      const auto kind = SBN::superbblas_implementation::detail::Distribution::Distributed;
      const auto comm = p.isLocal ? SBN::get_local_comm() : SBN::get_global_comm();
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
								  fs, comm.ranks, comm.comm);
    }
#  endif // defined(USE_SUPERBBLAS) && !defined(SUPERBNOVA_DEBUG)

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
#  if defined(USE_SUPERBBLAS) && !defined(SUPERBNOVA_DEBUG)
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
#  else
      if (!allow_copy)
	throw std::runtime_error("unsupported");
      const auto trep = t.make_sure(SB::none, SB::OnHost, SB::OnEveryoneReplicated);
      auto p = (const std::complex<double>*)trep.data();
      auto alloc = std::make_shared<std::vector<std::complex<double>>>(p, p + SBN::volume(dim));
      return SBN::Tensor{from, size, dim, trep.order, alloc, trep.scalar, trep.conjugate, 0, 0, {}};
#  endif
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
    get_meson_elementals(const Datalib::TensorStorage::StorageMeson& db, const SB::ColorvecsStorage& colorvecsSto,
			 const multi1d<LatticeColorMatrix>& u,
			 const multi1d<LatticeColorMatrix>& u_smr,
			 const std::vector<Hadron::KeyMesonElementalOperator_t>& meson_keys,
			 const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
			 const SBN::Coor& ev_from, const SBN::Coor& ev_size,
			 const std::string& dist_labels, const SBN::Tensor& guide)
    {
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
	SBN::Options::Alloc::Device, 0, 0, SBN::Options::IsEg::False, guide);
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
	  }
	}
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
      for (const auto& missing_mesons_in_some_process : SBN::gather(local_missing_mesons))
      {
	for (const auto& [meson_key, perm, index] : missing_mesons_in_some_process)
	{
	  const auto& k = tslice_left_right_phases{
	    meson_key.t_slice, Datalib::TensorStorage::detail::toCoor(meson_key.phasing_sink),
	    Datalib::TensorStorage::detail::toCoor(meson_key.phasing_source)};
	  auto& v = from_tslice_left_right_phases_to_momenta_displacement[k];
	  auto mom_index = get_index(std::get<0>(v), Datalib::TensorStorage::detail::toCoor(meson_key.mom));
	  auto disp_index = get_index(std::get<1>(v), meson_key.displacement);
	  std::get<2>(v).insert({{mom_index, disp_index}, {perm, index}});
	}
      }

      for (const auto& it : from_tslice_left_right_phases_to_momenta_displacement)
      {
	const auto& [t_source, left_phase, right_phase] = it.first;
	const auto& moms = get_vector(std::get<0>(it.second));
	const auto& disps = get_vector(std::get<1>(it.second));
	const auto& mom_disp_to_index = std::get<2>(it.second);

	// Get num_vecs colorvecs on time-slice t_source
	const int decay_dir = 3;
	SB::Tensor<Nd + 3, SB::Complex> source_colorvec = SB::getColorvecs<SB::Complex>(
	  colorvecsSto, u, decay_dir, t_source, 1, num_vecs, SB::none);

	// Callback
	const auto call = [&](SB::Tensor<4, SB::ComplexD> tensor, int disp, int first_tslice,
			      int first_mom) {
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
      }

      return mesons;
    }

    inline std::tuple<Hadron::KeyBaryonElementalOperator_t, int>
    get_perm_baryon_key(const Hadron::KeyBaryonElementalOperator_t& key, const SB::Coor<3>& perm)
    {
      return Hadron::detail::permute_baryon_key(
        key, SBN::Coor(perm.begin(), perm.end()));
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
    get_baryon_elementals(const Datalib::TensorStorage::StorageBaryon& db, const SB::ColorvecsStorage& colorvecsSto,
			  const multi1d<LatticeColorMatrix>& u,
			  const multi1d<LatticeColorMatrix>& u_smr,
			  const std::vector<Hadron::KeyBaryonElementalOperator_t>& baryon_keys,
			  const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
			  const SBN::Coor& ev_from, const SBN::Coor& ev_size,
			  const std::string& dist_labels, const SBN::Tensor& guide,
                          bool try_permutations)
    {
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
	SBN::Options::Alloc::Device, 0, 0, SBN::Options::IsEg::False, guide);

      // Try to get the baryons from the storage and annotate the missing keys
      std::vector<std::tuple<Hadron::KeyBaryonElementalOperator_t, int, bool, int>>
	local_missing_baryons;
      {
	local_missing_baryons.reserve(baryon_keys.size());
	const auto first_local_baryon = SBN::get_local_srange(baryons).at(0).at('i');
	const auto& local_baryons =
	  SBN::slice_kv(SBN::get_local_tensor(baryons), {{'i', first_local_baryon}},
			{{'i', (int)baryon_keys.size()}});
	Datalib::Storage::SerialDBData<Hadron::ValBaryonElementalOperator_t> val;
	for (std::size_t i = 0; i < baryon_keys.size(); ++i)
	{
	  const auto& baryon_i = SBN::slice_kv(local_baryons, {{'i', i}}, {{'i', 1}});
	  if (!has_local_support(baryon_i))
	    continue;
	  const auto& key = baryon_keys.at(i);
	  auto axes = perms.at(i);
          int color_sign = 1;
          bool found = db.get(key, val) == 0;
          if (!found && try_permutations)
          {
            // A legacy SDB may store a single permutation of a derivative
            // triple. Restore the requested slot order and epsilon sign
            // before applying the spin weights, as in ColorVec.
            static const std::vector<SBN::Coor> alternatives{
              {0,2,1}, {1,0,2}, {1,2,0}, {2,1,0}, {2,0,1}};
            for (const auto& p : alternatives)
            {
              auto [candidate, sign] = Hadron::detail::permute_baryon_key(key, p);
              if (db.get(candidate, val) != 0)
                continue;
              for (auto& axis : axes)
                axis = std::find(p.begin(), p.end(), axis) - p.begin();
              color_sign = sign;
              found = true;
              break;
            }
          }
          if (!found)
	  {
	    const auto& [norm_key, scalar] = get_perm_baryon_key(key, toCoor3(perms.at(i)));
	    local_missing_baryons.push_back(
	      {norm_key, scalar, do_conj.at(i), first_local_baryon + i});
	  }
	  else
	  {
	    if (val.data().op.size1() < num_vecs || val.data().op.size2() < num_vecs ||
		val.data().op.size3() < num_vecs)
	      throw std::runtime_error("got a baryon with insufficient number of vectors");
	    auto ti = SBN::toTensor(val.data().op, "vwx");
	    ti = Hadron::detail::apply_vertex_perm(ti, axes, "vwx");
            if (color_sign < 0)
              ti = SBN::scale(ti, -1.0);
	    ti = SBN::slice_kv(ti, SBN::get_scoor("vwx", ev_from), SBN::get_scoor("vwx", ev_size));
	    SBN::copyTo(do_conj.at(i) ? SBN::conj(ti) : ti, baryon_i);
	  }
	}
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
      for (const auto& missing_baryons_in_some_process : SBN::gather(local_missing_baryons))
      {
	for (const auto& [baryon_key, scalar, do_conj, index] : missing_baryons_in_some_process)
	{
	  const auto& k =
	    tslice_phase{baryon_key.t_slice, Datalib::TensorStorage::detail::toCoor(baryon_key.phasing)};
	  auto& v = from_tslice_and_phase_to_momenta_displacement[k];
	  auto mom_index = get_index(std::get<0>(v), Datalib::TensorStorage::detail::toCoor(baryon_key.mom));
	  auto disp_index = get_index(
	    std::get<1>(v), displacement_t{baryon_key.left, baryon_key.middle, baryon_key.right});
	  std::get<2>(v).insert({{mom_index, disp_index}, {scalar, do_conj, index}});
	}
      }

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
	  SB::getColorvecs<SB::Complex>(colorvecsSto, u, decay_dir, t_slice, 1, num_vecs, SB::none);
	source_colorvec = SB::phaseColorvecs(source_colorvec, t_slice, phase);

	// Callback
	const auto call = SB::ColorContractionFn<SB::Complex>(
	  [&](SB::Tensor<5, SB::ComplexD> tensor, int disp, int first_tslice, int first_mom) {
	    auto range = mom_disp_to_index.equal_range({first_mom, disp});
	    for (auto it = range.first; it != range.second; ++it)
	    {
	      const auto& [scalar, do_conj, index] = it->second;
	      auto ti = SBN::relabel(toTensor(tensor), {{'i', 'v'}, {'j', 'w'}, {'k', 'x'}});
	      ti =
		SBN::slice_kv(ti, //
			      {{'v', ev_from.at(0)}, {'w', ev_from.at(1)}, {'x', ev_from.at(2)}},
			      {{'v', ev_size.at(0)}, {'w', ev_size.at(1)}, {'x', ev_size.at(2)}});
	      if (do_conj)
		ti = SBN::conj(ti);
	      SBN::copyTo(SBN::scale(ti, (double)scalar),
			  SBN::slice_kv(baryons, {{'i', index}}, {{'i', 1}}));
	    }
	  });

	// Do the contractions
	const bool use_derivP = true;
	const int max_moms_in_contraction = 1;
	const int max_vecs = 4;
	SB::doMomDisp_colorContractions(u_smr, source_colorvec.make_sure<SB::ComplexD>(), moms,
					t_slice, disps, use_derivP, call,
					0 /* it means to do all */, max_moms_in_contraction,
					max_vecs, SB::none, SB::OnDefaultDevice, SB::OnEveryone);
      }

      return baryons;
    }

    /// Return the props
    /// \param db: prop storage
    /// \param colorvecsSto: colorvec storage
    /// \param u: original gauge field
    /// \param get_prop: get solver from mass label
    /// \param prop_keys: list of props keys
    /// \param max_rhs: maximum RHS to solve at once
    /// \param perms: list of permutations, one for each prop key
    /// \param do_conj: list of whether to conjugate the prop, one for each prop key
    /// \param ev_from: first eigenvector to return for "vwx"
    /// \param ev_size: number of eigenvectors to return for "vwx"
    /// \param dist_labels: dimensions to be distributed, some of "vwxi"
    /// \param alloc: allocation for the returned tensor

    inline SBN::Tensor
    get_prop_elementals(const Datalib::TensorStorage::StorageProp4& db, const SB::ColorvecsStorage& colorvecsSto,
			const multi1d<LatticeColorMatrix>& u,
			const std::function<SB::ChimeraSolver(std::string)>& get_prop, int max_rhs,
			const std::vector<Hadron::KeyProp4ElementalOperator_t>& prop_keys,
			const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
			const SBN::Coor& ev_from, const SBN::Coor& ev_size,
			const std::string& dist_labels, const SBN::Tensor& guide)
    {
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
	SBN::slice_kv(Hadron::detail::adjForSpins(
			Hadron::detail::getDiracToDRMat(SBN::Options::Distribution::Replicated)), //
		      {{'s', ev_from.at(2)}}, {{'s', ev_size.at(2)}});
      const auto& dr_left = SBN::get_local_tensor(dr_left_global);
      const auto& dr_right = SBN::slice_kv(Hadron::detail::getDiracToDRMat(),
					   {{'S', ev_from.at(3)}}, {{'S', ev_size.at(3)}});

      // Create matrices to convert it to DP and with pre/post applying \gamma_5
      const auto dr_g5_left_global = Hadron::detail::contractSpins(
	dr_left_global, Hadron::detail::chromaGamma5(SBN::Options::Distribution::Replicated));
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
	SBN::Options::Alloc::Host, 0, 0, SBN::Options::IsEg::False, guide);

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
	      if (is_swap)
	      {
                std::swap(key.t_slice, key.t_source);
		key.phasing_sink = -key.phasing_sink;
		std::swap(key.phasing_source, key.phasing_sink);
		key.phasing_sink = -key.phasing_sink;
		is_swap = !is_swap;
		this_conj = !this_conj;
	      }
	      local_missing_props.push_back({key, this_conj, first_local_prop + i});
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
	    const auto& ti0 =
	      SBN::toTensor(val.op, is_swap ? "wvSs" : "vwsS");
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
	  }
	}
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
      for (const auto& missing_props_in_some_process : SBN::gather(local_missing_props))
      {
	for (const auto& [prop_key, do_conj, index] : missing_props_in_some_process)
	{
	  const auto& k = mass_tsource_source_sink_phases_conj{
	    prop_key.mass_label, prop_key.t_source, Datalib::TensorStorage::detail::toCoor(prop_key.phasing_source),
	    Datalib::TensorStorage::detail::toCoor(prop_key.phasing_sink), do_conj};
	  from_mass_tsource_source_sink_phases_conj_to_tsink_and_indices[k].insert(
	    {prop_key.t_slice, index});
	}
      }

      for (const auto& it : from_mass_tsource_source_sink_phases_conj_to_tsink_and_indices)
      {
	const auto& [mass_label, t_source, source_phase, sink_phase, do_conj_] = it.first;
	const auto& do_conj = do_conj_;
	const auto& from_tsink_to_indices = it.second;
	const auto& t_sinks = get_keys(from_tsink_to_indices);

	// Get num_vecs colorvecs on time-slice t_source
	const int decay_dir = 3;
	SB::Tensor<Nd + 3, SB::Complex> source_colorvec = SB::getColorvecs<SB::Complex>(
	  colorvecsSto, u, decay_dir, t_source, 1, num_vecs, SB::none);
	source_colorvec =
	  source_colorvec.kvslice_from_size({{'n', ev_from.at(1)}}, {{'n', ev_size.at(1)}});
	source_colorvec = SB::phaseColorvecs(source_colorvec, t_source, source_phase);

	// Get num_vecs colorvecs on time-slice t_sink
	SB::Tensor<Nd + 3, SB::Complex> sinks_colorvecs =
	  source_colorvec.like_this(SB::none, {{'n', ev_size.at(0)}, {'t', t_sinks.size()}});
	for (int t_sink_index = 0; t_sink_index < t_sinks.size(); ++t_sink_index)
	{
	  SB::Tensor<Nd + 3, SB::Complex> sink_colorvec = SB::getColorvecs<SB::Complex>(
	    colorvecsSto, u, decay_dir, t_sinks.at(t_sink_index), 1, num_vecs, SB::none);
	  sink_colorvec =
	    sink_colorvec.kvslice_from_size({{'n', ev_from.at(0)}}, {{'n', ev_size.at(0)}});
	  SB::phaseColorvecs(sink_colorvec, t_sinks.at(t_sink_index), sink_phase)
	    .copyTo(sinks_colorvecs.kvslice_from_size({{'t', t_sink_index}}, {{'t', 1}}));
	}
	sinks_colorvecs = sinks_colorvecs.rename_dims({{'n', 'N'}, {'t', 'T'}});

	// Callback
	const auto call = [&](SB::Tensor<Nd + 5, SB::Complex> tensor, int sink_spin, int first_n) {
	  for (int t_sink_index = 0; t_sink_index < t_sinks.size(); ++t_sink_index)
	  {
	    const auto& r =
	      SB::contract<6>(
		sinks_colorvecs.conj(),
		tensor.kvslice_from_size({{'t', t_sinks.at(t_sink_index)}}, {{'t', 1}}), "cXxyz")
		.rename_dims({{'s', 'S'}, {'S', 's'}});
	    const auto& ti = Hadron::detail::contractSpins(
	      !do_conj ? dr_left_global : dr_g5_left_global,
	      toTensor(r.kvslice_from_size({{'T', t_sink_index}}, {{'T', 1}})));
	    auto range = from_tsink_to_indices.equal_range(t_sinks.at(t_sink_index));
	    for (auto it = range.first; it != range.second; ++it)
	    {
	      const auto& index = it->second;
	      auto tii = SBN::relabel(ti, {{'n', 'w'}, {'N', 'v'}, {'s', 'r'}, {'S', 's'}});
	      SBN::copyTo(
		tii, SBN::slice_kv(props, {{'s', sink_spin}, {'w', first_n}, {'i', index}},
				   {{'s', 1}, {'w', SBN::get_kv_size(tii).at('w')}, {'i', 1}}));
	    }
	  }
	};

	// Do the inversions
	doInversion<SB::Complex>(get_prop(mass_label), source_colorvec, t_source,
				 !do_conj ? dr_right_chroma : dr_g5_right_chroma, max_rhs, call);
      }

      return props;
    }

    /// Return the genprops
    /// \param db: genprop storage
    /// \param colorvecsSto: colorvec storage
    /// \param u: original gauge field
    /// \param get_genprop: get solver from mass label
    /// \param genprop_keys: list of genprops keys
    /// \param max_rhs: maximum RHS to solve at once
    /// \param perms: list of permutations, one for each genprop key
    /// \param do_conj: list of whether to conjugate the genprop, one for each genprop key
    /// \param ev_from: first eigenvector to return for "vwx"
    /// \param ev_size: number of eigenvectors to return for "vwx"
    /// \param dist_labels: dimensions to be distributed, some of "vwxi"
    /// \param alloc: allocation for the returned tensor

    inline SBN::Tensor get_genprop_elementals(
      const Datalib::TensorStorage::StorageGenprop4& db, const SB::ColorvecsStorage& colorvecsSto,
      const multi1d<LatticeColorMatrix>& u,
      const std::function<SB::ChimeraSolver(std::string)>& get_prop, int max_rhs,
      const std::vector<Hadron::KeyGenProp4ElementalOperator_t>& genprop_keys,
      const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
      const SBN::Coor& ev_from, const SBN::Coor& ev_size, const std::string& dist_labels,
      const SBN::Tensor& guide)
    {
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
	SBN::slice_kv(Hadron::detail::adjForSpins(
			Hadron::detail::getDiracToDRMat(SBN::Options::Distribution::Replicated)), //
		      {{'s', ev_from.at(2)}}, {{'s', ev_size.at(2)}});
      const auto& dr_left = SBN::get_local_tensor(dr_left_global);
      const auto& dr_right = SBN::slice_kv(Hadron::detail::getDiracToDRMat(),
					   {{'S', ev_from.at(3)}}, {{'S', ev_size.at(3)}});

      // Create matrices to convert it to DP and with pre/post applying \gamma_5
      const auto dr_g5_left_global = Hadron::detail::contractSpins(
	dr_left_global, Hadron::detail::chromaGamma5(SBN::Options::Distribution::Replicated));
      const auto& dr_g5_left = SBN::get_local_tensor(dr_g5_left_global);
      const auto dr_g5_right =
	Hadron::detail::contractSpins(Hadron::detail::chromaGamma5(), dr_right);

      // Create chroma versions of dr_right and dr_g5_left
      auto dr_right_chroma = SB::Tensor<2, SB::Complex>("Ss", {{Ns, ev_size.at(3)}}, SB::OnHost,
							SB::OnEveryoneReplicated);
      SBN::copyTo(SBN::relabel(dr_right, {{'S', 's'}, {'s', 'S'}}),
		  SBN::get_local_tensor(toTensor(dr_right_chroma, false /* don't copy */)));
      auto dr_g5_left_conj_chroma = SB::Tensor<2, SB::Complex>(
	"Ss", {{Ns, ev_size.at(2)}}, SB::OnHost, SB::OnEveryoneReplicated);
      SBN::copyTo(SBN::relabel(SBN::conj(dr_g5_left), {{'s', 's'}, {'S', 'S'}}),
		  SBN::get_local_tensor(toTensor(dr_g5_left_conj_chroma, false /* don't copy */)));

      // Create output tensor
      SBN::Tensor genprops = SBN::create_tensor_with_local_components(
	SBN::concat(ev_size, {-(int)genprop_keys.size()}), "vwrsi", dist_labels,
	SBN::Options::Alloc::Host, 0, 0, SBN::Options::IsEg::False, guide);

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
	auto val = SBN::create_tensor({ev_size.at(0), ev_size.at(1), Datalib::TensorStorage::spin_count, Datalib::TensorStorage::spin_count}, "vwsS",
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
          // Match NPT: the insertion interval is the shorter unoriented arc.
          // A reversed line must be read through gamma-five hermiticity,
          // rather than discarded by an oriented interval test.
          const int Lt = Layout::lattSize()[Nd-1];
          int source = key.t_source, sink = key.t_sink;
          if (SB::normalize_coor(sink-source, Lt) > SB::normalize_coor(source-sink, Lt))
            std::swap(source, sink);
          // Equal endpoints represent a full diagonal GenProp, not a zero-length interval.
          if (source != sink && SB::normalize_coor(key.t_slice-source, Lt) > SB::normalize_coor(sink-source, Lt))
            continue;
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
	    local_missing_genprops.push_back({key, first_local_genprop + i});
	  }
	  else
	  {
            auto ti = Hadron::detail::contractSpins(
              Hadron::detail::contractSpins(dr_left, val), dr_right);
            if (reversed) {
              const int eta[] = {1,-1,-1,-1,-1,-1,-1,1,-1,-1,-1,1,-1,1,1,1};
              XMLArray::Array<int> lattice(Nd);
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
	  }
	}
      }

      // Recompile for each missing time slice, the phases, momenta, and displacement to compute
      using displacement_t = std::vector<int>;
      using mass_tsource_sink_phase_source_sink_t =
	std::tuple<std::string, int, int, SB::Coor<3>, SB::Coor<3>>;
      using mom_disp_gamma_tslice_vs_indices_t =
	Hadron::detail::unordered_multimap<SB::Coor<4>, int>;
      using moms_disps_gamma_and_tslides_vs_indices_t =
	std::tuple<Hadron::detail::unordered_map<SB::Coor<3>, int>,    // moms
		   Hadron::detail::unordered_map<displacement_t, int>, // disps
		   Hadron::detail::unordered_map<int, int>,	       // gammas
		   Hadron::detail::unordered_map<int, int>,	       // tslices
		   mom_disp_gamma_tslice_vs_indices_t // mom, disp, gamma, tslice to index
		   >;
      Hadron::detail::unordered_map<mass_tsource_sink_phase_source_sink_t,
				    moms_disps_gamma_and_tslides_vs_indices_t>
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
      for (const auto& missing_genprops_in_some_process : SBN::gather(local_missing_genprops))
      {
	for (const auto& [genprop_key, index] : missing_genprops_in_some_process)
	{
	  const auto& k = mass_tsource_sink_phase_source_sink_t{
	    genprop_key.mass, genprop_key.t_source, genprop_key.t_sink,
	    Datalib::TensorStorage::detail::toCoor(genprop_key.phasing_source),
	    Datalib::TensorStorage::detail::toCoor(genprop_key.phasing_sink)};
	  auto& v =
	    from_mass_tsource_sink_phase_source_sink_to_moms_disps_gammas_and_tslides_vs_indices[k];
	  const auto mom_index = get_index(std::get<0>(v), Datalib::TensorStorage::detail::toCoor(genprop_key.mom));
	  const auto disp_index = get_index(std::get<1>(v), genprop_key.displacement);
	  const auto gamma_index = get_index(std::get<2>(v), genprop_key.g);
	  const auto tslide_index = get_index(std::get<3>(v), genprop_key.t_slice);
	  std::get<4>(v).insert({{mom_index, disp_index, gamma_index, tslide_index}, index});
	}
      }

      for (const auto& it :
	   from_mass_tsource_sink_phase_source_sink_to_moms_disps_gammas_and_tslides_vs_indices)
      {
	const auto& [mass_label, t_source_, t_sink, source_phase, sink_phase] = it.first;
	const auto& t_source = t_source_;
	const auto& moms = get_vector(std::get<0>(it.second));
	const auto& disps = get_vector(std::get<1>(it.second));
	const auto& tslices = get_vector(std::get<2>(it.second));
	const auto& gammas = get_vector(std::get<3>(it.second));
	const auto& mom_disp_gamma_tslice_to_index = std::get<4>(it.second);

	const auto& PP = get_prop(mass_label);

	// Get num_vecs colorvecs on time-slice t_source
	const int decay_dir = 3;
	SB::Tensor<Nd + 3, SB::Complex> source_colorvec = SB::getColorvecs<SB::Complex>(
	  colorvecsSto, u, decay_dir, t_source, 1, num_vecs, SB::none);
	source_colorvec =
	  source_colorvec.kvslice_from_size({{'n', ev_from.at(1)}}, {{'n', ev_size.at(1)}});
	source_colorvec = SB::phaseColorvecs(source_colorvec, t_source, source_phase);

	// Invert a source and get the time slices
	const auto& get_inv_tslice =
	  [&](int tsource, const SB::Coor<3>& phase, const SB::Tensor<2, SB::Complex>& spins,
	      int ev_from, int ev_size) {
	    // Get num_vecs colorvecs on time-slice t_source
	    const int decay_dir = 3;
	    SB::Tensor<Nd + 3, SB::Complex> source_colorvec = SB::getColorvecs<SB::Complex>(
	      colorvecsSto, u, decay_dir, t_source, 1, ev_from + ev_size, SB::none);
	    source_colorvec = source_colorvec.kvslice_from_size({{'n', ev_from}}, {{'n', ev_size}});
	    source_colorvec = SB::phaseColorvecs(source_colorvec, t_source, phase);

	    const auto order_out = "cSxyztXns";
	    SB::Tensor<Nd + 5, SB::Complex> r(
	      order_out,
	      SB::latticeSize<Nd + 5>(order_out, {{'t', (int)tslices.size()},
						  {'S', Ns},
						  {'s', spins.kvdim().at('s')},
						  {'n', ev_size}}),
	      SB::OnDefaultDevice);
	    const auto call = [&](SB::Tensor<Nd + 5, SB::Complex> tensor, int sink_spin,
				  int first_n) {
	      for (int i = 0; i < tslices.size(); ++i)
	      {
		tensor.kvslice_from_size({{'t', tslices.at(i)}}, {{'t', 1}})
		  .copyTo(r.kvslice_from_size({{'t', i}, {'s', sink_spin}, {'n', first_n}},
					      {{'t', 1}, {'s', 1}}));
	      }
	    };
	    doInversion<SB::Complex>(PP, source_colorvec, t_source, spins, max_rhs, call);
	    return r;
	  };

	// Get num_vecs colorvecs on time-slice t_source
	auto inv_src =
	  get_inv_tslice(t_source, source_phase, dr_right_chroma, ev_from.at(1), ev_size.at(1));

	// Get num_vecs colorvecs on time-slice t_sink
	auto inv_snk =
	  get_inv_tslice(t_sink, sink_phase, dr_g5_left_conj_chroma, ev_from.at(0), ev_size.at(0))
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

	for (int tslice_index = 0; tslice_index < tslices.size(); ++tslice_index)
	{
	  auto call = [&](SB::Tensor<7, SB::Complex> r_chroma, int disp_index, int tfrom, int mfrom) {
	    (void)tfrom;
	    const int msize = r_chroma.kvdim().at('m');
	    const auto& r =
	      SBN::relabel(toTensor(r_chroma.toComplex().template cast<SB::ComplexD>()),
			   {{'N', 'v'}, {'n', 'w'}, {'q', 'r'}, {'s', 's'}});
	    for (int g = 0; g < gammas.size(); ++g)
	    {
	      for (int m = 0; m < msize; ++m)
	      {
		const auto& ti =
		  SBN::slice_kv(r, {{'g', g}, {'m', mfrom + m}}, {{'g', 1}, {'m', 1}});

		const auto& k = SB::Coor<4>{m, disp_index, g, tslice_index};
		auto range = mom_disp_gamma_tslice_to_index.equal_range(k);
		for (auto it = range.first; it != range.second; ++it)
		{
		  SBN::copyTo(ti, SBN::slice_kv(genprops, {{'i', it->second}}, {{'i', 1}}));
		}
	      }
	    }
	  };

	  const auto use_derivP = false;
	  const int max_moms_in_contraction = 1;
	  SB::doMomGammaDisp_contractions<7, Nd + 5, Nd + 5, SB::Complex>(
	    u, inv_snk.kvslice_from_size({{'t', tslice_index}}, {{'t', 1}}),
	    inv_src.kvslice_from_size({{'t', tslice_index}}, {{'t', 1}}), tslices.at(tslice_index),
	    0, 1, moms, gamma_mats, disps, use_derivP, call, "qgmNnst",
	    1 /* max_tslices_in_contraction */, max_moms_in_contraction, inv_src.getDev());
	}
      }

      return genprops;
    }

    // Function call
    void InlineMeas::func(unsigned long update_no, XMLWriter& xml_out) try
    {
      START_CODE();
      const bool pfaffian = params.named_obj.pfaffian;
      const auto& name = pfaffian ? pfaffianName : InlineCorrSuperbEnv::name;
      if (params.param.average_1pt_diagrams)
      {
        QDPIO::cerr << name << ": average_1pt_diagrams=true is unsupported" << std::endl;
        QDP_abort(1);
      }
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

      push(xml_out, pfaffian ? "PfaffianSuperb" : "CorrSuperb");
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

      Hadron::CorrGraphMap_t corr_graph;
      Hadron::CorrPfaffianMap_t plan;
      if (pfaffian)
      {
        if (Layout::numNodes() != 1 || Ns != 4)
          throw std::invalid_argument("Expected one rank and four spins");
        if (params.param.zeroUnsmearedGraphsP || !params.param.genprop_files.empty() ||
            !params.param.disco_files.empty() || colorvecsSto.is_dummy)
          throw std::invalid_argument("Expected real color vectors and smeared fields only");
        if (params.named_obj.corr_file.empty() ||
            std::filesystem::exists(std::filesystem::symlink_status(params.named_obj.corr_file)))
          throw std::invalid_argument("Expected a fresh corr_file");
        plan = Hadron::readCorrPfaffianMap(params.named_obj.corr_pfaffian_file);
        const auto& h = plan.header;
        if (h.version != Hadron::CorrPfaffianFormatVersion &&
            h.version != Hadron::CorrPfaffianEndpointVersion)
          throw std::invalid_argument("Expected a version 2 or 3 Pfaffian map with vertex coefficients");
        if (SB::tovector(QDP::Layout::lattSize()) != h.lattice_size || h.decay_direction != 3 ||
            h.boundary_sign != -1 || h.ensemble != params.param.ensemble ||
            (params.param.Nt_forward != 0 && params.param.Nt_forward != h.time_extent))
          throw std::invalid_argument("Pfaffian map geometry, boundary, ensemble or Nt_forward mismatch");
        write(xml_out, "correlators", h.correlator_count);
        write(xml_out, "terms", static_cast<unsigned long>(plan.term_count));
        write(xml_out, "samples", h.time_extent);
        QDPIO::cout << name << ": read " << h.correlator_count << " correlators, "
                    << plan.term_count << " terms" << std::endl;
      }
      else
      {
        QDPIO::cout << "Opening corr graph " << params.named_obj.corr_graph_file << std::endl;
        Datalib::Binary::BinaryFileReader bin(params.named_obj.corr_graph_file);
        Hadron::read(bin, corr_graph);
        bin.close();
        if (SB::tovector(QDP::Layout::lattSize()) != corr_graph.layout.latt_size)
          throw std::invalid_argument("The lattice size of the corr graph file does not coincide");
      }

      QDPIO::cout << "Opening mesons" << std::endl;
      Datalib::TensorStorage::StorageMeson storage_meson;
      storage_meson.open(params.param.meson_files, nev);
      QDPIO::cout << "Opening baryons" << std::endl;
      Datalib::TensorStorage::StorageBaryon storage_baryon;
      storage_baryon.open(params.param.baryon_files, nev);
      QDPIO::cout << "Opening props" << std::endl;
      Datalib::TensorStorage::StorageProp4 storage_prop;
      storage_prop.open(params.param.prop_files, nev);
      QDPIO::cout << "Opening genprops" << std::endl;
      Datalib::TensorStorage::StorageGenprop4 storage_genprop;
      const bool zero_values_for_outside_t_slices = true;
      storage_genprop.open(params.param.genprop_files, nev, zero_values_for_outside_t_slices);

      Datalib::TensorStorage::StorageDisco storage_disco;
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
	  return get_meson_elementals(storage_meson, colorvecsSto, u, u_smr, meson_keys, perms,
				      do_conj, ev_from, ev_size, dist_labels, guide);
	};
      const auto baryon_callback =
	[&](const std::vector<Hadron::KeyBaryonElementalOperator_t>& baryon_keys,
	    const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
	    const SBN::Coor& ev_from, const SBN::Coor& ev_size, const std::string& dist_labels,
	    const SBN::Tensor& perm) {
	  return get_baryon_elementals(storage_baryon, colorvecsSto, u, u_smr, baryon_keys, perms,
				       do_conj, ev_from, ev_size, dist_labels, perm, pfaffian);
	};
      const auto prop_callback =
	[&](const std::vector<Hadron::KeyProp4ElementalOperator_t>& prop_keys,
	    const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
	    const SBN::Coor& ev_from, const SBN::Coor& ev_size, const std::string& dist_labels,
	    const SBN::Tensor& perm) {
	  return get_prop_elementals(storage_prop, colorvecsSto, u, get_prop, params.param.max_rhs,
				     prop_keys, perms, do_conj, ev_from, ev_size, dist_labels,
				     perm);
	};
      const auto genprop_callback =
	[&](const std::vector<Hadron::KeyGenProp4ElementalOperator_t>& genprop_keys,
	    const std::vector<SBN::Coor>& perms, const std::vector<bool>& do_conj,
	    const SBN::Coor& ev_from, const SBN::Coor& ev_size, const std::string& dist_labels,
	    const SBN::Tensor& perm) {
	  return get_genprop_elementals(storage_genprop, colorvecsSto, u, get_prop,
					params.param.max_rhs, genprop_keys, perms, do_conj, ev_from,
					ev_size, dist_labels, perm);
	};

      const bool zeroUnsmearedGraphsP = params.param.zeroUnsmearedGraphsP;
#    if defined(QDP_IS_QDPJIT) && defined(SUPERBBLAS_USE_GPU)
      SBN::get_default_gpu_device() = SB::detail::get_default_gpu_device();
#    endif
      Datalib::Storage::Correlators corr;
      Hadron::CorrGraphLayout_t layout;
      if (pfaffian)
      {
        checkPfaffianStorage(storage_prop, plan.header);
        checkPfaffianStorage(storage_meson, plan.header);
        checkPfaffianStorage(storage_baryon, plan.header);
        PfaffianTensors tensors(plan, flavor_to_mass, nev, meson_callback, baryon_callback,
                                prop_callback, params.param.propagator_lookup == "direct");
        corr = tensors.evaluate(params.param.t_origin);
        layout = {plan.header.lattice_size, plan.header.decay_direction};
      }
      else
      {
        corr = Hadron::evaluate_graphs_with_superb(
          corr_graph, zeroUnsmearedGraphsP, params.param.average_1pt_diagrams, prop_callback,
          baryon_callback, meson_callback, genprop_callback, flavor_to_mass, nev,
          params.param.t_origin, params.param.Nt_forward, QDPIO::cout, SBN::get_global_mpi_comm(),
          disco_callback);
        layout = corr_graph.layout;
      }
      QDPIO::cout << "Storing the correlation functions" << std::endl;
      if (Layout::nodeNumber() == 0)
        Datalib::Storage::writeCorrelators(corr, params.param.ensemble, layout,
                                          params.param.t_origin, params.named_obj.corr_file);

      // Close colorvecs storage
      SB::closeColorvecStorage(colorvecsSto);

      // Close the namelist output file XMLDAT
      pop(xml_out); // CorrSuperb

      snoop.stop();
      QDPIO::cout << name << ": total time = " << snoop.getTimeInSeconds() << " secs" << std::endl;

      QDPIO::cout << name << ": ran successfully" << std::endl;
#  endif

      END_CODE();
    }
    catch (const std::exception& error)
    {
      QDPIO::cerr << (params.named_obj.pfaffian ? pfaffianName : name)
                  << ": " << error.what() << std::endl;
      QDP_abort(1);
    }
  }   // namespace InlineCorrSuperbEnv

  /*! @} */ // end of group hadron

} // namespace Chroma

#endif // BUILD_SB && BUILD_REDSTAR_DATALIB
