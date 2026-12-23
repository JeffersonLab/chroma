// Private adapter between Chroma's SUPERB callbacks and the DataLib determinant kernel.
#pragma once

#include <datalib/graph/corr_pfaffian.h>
#include <datalib/storage/corr_output.h>
#include <datalib/superb/pfaffian_sum.h>
#include <datalib/superb/superb_contractions.h>
#include <cmath>
#include <limits>
#include <iostream>

namespace Chroma::InlineCorrSuperbEnv
{
  // SDB shapes only describe projected axes. Check the physical lattice
  // against the metadata before accepting a cached tensor.
  template<class Storage>
  void checkPfaffianStorage(Storage& storage, const Hadron::CorrPfaffianHeader& h)
  {
    if (storage.is_dummy)
      throw std::invalid_argument("Dummy tensors are unsupported");
    for (auto& store : storage.db_stores)
    {
      std::string metadata;
      if (store.db.getUserdata(metadata) != 0)
        throw std::runtime_error("Cannot read Pfaffian tensor metadata");
      std::istringstream input(metadata);
      Datalib::Serial::XMLReader xml(input);
      std::vector<int> lattice;
      int decay;
      read(xml, "/DBMetaData/lattSize", lattice);
      read(xml, "/DBMetaData/decay_dir", decay);
      if (lattice != h.lattice_size || decay != h.decay_direction)
        throw std::invalid_argument("SDB lattice does not match the Pfaffian map");
    }
  }

  // Each open slot has four spins and n modes. Keep the backing buffers
  // alive until all terms referencing the same elemental have been evaluated.
  class PfaffianTensors
  {
    using Vertex = Hadron::HadronDispVertex_t;
    using Tensor = std::vector<std::complex<double>>;
    const Hadron::CorrPfaffianMap_t& plan;
    const Hadron::FlavorToMassMap& masses;
    const int n;
    const bool direct;
    Hadron::meson_elementals_callback mesons;
    Hadron::baryon_elementals_callback baryons;
    Hadron::prop_elementals_callback props;
    Datalib::Model::MapObject<Vertex, std::map<int, Tensor>> elementals;
    std::map<std::tuple<std::string, int, int>, Tensor> propagators;

    static Tensor host(const SBN::Tensor& source, const std::string& order)
    {
      auto result = SBN::make_sure(source, order, SBN::Options::Distribution::Default,
                                   SBN::Options::Alloc::Host, SBN::Options::TightView::True);
      const auto* p = SBN::data(result);
      Tensor buffer(p, p + SBN::volume(result.size));
      for (auto value : buffer)
        if (!std::isfinite(std::abs(value)))
          throw std::runtime_error("Nonfinite Pfaffian input tensor");
      return buffer;
    }

    // Contract the derivative label i only. SBN's first label varies
    // fastest. The dense kernel wants the final (spin, mode) slot fastest.
    Tensor build(const Vertex& v, int time) const
    {
      const auto& flavors = plan.vertex_coeff_map[v];
      if (flavors.size() != 1 || !flavors.begin()->second.size())
        throw std::invalid_argument("Expected a single flavor-color coefficient table for " + v.name);
      const auto& derivatives = flavors.begin()->second;
      const bool baryon = v.type == 'B';
      const int rank = baryon ? 3 : 2;
      const int count = derivatives.size();
      std::vector<Hadron::KeyMesonElementalOperator_t> mk;
      std::vector<Hadron::KeyBaryonElementalOperator_t> bk;
      Tensor weights(derivatives.size() * (baryon ? 64 : 16));
      int i = 0;
      for (const auto& [path, spins] : derivatives)
      {
        if (path.derivs.size() != rank)
          throw std::invalid_argument("Wrong Pfaffian derivative rank for " + v.name);
        using Hadron::detail::checkZero;
        if (baryon)
        {
          auto& key = bk.emplace_back();
          key.t_slice = time;
          key.mom = -v.mom;
          key.phasing = Hadron::detail::get_baryon_phasing(v);
          key.left = checkZero(path.derivs[1].deriv);
          key.middle = checkZero(path.derivs[2].deriv);
          key.right = checkZero(path.derivs[3].deriv);
        }
        else
        {
          auto& key = mk.emplace_back();
          key.t_slice = time;
          key.mom = v.creation_op ? v.mom : -v.mom;
          key.phasing_source = Hadron::detail::get_meson_phasing_source(v);
          key.phasing_sink = -Hadron::detail::get_meson_phasing_sink(v);
          key.displacement = checkZero(path.derivs[2].deriv);
        }
        // Creation phases are already in the weights. Only the spatial
        // baryon tensor is conjugated by the callback for a creation vertex.
        for (const auto& [spin, weight] : spins)
        {
          if (spin.diracs.size() != rank)
            throw std::invalid_argument("Wrong Pfaffian spin rank for " + v.name);
          std::size_t offset = i;
          for (int slot = rank; slot >= 1; --slot)
          {
            const int s = spin.diracs[slot];
            if (s < 0 || s >= 4)
              throw std::invalid_argument("Invalid Dirac index for " + v.name);
            offset = offset * 4 + s;
          }
          weights.at(offset) = weight;
        }
        ++i;
      }

      if (baryon)
      {
        auto modes = baryons(bk, std::vector<SBN::Coor>(count, {0, 1, 2}),
                             std::vector<bool>(count, v.creation_op), {0, 0, 0}, {n, n, n}, "i", {});
        auto spins = SBN::toTensor(weights, "rsti", {{'r',4}, {'s',4}, {'t',4}, {'i',count}});
        return host(SBN::contract(modes, spins, "vwxrst"), "xtwsvr");
      }
      auto modes = mesons(mk, std::vector<SBN::Coor>(count, {0, 1}),
                          std::vector<bool>(count, false), {0, 0}, {n, n}, "i", {});
      auto spins = SBN::toTensor(weights, "rsi", {{'r',4}, {'s',4}, {'i',count}});
      return host(SBN::contract(modes, spins, "vwrs"), "wsvr");
    }

  public:
    PfaffianTensors(const Hadron::CorrPfaffianMap_t& map, const Hadron::FlavorToMassMap& labels,
                    int num_vecs, Hadron::meson_elementals_callback m,
                    Hadron::baryon_elementals_callback b, Hadron::prop_elementals_callback p,
                    bool direct_lookup)
      : plan(map), masses(labels), n(num_vecs), direct(direct_lookup), mesons(std::move(m)), baryons(std::move(b)),
        props(std::move(p))
    {
      if (n < 1 || n > std::numeric_limits<int>::max() / 4 / 4 / n)
        throw std::invalid_argument("Invalid Pfaffian vector count");
      for (const auto& v : plan.vertices)
      {
        if (!v.smearedP || (v.type != 'B' && v.type != 'M') || !plan.vertex_coeff_map.exist(v))
          throw std::invalid_argument("Expected a smeared meson or baryon with coefficients");
        if (v.phasings.empty() || std::any_of(v.phasings.begin(), v.phasings.end(),
            [](const auto& phase) { return phase != Datalib::Model::zero_mom(); }))
          throw std::invalid_argument("PFAFFIAN_SUPERB requires explicit zero phasings");
        elementals.insert(v, {});
      }
    }

    int dimension() const { return 4 * n; }

    const Tensor& elemental(const Vertex& v, int time)
    {
      auto& cache = elementals[v];
      if (auto it = cache.find(time); it != cache.end())
        return it->second;
      return cache.emplace(time, build(v, time)).first->second;
    }

    const Tensor& propagator(char flavor, int tq, int tbar)
    {
      if (!masses.count(flavor))
        throw std::invalid_argument(std::string("No propagator for flavor ") + flavor);
      const auto id = std::make_tuple(masses.at(flavor), tq, tbar);
      if (auto it = propagators.find(id); it != propagators.end())
        return it->second;
      // Redstar tries the reversed key with gamma5 hermiticity first.
      // CORR_SUPERB can read the direct estimate for the same line. On a
      // finite-precision SDB the two estimates can differ. Either request
      // falls back to the other key, then to the supplied Chroma solver.
      Hadron::KeyProp4ElementalOperator_t key;
      key.mass_label = masses.at(flavor);
      key.t_slice = direct ? tq : tbar;
      key.t_source = direct ? tbar : tq;
      key.phasing_source = key.phasing_sink = Datalib::Model::zero_mom();
      const auto axes = direct ? SBN::Coor{0, 1, 2, 3} : SBN::Coor{1, 0, 3, 2};
      auto p = props({key}, {axes}, {!direct}, {0, 0, 0, 0}, {n, n, 4, 4}, "i", {});
      return propagators.emplace(id, host(p, "wsvri")).first->second;
    }

    Datalib::Storage::Correlators evaluate(int origin)
    {
      const auto& h = plan.header;
      const int T = h.lattice_size.at(3);
      if (origin < 0 || origin >= T)
        throw std::invalid_argument("Expected t_origin in the lattice time range");
      Datalib::Storage::Correlators results;
      Hadron::PfaffianBaryonCache baryons;
      for (const auto& corr : plan.corrs)
      {
        const Hadron::PfaffianSum contraction(corr, h);
        const auto& points = corr.key.npoint.ref();
        if (points.size() != 2 || points[0].t_slice != -2 ||
            points[1].t_slice < 0 || points[1].t_slice >= T)
          throw std::invalid_argument("Expected two-point sink -2 and a fixed source time");
        const auto times = Hadron::detail::get_t_slices(corr.key, origin, h.time_extent, T);
        Tensor values;
        for (const auto& slice : times)
        {
          const Datalib::Model::Array1dO<int> absolute(slice);
          const auto sum = contraction.evaluate(absolute, *this, &baryons);
          if (!std::isfinite(std::abs(sum)))
            throw std::runtime_error("Nonfinite Pfaffian correlator");
          values.push_back(Hadron::detail::flipAntiBC(corr.counts.ref(), slice) ? -sum : sum);
        }
        results.insert(corr.key, values);
        std::cout << "PFAFFIAN_SUPERB: evaluated " << results.size() << "/"
                  << h.correlator_count << std::endl;
      }
      if (baryons.misses())
        std::cout << "Pfaffian transformed sinks built=" << baryons.misses()
                  << " reused=" << baryons.hits() << std::endl;
      return results;
    }
  };
}
