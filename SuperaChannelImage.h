/**
 * \file SuperaChannelImage.h
 *
 * \brief Stores recob::Wire signals as sparse 2D tensors indexed by (readout channel, tick).
 *
 * One tensor per readout plane index (ProjectionID = plane number), covering every channel
 * and the full readout window. Unlike SuperaWire, it never maps a channel to a single
 * wire, so channels that read several wire/strip segments (wrapped wires in PDSP,
 * strips split across TPCs in PDVD) are stored once, losslessly. The channel -> segment
 * geometry needed for a 3D->2D projector can be written to a text file (GeometryFile).
 *
 * Optional outputs:
 *  - ChannelStatusProducer: per-plane 1-row tensor with value 1 = bad, 2 = noisy,
 *    3 = not present (good channels are not stored).
 */
#ifndef __SUPERACHANNELIMAGE_H__
#define __SUPERACHANNELIMAGE_H__

#include "FMWKInterface.h"
#include "SuperaBase.h"
#include "larcv/core/DataFormat/ImageMeta.h"

namespace larcv {

  class SuperaChannelImage : public SuperaBase {

  public:
    SuperaChannelImage(const std::string name = "SuperaChannelImage");
    ~SuperaChannelImage() {}

    void configure(const PSet&);
    void initialize();
    bool process(IOManager& mgr);
    void finalize();

  private:
    void build_layout();
    void dump_geometry(const std::string& fname) const;

    std::string _output_producer;
    std::string _status_producer;
    std::string _geometry_file;
    size_t _time_compression;
    size_t _num_ticks_cfg;
    double _adc_threshold;

    bool _layout_ready;
    size_t _num_ticks;
    size_t _num_channels;
    std::vector<int> _ch_plane;            ///< channel -> plane index (-1: no wire)
    std::vector<larcv::ImageMeta> _meta_v; ///< one meta per plane index
    size_t _n_overflow;                    ///< samples beyond the configured window
  };

  class SuperaChannelImageProcessFactory : public ProcessFactoryBase {
  public:
    SuperaChannelImageProcessFactory()
    {
      ProcessFactory::get().add_factory("SuperaChannelImage", this);
    }
    ~SuperaChannelImageProcessFactory() {}
    ProcessBase* create(const std::string instance_name)
    {
      return new SuperaChannelImage(instance_name);
    }
  };

}
#endif
