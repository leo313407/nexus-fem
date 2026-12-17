#pragma once
#include <nexus/Material.hpp>
class CrossSection : public Nexus::ScalarMaterial {
  public:
    static Nexus::Parameters validParams();
    explicit CrossSection(const Nexus::Parameters &);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point, Nexus::Point) const;

  private:
    Nexus::ScalarInput temperature_;
    double reference_, base_, slope_;
};
