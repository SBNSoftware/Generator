//____________________________________________________________________________
/*!

\class    genie::ncgamma::NCGammaAmplitude

\brief    NC single-photon emission off a free nucleon,
          nu(k) N(p) -> nu(k') N(p') gamma(k_gamma), in the nucleon rest frame.

          Sums the enabled diagram terms (NCGammaTerms.h) into Gamma^{mu rho},
          contracts with the lepton tensor and applies the 2 -> 3 phase space
          (Wang, Alvarez-Ruso and Nieves, PRC 89, 015503, Eq. (1)). Terms in the
          same interference group are added coherently; groups add
          incoherently, which implements the MesonInterference and
          DeltaInterference switches.

\created  December 2026
*/
//____________________________________________________________________________

#ifndef _NC_GAMMA_AMPLITUDE_H_
#define _NC_GAMMA_AMPLITUDE_H_

#include <memory>
#include <vector>

#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaPropagators.h"
#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaTerms.h"

namespace genie {
namespace ncgamma {

  struct Params {
    NucleonFF   nucleon;
    DeltaFF     delta;
    N1520FF     n1520;
    MesonParams meson;
    double MDelta = 1.232;
    double fstar  = 2.14;      ///< pi N Delta coupling (Delta width)
    double mpiW   = 0.13957;   ///< pion mass in the Delta width
    double alpha  = 1. / 137.03599976;
    double GF     = 1.16639e-5;
    double GammaN1520 = 0.115;  ///< N(1520) width at the pole
    bool doNP = true, doPiEx = true, doOmega = true, doRho = true, doDelta = true, doN1520 = true;
    bool deltaInMedium = true;      ///< in-medium direct Delta when Kine::density > 0
    bool mesonInterference = true;  ///< false: |omega + rho|^2 added separately (as Hill)
    bool deltaInterference = true;  ///< false: |Delta + C Delta|^2 added separately
  };

  class NCGammaAmplitude {
  public:
    explicit NCGammaAmplitude(const Params & par = Params());

    /// Kinematics from the incoming neutrino 3-momentum, the photon
    /// 3-momentum and the outgoing neutrino direction; E' from energy conservation.
    Kine MakeKine(const std::array<double,3> & k3,
                  const std::array<double,3> & kg3,
                  const std::array<double,3> & nhat) const;

    /// d^5 sigma / (dE_gamma dOmega_gamma dOmega_nu'), GeV^-3 sr^-2.
    /// nucleon = +1 proton, -1 neutron.
    double D5XSec(const Kine & kin, int nucleon, bool antinu) const;

    /// Gamma^{mu rho} summed over the terms of one interference group (-1: all terms).
    GammaSet Gamma(const Kine & kin, int nucleon, int group = -1) const;
    /// L_{mu sigma} T^{mu sigma} for one GammaSet.
    double ContractLT(const GammaSet & G, const Kine & kin, bool antinu) const;
    /// Physical L.T: sum over interference groups.
    double ContractLT(const Kine & kin, int nucleon, bool antinu) const;

    double Mass() const { return fPar.nucleon.M; }
    const Params & Par() const { return fPar; }
    const std::vector<std::unique_ptr<Term>> & Terms() const { return fTerms; }

  private:
    Params fPar;
    std::unique_ptr<Currents> fCur;
    std::unique_ptr<N1520Width> fN1520Width;
    std::vector<std::unique_ptr<Term>> fTerms;
    std::vector<int> fGroups;
  };

} // ncgamma namespace
} // genie namespace

#endif // _NC_GAMMA_AMPLITUDE_H_
