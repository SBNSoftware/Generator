//____________________________________________________________________________
/*!

\class    genie::NCGammaNonResPXSec

\brief    Non-resonant NC single-photon production, nu N -> nu N gamma:
          nucleon-pole, crossed nucleon-pole and anomalous t-channel pi0
          exchange terms of Wang, Alvarez-Ruso and Nieves, and the anomalous
          t-channel omega and rho exchange terms of Hill. The Delta and N*
          terms are left to the RES models (Delta -> N gamma decays), so
          resonant/non-resonant interference is not included.

          XSec() returns d^5sigma / (dE_gamma dOmega_gamma dOmega_l) in the
          hit-nucleon rest frame (kPSEgOlOgfE). The final-state neutrino and
          photon LAB 4-momenta are read from Kinematics::FSLeptonP4() and
          Kinematics::HadSystP4(). Bound nucleons are treated as free,
          on-shell nucleons in their rest frame.

\ref      E. Wang, L. Alvarez-Ruso and J. Nieves, PRC 89, 015503 (2014);
          R. J. Hill, PRD 81, 013008 (2010)

\created  December 2026
*/
//____________________________________________________________________________

#ifndef _NC_GAMMA_NONRES_PXSEC_H_
#define _NC_GAMMA_NONRES_PXSEC_H_

#include <memory>

#include <TVector3.h>

#include "Framework/EventGen/XSecAlgorithmI.h"
#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaNonResAmplitude.h"

namespace genie {

class NCGammaNonResPXSec : public XSecAlgorithmI {

public:
  NCGammaNonResPXSec();
  NCGammaNonResPXSec(string config);
  virtual ~NCGammaNonResPXSec();

  // XSecAlgorithmI interface
  double XSec            (const Interaction * i, KinePhaseSpace_t k) const;
  double Integral        (const Interaction * i) const;
  bool   ValidProcess    (const Interaction * i) const;
  bool   ValidKinematics (const Interaction * i) const;

  void Configure(const Registry & config);
  void Configure(string config);

  /// Free-nucleon d^5sigma/(dE_gamma dOmega_gamma dOmega_l) in the nucleon
  /// rest frame, for a neutrino of energy Ev along +z. Zero below EgammaMin.
  double FreeNucleonD5XSec(int nucleon_pdg, bool antinu, double Ev,
                           const TVector3 & kgamma, const TVector3 & nhat_l) const;

  /// Kinematics (E_l, N' 4-momentum) matching FreeNucleonD5XSec.
  ncgamma::Kine FreeNucleonKine(double Ev, const TVector3 & kgamma,
                                const TVector3 & nhat_l) const;

  double EgammaMin   (void) const { return fEgammaMin; }
  double NucleonMass (void) const { return fAmp->Mass(); }

private:
  void LoadConfig(void);

  std::unique_ptr<ncgamma::NCGammaNonResAmplitude> fAmp;
  double fEgammaMin;   ///< photon energy cut (infrared divergence), GeV
  double fIntRelTol;   ///< relative tolerance of the 4-d integration
  int    fIntMaxEval;  ///< max integrand evaluations per Integral() call
};

}       // genie namespace
#endif  // _NC_GAMMA_NONRES_PXSEC_H_
