//____________________________________________________________________________
/*!

\class    genie::NCGammaPXSec

\brief    NC single-photon production off a nucleon, nu N -> nu N gamma, at
          amplitude level: nucleon pole and crossed pole, Delta(1232) and
          crossed Delta (Wang, Alvarez-Ruso and Nieves), and anomalous
          t-channel pi0 (Wang et al.), omega and rho (Hill) exchange, all
          interfering. Used together with an NC-only veto of Delta -> N gamma
          in the RES decays (event generator list Default+NCGamma) to avoid
          double counting. Also includes N(1520) (direct and crossed) and an
          optional in-medium direct Delta (Pauli-blocked width, Oset-Salcedo
          Im Sigma) evaluated at the local nuclear density; Integral() averages
          it over the nuclear density profile. N(1440) and N(1535) are omitted
          (negligible in Wang et al.).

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

#ifndef _NC_GAMMA_PXSEC_H_
#define _NC_GAMMA_PXSEC_H_

#include <memory>

#include <TVector3.h>

#include "Framework/EventGen/XSecAlgorithmI.h"
#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaAmplitude.h"

namespace genie {

class NCGammaPXSec : public XSecAlgorithmI {

public:
  NCGammaPXSec();
  NCGammaPXSec(string config);
  virtual ~NCGammaPXSec();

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
                           const TVector3 & kgamma, const TVector3 & nhat_l,
                           double density = 0.) const;

  /// Local nucleon density [fm^-3] at the hit-nucleon radius stored in the
  /// interaction, or 0 if the in-medium Delta is off or the target is free.
  double LocalDensity(const Interaction * i) const;

  /// Kinematics (E_l, N' 4-momentum) matching FreeNucleonD5XSec.
  ncgamma::Kine FreeNucleonKine(double Ev, const TVector3 & kgamma,
                                const TVector3 & nhat_l) const;

  double EgammaMin   (void) const { return fEgammaMin; }
  double NucleonMass (void) const { return fAmp->Mass(); }

private:
  void LoadConfig(void);

  std::unique_ptr<ncgamma::NCGammaAmplitude> fAmp;
  double fEgammaMin;   ///< photon energy cut (infrared divergence), GeV
  double fIntRelTol;   ///< relative tolerance of the 4-d integration
  int    fIntMaxEval;  ///< max integrand evaluations per Integral() call
  bool   fInMedium;    ///< in-medium direct Delta
  int    fNRadial;     ///< radial quadrature points for the density average in Integral()
};

}       // genie namespace
#endif  // _NC_GAMMA_PXSEC_H_
