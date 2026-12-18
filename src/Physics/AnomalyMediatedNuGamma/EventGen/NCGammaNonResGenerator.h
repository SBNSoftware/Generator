//____________________________________________________________________________
/*!

\class    genie::NCGammaNonResGenerator

\brief    Generates kinematics and the primary final state (nu', N', gamma and
          the remnant nucleus) for non-resonant NC single-photon production,
          using genie::NCGammaNonResPXSec. Sampling is done in the hit-nucleon
          rest frame in (ln E_gamma, Omega_gamma, Omega_l) by accept/reject.
          Pauli blocking (genie::PauliBlocker's k_F) rejects and resamples the
          kinematics, so it shapes the spectra but does not reduce the rate.

\created  December 2026
*/
//____________________________________________________________________________

#ifndef _NC_GAMMA_NONRES_GENERATOR_H_
#define _NC_GAMMA_NONRES_GENERATOR_H_

#include <map>
#include <tuple>

#include "Physics/Common/HadronicSystemGenerator.h"

namespace genie {

class NCGammaNonResPXSec;
class PauliBlocker;

class NCGammaNonResGenerator : public HadronicSystemGenerator {

public:
  NCGammaNonResGenerator();
  NCGammaNonResGenerator(string config);
 ~NCGammaNonResGenerator();

  void ProcessEventRecord(GHepRecord * evrec) const;

  void Configure(const Registry & config);
  void Configure(string config);

private:
  void   LoadConfig (void);
  double MaxWeight  (const NCGammaNonResPXSec * model, int nucpdg, bool anti, double Ev) const;
  double Weight     (const NCGammaNonResPXSec * model, int nucpdg, bool anti, double Ev,
                     const double * u, TVector3 & kg, TVector3 & nl) const;

  double fSafetyFactor;  ///< multiplies the scanned maximum weight
  int    fNScan;         ///< random points used to find the maximum weight
  double fEvBinWidth;    ///< width of the energy bins of the maximum-weight cache, GeV
  int    fMaxIterations; ///< accept/reject attempts before giving up
  bool   fDoPauliBlocking;  ///< reject kinematics with |p_N'| < k_F
  const PauliBlocker * fPauliBlocker;

  mutable std::map<std::tuple<int,bool,int>, double> fMaxCache;
};

}      // genie namespace
#endif // _NC_GAMMA_NONRES_GENERATOR_H_
