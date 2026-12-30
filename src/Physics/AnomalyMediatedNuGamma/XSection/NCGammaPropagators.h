//____________________________________________________________________________
/*!

\namespace genie::ncgamma

\brief    Propagators for NC single-photon production.

          Spin-3/2: we follow the prescription of Wang, Alvarez-Ruso and
          Nieves, PRC 89, 015503 (2014), Eqs. (DP-CDP) and (spin32): the
          conventional Rarita-Schwinger projector P^{mu nu} with conventional
          (not Pascalutsa "consistent") N-Delta vertices. This choice was made
          to allow direct validation against their published results. Other
          prescriptions differ by contact terms; the difference matters mainly
          off shell (crossed Delta and the tails of the direct Delta) and is a
          candidate systematic.

          Delta width: energy-dependent P-wave Gamma_Delta(s) with f* = 2.14
          in the direct (s-channel) term; no width (+i epsilon) in the crossed
          term. In-medium option for the direct Delta (Wang et al. Sec. III.B):
          1/(sqrt(s)+M) 1/(sqrt(s)-M + i(Gamma_Pauli/2 - Im Sigma)), with the
          Nieves approximation for the Pauli-blocked width and the Oset-Salcedo
          Im Sigma_Delta (NPA 468, 631), following GENIE's AlvarezRusoCOHPiPDXSec;
          the Delta mass is kept at its free value, as Wang et al. do.

          N(1520) width: Wang et al. Appendix C, channels N pi (L=2), Delta pi
          (L=0,2) and N rho (L=0,2), with vacuum spectral functions for the
          unstable Delta and rho.

\created  December 2026
*/
//____________________________________________________________________________

#ifndef _NC_GAMMA_PROPAGATORS_H_
#define _NC_GAMMA_PROPAGATORS_H_

#include <vector>

#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaDirac.h"

namespace genie {
namespace ncgamma {

  /// Numerator of the spin-1/2 propagator, P-slash + M.
  Mat4 Spin12Numerator(const Vec4 & P, double M);

  /// Numerator of the spin-3/2 propagator with upper indices, P^{alpha beta}:
  /// -(P-slash + M)[g - gamma gamma/3 - 2 P P/(3M^2) + (P gamma - gamma P)/(3M)].
  Mat4 Spin32Numerator(int alpha, int beta, const Vec4 & P, double M);

  /// Delta(1232) width in its rest frame, Wang et al. Eq. for Gamma_Delta(s).
  double DeltaWidth(double s, double MN, double mpi, double fstar);

  /// Pauli-blocked Delta width at nucleon density rho [fm^-3] (Nieves approximation).
  double DeltaPauliWidth(double s, double rho, double MN, double mpi, double fstar);
  /// -Im Sigma_Delta [GeV] at density rho [fm^-3] (Oset-Salcedo), as a function of s.
  double DeltaMinusImSigma(double s, double rho, double MN, double mpi);

  /// Energy-dependent N(1520) width, tabulated at construction.
  class N1520Width {
  public:
    N1520Width(double MR = 1.520, double Gamma0 = 0.115, double MN = 0.9389187,
               double mpi = 0.13957, double MDelta = 1.232, double fstar = 2.14);
    double operator()(double W) const;
  private:
    double fWmin, fdW; std::vector<double> fTab;
  };

} // ncgamma namespace
} // genie namespace

#endif // _NC_GAMMA_PROPAGATORS_H_
