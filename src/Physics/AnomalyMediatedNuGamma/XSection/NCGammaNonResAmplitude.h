//____________________________________________________________________________
/*!

\class    genie::NCGammaNonResAmplitude

\brief    Non-resonant NC single-photon emission off a free nucleon,
          nu(k) N(p) -> nu(k') N(p') gamma(k_gamma), in the nucleon rest frame.

          Implements the nucleon-pole (NP), crossed nucleon-pole (CNP) and
          anomalous t-channel pion-exchange (piEx) amplitudes of Wang,
          Alvarez-Ruso and Nieves, plus the anomalous t-channel omega and rho
          exchange terms of Hill (from the gauged Wess-Zumino-Witten term of
          Harvey, Hill and Hill). The omega/rho amplitudes use the same
          Feynman rules that reproduce Wang et al.'s piEx amplitude from Hill's
          Lagrangian, which fixes their sign relative to NP. The Delta(1232)
          and N* terms are not included: GENIE produces Delta -> N gamma
          through RES, so resonant/non-resonant interference is neglected.

          Conventions follow the paper: g = (+,-,-,-), epsilon_{0123} = +1,
          Dirac representation, u-bar u = 2M. Units are GeV.

\ref      E. Wang, L. Alvarez-Ruso and J. Nieves, PRC 89, 015503 (2014),
          arXiv:1311.2151; R. J. Hill, PRD 81, 013008 (2010), arXiv:0905.0291;
          J. A. Harvey, C. T. Hill and R. J. Hill, PRL 99, 261601 (2007)

\created  December 2026
*/
//____________________________________________________________________________

#ifndef _NC_GAMMA_NONRES_AMPLITUDE_H_
#define _NC_GAMMA_NONRES_AMPLITUDE_H_

#include <array>
#include <complex>

namespace genie {
namespace ncgamma {

  using cplx = std::complex<double>;
  using Mat4 = std::array<cplx, 16>; ///< row-major 4x4 Dirac matrix
  using Vec4 = std::array<double, 4>; ///< contravariant (E, px, py, pz)

  struct Params {
    double M      = 0.9389187;  ///< nucleon mass (p, n average)
    double mpi    = 0.1349766;  ///< pi0 mass
    double fpi    = 0.0924;     ///< pion decay constant
    double gA     = 1.267;
    double MA     = 1.0;        ///< axial dipole mass
    double MD     = 0.84;       ///< vector dipole mass
    double mup    = 2.793;
    double mun    = -1.913;
    double GEn_a  = 0.942;      ///< Galster-type G_E^n parameters
    double GEn_b  = 4.61;
    double sin2W  = 0.231;
    double alpha  = 1. / 137.03599976;
    double GF     = 1.16639e-5; ///< GeV^-2
    bool   doNP   = true;       ///< NP + CNP
    bool   doPiEx = true;       ///< anomalous t-channel pi0 exchange
    bool   doOmega = true;      ///< anomalous t-channel omega exchange
    bool   doRho   = true;      ///< anomalous t-channel rho0 exchange
    bool   mesonInterference = true; ///< false: |NP+piEx|^2 + |omega+rho|^2 (as in Hill)
    double mOmega  = 0.78266;
    double mRho    = 0.77526;
    double gPrime  = 20./3.;    ///< omega-Z-gamma coupling g' (Hill: 3g'/2 = g_omegaNN)
    double gOmegaNN = 10.;
    double gRho    = 6.;        ///< rho-Z-gamma coupling g
    double gRhoNN  = 3.;        ///< g/2
    double MAnom   = 1.2;       ///< form factor at the meson-Z-gamma vertex, 1/(1 - q^2/MAnom^2)
    double LambdaNN = 1.5;      ///< form factor at the meson-N-N vertex, 1/(1 - t/Lambda^2)
  };

  /// Amplitude terms, combinable as a bit mask.
  enum Term : unsigned { kNP = 1, kPiEx = 2, kOmega = 4, kRho = 8, kAll = 15 };

  /// Kinematics of one 2 -> 3 configuration in the nucleon rest frame.
  struct Kine {
    Vec4 k, kp, kg, p, pp; ///< nu, nu', gamma, N, N'
    double jacobian = 0;   ///< |d(E_final)/dE'| used to remove delta(E)
    bool   valid    = false;
  };

  class NCGammaNonResAmplitude {
  public:
    explicit NCGammaNonResAmplitude(const Params & par = Params());

    double Mass() const { return fPar.M; }

    /// Build kinematics from the incoming neutrino 3-momentum, the photon
    /// 3-momentum and the outgoing neutrino direction (unit vector);
    /// E' follows from energy conservation.
    Kine MakeKine(const std::array<double,3> & k3,
                  const std::array<double,3> & kg3,
                  const std::array<double,3> & nhat) const;

    /// d^5 sigma / (dE_gamma dOmega_gamma dOmega_nu'), GeV^-3 sr^-2.
    /// nucleon = +1 proton, -1 neutron; antinu selects the lepton tensor.
    double D5XSec(const Kine & kin, int nucleon, bool antinu) const;

    /// L_{mu sigma} T^{mu sigma} for the enabled terms in `terms` (exposed for tests).
    double ContractLT(const Kine & kin, int nucleon, bool antinu, unsigned terms = kAll) const;

    /// Amputated amplitude Gamma^{mu rho} of the enabled terms in `terms` (exposed for tests).
    Mat4 Gamma(int mu, int rho, const Kine & kin, int nucleon, unsigned terms = kAll) const;

    /// Elastic NC current matrix J_NC^mu(q) (exposed for tests).
    Mat4 JNC(int mu, const Vec4 & q, int nucleon) const;

    /// Dirac algebra helpers (exposed for tests).
    static Mat4 Mul  (const Mat4 & a, const Mat4 & b);
    static Mat4 Add  (const Mat4 & a, const Mat4 & b);
    static Mat4 Scale(const Mat4 & a, cplx s);
    static Mat4 Bar  (const Mat4 & a); ///< gamma0 a^dagger gamma0
    static cplx Trace(const Mat4 & a);
    static cplx TraceMul(const Mat4 & a, const Mat4 & b); ///< Tr[a b]
    Mat4 Slash(const Vec4 & v) const;
    const Mat4 & G (int mu) const { return fG[mu]; }
    const Mat4 & G5()       const { return fG5; }
    static double Dot(const Vec4 & a, const Vec4 & b);
    static double LeviCivitaUp(int a, int b, int c, int d); ///< eps^{abcd}, eps^{0123} = -1

  private:
    unsigned Enabled(unsigned terms) const;
    void FormFactors(double q2, int nucleon,
                     double & F1t, double & F2t, double & FAt) const;
    Mat4 JEMminus(int rho, const Vec4 & kg, int nucleon) const; ///< J_EM^rho(-k_gamma)

    Params fPar;
    std::array<Mat4,4> fG;
    Mat4 fG5, fI;
    std::array<std::array<Mat4,4>,4> fSigma; ///< sigma^{mu nu}
  };

} // ncgamma namespace
} // genie namespace

#endif // _NC_GAMMA_NONRES_AMPLITUDE_H_
