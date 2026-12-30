//____________________________________________________________________________
/*!

\class    genie::ncgamma::Currents

\brief    Hadronic vertices for NC single-photon production, following
          Wang, Alvarez-Ruso and Nieves, PRC 89, 015503 (2014), Sec. II:
          - nucleon NC current J^mu_NC(q) and EM current J^rho_EM(k);
          - N -> Delta(1232) NC current J^{beta mu}_NC(p,q) and EM current
            J^{beta rho}_EM(p,k), with p the nucleon and p + q (p + k) the
            Delta momentum. The first index is the Delta (Rarita-Schwinger)
            index.

          N-Delta vector form factors: Lalakulich-Paschos parametrization
          (as in Hernandez, Nieves, Valverde, PRD 76, 033005), which Wang et al.
          report gives negligible differences from their MAID-based set.
          Axial: Adler model, C3A = 0, C4A = -C5A/4, dipole C5A.
          N -> N(1520) (D13): same structure with opposite parity (gamma5 on the
          axial part) and isospin-1/2 couplings. Vector form factors from the
          MAID2007 helicity amplitudes (Drechsel, Kamalov, Tiator, EPJ A 34, 69),
          inverted with Wang et al. Eqs. (a121520)-(s121520); axial C5A from the
          off-diagonal Goldberger-Treiman relation, dipole with M_A* = 1 GeV,
          C3A = C4A = 0 (as Wang et al.).

\created  December 2026
*/
//____________________________________________________________________________

#ifndef _NC_GAMMA_CURRENTS_H_
#define _NC_GAMMA_CURRENTS_H_

#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaDirac.h"

namespace genie {
namespace ncgamma {

  struct NucleonFF {
    double M     = 0.9389187;
    double MA    = 1.0;     ///< axial dipole mass
    double MD    = 0.84;    ///< vector dipole mass
    double gA    = 1.267;
    double mup   = 2.793;
    double mun   = -1.913;
    double GEn_a = 0.942;   ///< Galster-type G_E^n
    double GEn_b = 4.61;
    double sin2W = 0.231;
  };

  struct DeltaFF {
    double C3V0 = 2.13;     ///< Lalakulich-Paschos vector couplings
    double C4V0 = -1.51;
    double C5V0 = 0.48;
    double MV   = 0.84;     ///< vector mass of the N-Delta form factors
    double C5A0 = 1.00;     ///< Hernandez et al. fit to ANL/BNL
    double MA   = 0.93;
  };

  /// MAID2007 helicity amplitudes A(Q2) = A0 (1 + alpha Q2) exp(-beta Q2), GeV^-1/2.
  struct HelicityAmp { double A0, alpha, beta; };
  struct N1520FF {
    double MR   = 1.520;
    HelicityAmp pA12 = { -0.027,  7.77, 1.09 }, pA32 = { 0.161, 0.69, 2.10 }, pS12 = { -0.0636, 4.19, 3.40 };
    HelicityAmp nA12 = { -0.077, -0.53, 1.55 }, nA32 = { -0.154, 0.58, 1.75 }, nS12 = {  0.0136, 15.7, 1.57 };
    double C5A0 = -2.14;   ///< off-diagonal Goldberger-Treiman (Wang et al. Table I)
    /// Use the proton (alpha, beta) Q2 shape for the neutron amplitudes. This reproduces
    /// the N(1520) curves of Wang et al. (Fig. 3) to ~10%; the MAID2007 neutron Q2
    /// parameters (Table 5 there) give a ~45% smaller proton-target contribution.
    bool neutronProtonQ2Shape = true;
    double MA   = 1.0;
  };

  class Currents {
  public:
    Currents(const NucleonFF & nff, const DeltaFF & dff, const N1520FF & rff = N1520FF())
      : fN(nff), fD(dff), fR(rff) {}

    /// Nucleon NC current J^mu_NC(q); nucleon = +1 (p), -1 (n).
    Mat4 NucleonNC(int mu, const Vec4 & q, int nucleon) const;
    /// Nucleon EM current for a photon of incoming momentum k (real photon,
    /// form factors at q^2 = 0): gamma^rho F1 + i/(2M) sigma^{rho nu} k_nu F2.
    Mat4 NucleonEM(int rho, const Vec4 & k, int nucleon) const;

    /// N -> Delta NC current J^{beta mu}_NC(p, q), Delta momentum p + q.
    Mat4 DeltaNC(int beta, int mu, const Vec4 & p, const Vec4 & q) const;
    /// N -> Delta EM current J^{beta rho}_EM(p, k), Delta momentum p + k,
    /// real photon (form factors at q^2 = 0).
    Mat4 DeltaEM(int beta, int rho, const Vec4 & p, const Vec4 & k) const;

    /// N -> N(1520) NC current J^{beta mu}_NC(p, q), resonance momentum p + q.
    Mat4 N1520NC(int beta, int mu, const Vec4 & p, const Vec4 & q, int nucleon) const;
    /// N -> N(1520) EM current J^{beta rho}_EM(p, k), real photon.
    Mat4 N1520EM(int beta, int rho, const Vec4 & p, const Vec4 & k, int nucleon) const;
    /// EM transition form factors C3,C4,C5 of N -> N(1520) at Q2 = -q2 (nucleon = +1 p, -1 n).
    void N1520VectorFF(double Q2, int nucleon, double & C3, double & C4, double & C5) const;

    const NucleonFF & NFF() const { return fN; }
    const DeltaFF   & DFF() const { return fD; }

  private:
    void NucleonFormFactors(double q2, int nucleon, double & F1t, double & F2t, double & FAt) const;
    void DeltaVectorFF(double q2, double & C3, double & C4, double & C5) const;
    /// Common vector structure [C3/M (g k-slash - k^b g^m) + C4/M^2 (...) + C5/M^2 (...)]
    Mat4 DeltaVectorStructure(int beta, int mu, const Vec4 & p, const Vec4 & k,
                              double C3, double C4, double C5) const;

    NucleonFF fN;
    DeltaFF   fD;
    N1520FF   fR;
  };

} // ncgamma namespace
} // genie namespace

#endif // _NC_GAMMA_CURRENTS_H_
