//____________________________________________________________________________
/*!

\class    genie::ncgamma::Term

\brief    One family of diagrams contributing to the amputated amplitude
          Gamma^{mu rho} of Z*(q) N(p) -> N(p') gamma(k_gamma), with mu the Z
          index and rho the photon index (Wang, Alvarez-Ruso and Nieves,
          PRC 89, 015503, Eq. (amplitude)). Direct (s-channel) and crossed
          (u-channel) diagrams of the same intermediate particle live in one
          term, so gauge-invariant pairs are kept together.

          NucleonPoleTerm   : NP + CNP
          DeltaPoleTerm     : Delta P + C Delta P (optional in-medium direct Delta)
          N1520PoleTerm     : D13 P + C D13 P
          MesonExchangeTerm : t-channel pi0 (Wang et al.), omega or rho0 (Hill,
                              PRD 81, 013008, from the gauged WZW term)

\created  December 2026
*/
//____________________________________________________________________________

#ifndef _NC_GAMMA_TERMS_H_
#define _NC_GAMMA_TERMS_H_

#include <string>

#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaCurrents.h"

namespace genie {
namespace ncgamma {

  /// Kinematics of one configuration in the nucleon rest frame.
  struct Kine {
    Vec4 k, kp, kg, p, pp; ///< nu, nu', gamma, N, N'
    double jacobian = 0;   ///< |d(E_final)/dE'| used to remove delta(E)
    bool   valid    = false;
    double density  = 0;   ///< local nucleon density [fm^-3] (0: free nucleon)
  };

  using GammaSet = std::array<Mat4, 16>;   ///< Gamma^{mu rho} at index 4*mu + rho

  class Term {
  public:
    Term(const std::string & name, int group) : fName(name), fGroup(group) {}
    virtual ~Term() {}
    /// Add this term's contribution to G.
    virtual void Add(GammaSet & G, const Kine & kin, int nucleon) const = 0;
    const std::string & Name () const { return fName; }
    int                 Group() const { return fGroup; }
  private:
    std::string fName;
    int fGroup;   ///< terms in the same group interfere; groups add incoherently
  };

  class NucleonPoleTerm : public Term {
  public:
    NucleonPoleTerm(const Currents & cur, double e, int group,
                    bool direct = true, bool crossed = true);
    void Add(GammaSet & G, const Kine & kin, int nucleon) const override;
  private:
    const Currents & fCur; double fE; bool fDirect, fCrossed;
  };

  class DeltaPoleTerm : public Term {
  public:
    DeltaPoleTerm(const Currents & cur, double e, double MDelta, double mpi, double fstar,
                  int group, bool inMedium = false, bool direct = true, bool crossed = true);
    void Add(GammaSet & G, const Kine & kin, int nucleon) const override;
  private:
    const Currents & fCur; double fE, fMDelta, fMpi, fFstar; bool fInMedium, fDirect, fCrossed;
  };

  class N1520Width;
  class N1520PoleTerm : public Term {
  public:
    N1520PoleTerm(const Currents & cur, double e, double MR, const N1520Width & width,
                  int group, bool direct = true, bool crossed = true);
    void Add(GammaSet & G, const Kine & kin, int nucleon) const override;
  private:
    const Currents & fCur; double fE, fMR; const N1520Width & fWidth; bool fDirect, fCrossed;
  };

  struct MesonParams {
    double mpi0     = 0.1349766;
    double fpi      = 0.0924;
    double mOmega   = 0.78266;
    double mRho     = 0.77526;
    double gPrime   = 20./3.;   ///< omega-Z-gamma coupling (Hill: 3g'/2 = g_omegaNN)
    double gOmegaNN = 10.;
    double gRho     = 6.;       ///< rho-Z-gamma coupling g
    double gRhoNN   = 3.;       ///< g/2
    double MAnom    = 1.2;      ///< form factor at the meson-Z-gamma vertex
    double LambdaNN = 1.5;      ///< form factor at the meson-N-N vertex
  };

  class MesonExchangeTerm : public Term {
  public:
    enum Meson { kPi0, kOmega, kRho };
    MesonExchangeTerm(Meson m, const MesonParams & mp, const NucleonFF & nff, double e, int group);
    void Add(GammaSet & G, const Kine & kin, int nucleon) const override;
  private:
    Meson fMeson; MesonParams fP; NucleonFF fN; double fE;
  };

} // ncgamma namespace
} // genie namespace

#endif // _NC_GAMMA_TERMS_H_
