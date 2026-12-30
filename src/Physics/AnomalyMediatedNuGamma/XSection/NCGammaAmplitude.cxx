//____________________________________________________________________________
/*
 NC single-photon emission off a free nucleon. See NCGammaAmplitude.h.
*/
//____________________________________________________________________________

#include <algorithm>
#include <cmath>

#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaAmplitude.h"

using namespace genie::ncgamma;

namespace {
  const cplx kI(0., 1.);
  enum Group { kBase = 0, kMeson = 1, kDelta = 2 };
}

//____________________________________________________________________________
NCGammaAmplitude::NCGammaAmplitude(const Params & par) :
  fPar(par), fCur(new Currents(par.nucleon, par.delta, par.n1520)),
  fN1520Width(new N1520Width(par.n1520.MR, par.GammaN1520, par.nucleon.M, par.mpiW, par.MDelta, par.fstar))
{
  const double e = std::sqrt(4. * kPi * fPar.alpha);
  const int gMeson = fPar.mesonInterference ? kBase : kMeson;
  const int gDelta = fPar.deltaInterference ? kBase : kDelta;
  if (fPar.doNP)    fTerms.emplace_back(new NucleonPoleTerm(*fCur, e, kBase));
  if (fPar.doPiEx)  fTerms.emplace_back(new MesonExchangeTerm(MesonExchangeTerm::kPi0, fPar.meson, fPar.nucleon, e, kBase));
  if (fPar.doOmega) fTerms.emplace_back(new MesonExchangeTerm(MesonExchangeTerm::kOmega, fPar.meson, fPar.nucleon, e, gMeson));
  if (fPar.doRho)   fTerms.emplace_back(new MesonExchangeTerm(MesonExchangeTerm::kRho, fPar.meson, fPar.nucleon, e, gMeson));
  if (fPar.doDelta) fTerms.emplace_back(new DeltaPoleTerm(*fCur, e, fPar.MDelta, fPar.mpiW, fPar.fstar, gDelta, fPar.deltaInMedium));
  if (fPar.doN1520) fTerms.emplace_back(new N1520PoleTerm(*fCur, e, fPar.n1520.MR, *fN1520Width, kBase));
  for (const auto & t : fTerms)
    if (std::find(fGroups.begin(), fGroups.end(), t->Group()) == fGroups.end()) fGroups.push_back(t->Group());
}

//____________________________________________________________________________
Kine NCGammaAmplitude::MakeKine(const std::array<double,3> & k3,
                                const std::array<double,3> & kg3,
                                const std::array<double,3> & nhat) const
{
  Kine kin;
  const double M  = fPar.nucleon.M;
  const double E  = std::sqrt(k3[0]*k3[0] + k3[1]*k3[1] + k3[2]*k3[2]);
  const double Eg = std::sqrt(kg3[0]*kg3[0] + kg3[1]*kg3[1] + kg3[2]*kg3[2]);
  const double W0 = E + M - Eg;
  const std::array<double,3> P = { k3[0]-kg3[0], k3[1]-kg3[1], k3[2]-kg3[2] };
  const double P2  = P[0]*P[0] + P[1]*P[1] + P[2]*P[2];
  const double Pn  = P[0]*nhat[0] + P[1]*nhat[1] + P[2]*nhat[2];
  const double den = 2. * (W0 - Pn);
  if (den <= 0.) return kin;
  const double Ep = (W0*W0 - M*M - P2) / den;
  const double EN = W0 - Ep;
  if (Ep <= 0. || EN < M) return kin;
  kin.k  = { E,  k3[0],  k3[1],  k3[2] };
  kin.kg = { Eg, kg3[0], kg3[1], kg3[2] };
  kin.kp = { Ep, Ep*nhat[0], Ep*nhat[1], Ep*nhat[2] };
  kin.p  = { M, 0., 0., 0. };
  kin.pp = { EN, P[0]-Ep*nhat[0], P[1]-Ep*nhat[1], P[2]-Ep*nhat[2] };
  kin.jacobian = 1. + (Ep - Pn) / EN;
  kin.valid = true;
  return kin;
}

//____________________________________________________________________________
GammaSet NCGammaAmplitude::Gamma(const Kine & kin, int nucleon, int group) const
{
  GammaSet G;
  for (auto & m : G) m = Dirac::Zero();
  for (const auto & t : fTerms)
    if (group < 0 || t->Group() == group) t->Add(G, kin, nucleon);
  return G;
}

double NCGammaAmplitude::ContractLT(const GammaSet & G, const Kine & kin, bool antinu) const
{
  const double M = fPar.nucleon.M;
  const Mat4 A = Dirac::Add(Dirac::Instance().Slash(kin.pp), Dirac::Scale(Dirac::Instance().Id(), M));
  const Mat4 B = Dirac::Add(Dirac::Instance().Slash(kin.p),  Dirac::Scale(Dirac::Instance().Id(), M));
  std::array<Mat4,16> AGB, Gbar;
  for (int i = 0; i < 16; ++i) { AGB[i] = Dirac::Mul(A, Dirac::Mul(G[i], B)); Gbar[i] = Dirac::Bar(G[i]); }

  // lepton tensor, lower indices (Wang et al. Eq. (2))
  const double q2 = -2. * Dirac::Dot(kin.k, kin.kp), sgn = antinu ? -1. : 1.;
  cplx LT = 0.;
  for (int m = 0; m < 4; ++m)
    for (int s = 0; s < 4; ++s) {
      double eps = 0.;   // eps_{m s a b} k'^a k^b = -eps^{m s a b} k'^a k^b
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b) eps -= Dirac::EpsUp(m, s, a, b) * kin.kp[a] * kin.k[b];
      const cplx L = Dirac::Lower(kin.kp, m) * Dirac::Lower(kin.k, s) + Dirac::Lower(kin.kp, s) * Dirac::Lower(kin.k, m)
                   + (m == s ? kMetric[m] : 0.) * q2 / 2. + sgn * kI * eps;
      cplx T = 0.;
      for (int r = 0; r < 4; ++r) T += kMetric[r] * Dirac::TraceMul(AGB[4*m + r], Gbar[4*s + r]);
      LT += L * T;
    }
  return LT.real();
}

double NCGammaAmplitude::ContractLT(const Kine & kin, int nucleon, bool antinu) const
{
  double LT = 0.;
  for (int g : fGroups) LT += ContractLT(Gamma(kin, nucleon, g), kin, antinu);
  return LT;
}

//____________________________________________________________________________
double NCGammaAmplitude::D5XSec(const Kine & kin, int nucleon, bool antinu) const
{
  if (!kin.valid) return 0.;
  const double LT = ContractLT(kin, nucleon, antinu);
  const double xs = -fPar.GF*fPar.GF * LT * kin.kp[0] * kin.kg[0]
                  / (64. * fPar.nucleon.M * kin.k[0] * std::pow(2.*kPi, 5) * kin.pp[0] * kin.jacobian);
  return xs > 0. ? xs : 0.;
}
