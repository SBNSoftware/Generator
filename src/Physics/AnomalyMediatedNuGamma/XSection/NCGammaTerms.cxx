//____________________________________________________________________________
/*
 Diagram terms for NC single-photon production. See NCGammaTerms.h.
*/
//____________________________________________________________________________

#include <algorithm>
#include <cmath>
#include <functional>

#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaPropagators.h"
#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaTerms.h"

using namespace genie::ncgamma;

namespace {
  const cplx kI(0., 1.);
  Vec4 Sum (const Vec4 & a, const Vec4 & b) { return { a[0]+b[0], a[1]+b[1], a[2]+b[2], a[3]+b[3] }; }
  Vec4 Diff(const Vec4 & a, const Vec4 & b) { return { a[0]-b[0], a[1]-b[1], a[2]-b[2], a[3]-b[3] }; }
  Vec4 Neg (const Vec4 & a)                 { return { -a[0], -a[1], -a[2], -a[3] }; }
}

//____________________________________________________________________________
// Nucleon pole: Wang et al. Eq. (NP-CNP)
NucleonPoleTerm::NucleonPoleTerm(const Currents & cur, double e, int group, bool direct, bool crossed) :
  Term("NucleonPole", group), fCur(cur), fE(e), fDirect(direct), fCrossed(crossed) {}

void NucleonPoleTerm::Add(GammaSet & G, const Kine & kin, int nucleon) const
{
  const double M = fCur.NFF().M;
  const Vec4 q = Diff(kin.k, kin.kp), s = Sum(kin.p, q), u = Diff(kin.pp, q), mkg = Neg(kin.kg);
  const Mat4 Ss = Dirac::Scale(Spin12Numerator(s, M), 1. / (Dirac::Dot(s, s) - M*M));
  const Mat4 Su = Dirac::Scale(Spin12Numerator(u, M), 1. / (Dirac::Dot(u, u) - M*M));
  std::array<Mat4,4> jem, jnc;
  for (int i = 0; i < 4; ++i) { jem[i] = fCur.NucleonEM(i, mkg, nucleon); jnc[i] = fCur.NucleonNC(i, q, nucleon); }
  for (int mu = 0; mu < 4; ++mu) {
    const Mat4 A = Dirac::Mul(Ss, jnc[mu]), B = Dirac::Mul(jnc[mu], Su);
    for (int rho = 0; rho < 4; ++rho) {
      Mat4 t = Dirac::Zero();
      if (fDirect)  t = Dirac::Mul(jem[rho], A);
      if (fCrossed) Dirac::AddTo(t, Dirac::Mul(B, jem[rho]));
      Dirac::AddTo(G[4*mu + rho], t, kI * fE);
    }
  }
}

//____________________________________________________________________________
// Spin-3/2 resonance pole (Delta, N(1520)): Wang et al. Eq. (DP-CDP)
namespace {
  using JFunc = std::function<Mat4(int, int, const Vec4 &, const Vec4 &)>;
  // direct : i e Bar(J_EM^{a rho}(p', k_gamma)) P_{ab}(p+q) J_NC^{b mu}(p, q) / denD
  // crossed: i e Bar(J_NC^{a mu}(p', -q)) P_{ab}(p'-q) J_EM^{b rho}(p, -k_gamma) / denC
  void AddSpin32Pole(GammaSet & G, const Kine & kin, double MR, double e,
                     const JFunc & jnc, const JFunc & jem, bool direct, cplx denD, bool crossed)
  {
    const Vec4 q = Diff(kin.k, kin.kp);
    std::array<std::array<Mat4,4>,4> P, C;
    if (direct) {
      const Vec4 pR = Sum(kin.p, q);
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b) P[a][b] = Dirac::Scale(Spin32Numerator(a, b, pR, MR), kMetric[a] * kMetric[b]);
      for (int a = 0; a < 4; ++a) for (int mu = 0; mu < 4; ++mu) C[a][mu] = Dirac::Zero();
      for (int b = 0; b < 4; ++b)
        for (int mu = 0; mu < 4; ++mu) {
          const Mat4 jn = jnc(b, mu, kin.p, q);
          for (int a = 0; a < 4; ++a) Dirac::AddTo(C[a][mu], Dirac::Mul(P[a][b], jn));
        }
      for (int a = 0; a < 4; ++a)
        for (int rho = 0; rho < 4; ++rho) {
          const Mat4 je = Dirac::Bar(jem(a, rho, kin.pp, kin.kg));
          for (int mu = 0; mu < 4; ++mu) Dirac::AddTo(G[4*mu + rho], Dirac::Mul(je, C[a][mu]), kI * e / denD);
        }
    }
    if (crossed) {   // no width: u is below the resonance's decay thresholds
      const Vec4 pR = Diff(kin.pp, q), mq = Neg(q), mkg = Neg(kin.kg);
      const double den = Dirac::Dot(pR, pR) - MR*MR;
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b) P[a][b] = Dirac::Scale(Spin32Numerator(a, b, pR, MR), kMetric[a] * kMetric[b]);
      for (int a = 0; a < 4; ++a) for (int rho = 0; rho < 4; ++rho) C[a][rho] = Dirac::Zero();
      for (int b = 0; b < 4; ++b)
        for (int rho = 0; rho < 4; ++rho) {
          const Mat4 je = jem(b, rho, kin.p, mkg);
          for (int a = 0; a < 4; ++a) Dirac::AddTo(C[a][rho], Dirac::Mul(P[a][b], je));
        }
      for (int a = 0; a < 4; ++a)
        for (int mu = 0; mu < 4; ++mu) {
          const Mat4 jn = Dirac::Bar(jnc(a, mu, kin.pp, mq));
          for (int rho = 0; rho < 4; ++rho) Dirac::AddTo(G[4*mu + rho], Dirac::Mul(jn, C[a][rho]), kI * e / den);
        }
    }
  }
}

DeltaPoleTerm::DeltaPoleTerm(const Currents & cur, double e, double MDelta, double mpi,
                             double fstar, int group, bool inMedium, bool direct, bool crossed) :
  Term("DeltaPole", group), fCur(cur), fE(e), fMDelta(MDelta), fMpi(mpi), fFstar(fstar),
  fInMedium(inMedium), fDirect(direct), fCrossed(crossed) {}

void DeltaPoleTerm::Add(GammaSet & G, const Kine & kin, int /*nucleon: same for p and n*/) const
{
  const double MN = fCur.NFF().M, MD = fMDelta;
  const Vec4 pD = Sum(kin.p, Diff(kin.k, kin.kp));
  const double s = Dirac::Dot(pD, pD);
  cplx den;
  if (fInMedium && kin.density > 0.) {
    // Wang et al. Sec. III.B: 1/(sqrt(s)+M) 1/(sqrt(s) - M + i(Gamma_Pauli/2 - Im Sigma))
    const double rs = std::sqrt(s);
    den = (rs + MD) * cplx(rs - MD, 0.5 * DeltaPauliWidth(s, kin.density, MN, fMpi, fFstar)
                                    + DeltaMinusImSigma(s, kin.density, MN, fMpi));
  } else {
    den = cplx(s - MD*MD, MD * DeltaWidth(s, MN, fMpi, fFstar));
  }
  const Currents & c = fCur;
  AddSpin32Pole(G, kin, MD, fE,
    [&c](int b, int m, const Vec4 & p, const Vec4 & q) { return c.DeltaNC(b, m, p, q); },
    [&c](int b, int r, const Vec4 & p, const Vec4 & k) { return c.DeltaEM(b, r, p, k); },
    fDirect, den, fCrossed);
}

//____________________________________________________________________________
// N(1520) pole: Wang et al. Eq. for Gamma_D13
N1520PoleTerm::N1520PoleTerm(const Currents & cur, double e, double MR, const N1520Width & width,
                             int group, bool direct, bool crossed) :
  Term("N1520Pole", group), fCur(cur), fE(e), fMR(MR), fWidth(width), fDirect(direct), fCrossed(crossed) {}

void N1520PoleTerm::Add(GammaSet & G, const Kine & kin, int nucleon) const
{
  const Vec4 pR = Sum(kin.p, Diff(kin.k, kin.kp));
  const double s = Dirac::Dot(pR, pR);
  const cplx den(s - fMR*fMR, fMR * fWidth(std::sqrt(std::max(s, 0.))));
  const Currents & c = fCur;
  AddSpin32Pole(G, kin, fMR, fE,
    [&c, nucleon](int b, int m, const Vec4 & p, const Vec4 & q) { return c.N1520NC(b, m, p, q, nucleon); },
    [&c, nucleon](int b, int r, const Vec4 & p, const Vec4 & k) { return c.N1520EM(b, r, p, k, nucleon); },
    fDirect, den, fCrossed);
}

//____________________________________________________________________________
// t-channel meson exchange
MesonExchangeTerm::MesonExchangeTerm(Meson m, const MesonParams & mp, const NucleonFF & nff,
                                     double e, int group) :
  Term(m == kPi0 ? "Pi0Exchange" : (m == kOmega ? "OmegaExchange" : "RhoExchange"), group),
  fMeson(m), fP(mp), fN(nff), fE(e) {}

void MesonExchangeTerm::Add(GammaSet & G, const Kine & kin, int nucleon) const
{
  const Dirac & D = Dirac::Instance();
  const Vec4 q = Diff(kin.k, kin.kp), t = Diff(q, kin.kg);
  const double tt = Dirac::Dot(t, t), CN = (nucleon > 0) ? 1. : -1.;

  if (fMeson == kPi0) {
    // Wang et al. Eq. (piEx): Z-gamma-pi0 anomaly vertex, pseudovector pi0 N N
    const double c = fE * CN * fN.gA * fN.M / (4. * kPi*kPi * fP.fpi*fP.fpi)
                   * (1. - 4. * fN.sin2W) / (tt - fP.mpi0*fP.mpi0);
    for (int mu = 0; mu < 4; ++mu)
      for (int rho = 0; rho < 4; ++rho) {
        double eps = 0.;
        for (int a = 0; a < 4; ++a)
          for (int b = 0; b < 4; ++b) eps += Dirac::EpsUp(mu, rho, a, b) * Dirac::Lower(q, a) * Dirac::Lower(kin.kg, b);
        if (eps != 0.) Dirac::AddTo(G[4*mu + rho], D.G5(), c * eps);
      }
    return;
  }

  // Hill: L = -(e g2 / 16 pi^2 c_W) eps (3 g' omega + g rho) Z d A, with g_omegaNN omega.Nbar gamma N and
  // g_rhoNN rho.Nbar tau3 gamma N, giving Gamma = -(e/4 pi^2) eps^{mu rho a b} gamma_a kg_b c_V F F/(t - m_V^2).
  // Sign fixed by the Feynman rules that reproduce Wang et al.'s piEx amplitude from Hill's Lagrangian.
  const double ff = 1. / ((1. - Dirac::Dot(q, q) / (fP.MAnom * fP.MAnom))
                        * (1. - tt / (fP.LambdaNN * fP.LambdaNN)));
  const double cV = (fMeson == kOmega)
    ? 3. * fP.gPrime * fP.gOmegaNN / (tt - fP.mOmega * fP.mOmega)
    : fP.gRho * fP.gRhoNN * CN / (tt - fP.mRho * fP.mRho);
  const double c = -fE / (4. * kPi*kPi) * ff * cV;
  for (int mu = 0; mu < 4; ++mu)
    for (int rho = 0; rho < 4; ++rho)
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b) {
          const double eps = Dirac::EpsUp(mu, rho, a, b);
          if (eps != 0.) Dirac::AddTo(G[4*mu + rho], D.G(a), c * eps * kMetric[a] * Dirac::Lower(kin.kg, b));
        }
}
