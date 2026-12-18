//____________________________________________________________________________
/*
 Non-resonant NC single-photon emission off a free nucleon.
 See NCGammaNonResAmplitude.h and E. Wang et al., PRC 89, 015503 (2014).
*/
//____________________________________________________________________________

#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaNonResAmplitude.h"

#include <cmath>

using namespace genie::ncgamma;

namespace {
  constexpr double kPiLoc = 3.14159265358979323846;
  constexpr double kMetric[4] = { 1., -1., -1., -1. };
  const cplx kI(0., 1.);

  Mat4 Zero() { Mat4 m; m.fill(0.); return m; }
}

//____________________________________________________________________________
NCGammaNonResAmplitude::NCGammaNonResAmplitude(const Params & par) :
  fPar(par)
{
  // Dirac representation
  for (auto & g : fG) g = Zero();
  fG5 = Zero(); fI = Zero();
  for (int i = 0; i < 4; ++i) fI[5*i] = 1.;

  fG[0][0] = 1.; fG[0][5] = 1.; fG[0][10] = -1.; fG[0][15] = -1.;

  // gamma^i = [[0, sigma_i], [-sigma_i, 0]]
  const cplx s[3][4] = { { 0., 1., 1., 0. },     // sigma_x (00,01,10,11)
                         { 0., -kI, kI, 0. },    // sigma_y
                         { 1., 0., 0., -1. } };  // sigma_z
  for (int i = 0; i < 3; ++i) {
    for (int r = 0; r < 2; ++r) {
      for (int c = 0; c < 2; ++c) {
        fG[i+1][4*r + (c+2)]     =  s[i][2*r + c];
        fG[i+1][4*(r+2) + c]     = -s[i][2*r + c];
      }
    }
  }
  // gamma5 = [[0, 1], [1, 0]]
  fG5[2] = 1.; fG5[7] = 1.; fG5[8] = 1.; fG5[13] = 1.;

  for (int m = 0; m < 4; ++m)
    for (int n = 0; n < 4; ++n)
      fSigma[m][n] = Scale(Add(Mul(fG[m], fG[n]), Scale(Mul(fG[n], fG[m]), -1.)), 0.5 * kI);
}

//____________________________________________________________________________
Mat4 NCGammaNonResAmplitude::Mul(const Mat4 & a, const Mat4 & b)
{
  Mat4 c = Zero();
  for (int i = 0; i < 4; ++i)
    for (int k = 0; k < 4; ++k) {
      const cplx aik = a[4*i + k];
      if (aik == 0.) continue;
      for (int j = 0; j < 4; ++j) c[4*i + j] += aik * b[4*k + j];
    }
  return c;
}

Mat4 NCGammaNonResAmplitude::Add(const Mat4 & a, const Mat4 & b)
{
  Mat4 c;
  for (int i = 0; i < 16; ++i) c[i] = a[i] + b[i];
  return c;
}

Mat4 NCGammaNonResAmplitude::Scale(const Mat4 & a, cplx s)
{
  Mat4 c;
  for (int i = 0; i < 16; ++i) c[i] = a[i] * s;
  return c;
}

Mat4 NCGammaNonResAmplitude::Bar(const Mat4 & a)
{
  // gamma0 a^dagger gamma0 with gamma0 = diag(1,1,-1,-1)
  Mat4 c;
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j) {
      const double si = (i < 2) ? 1. : -1., sj = (j < 2) ? 1. : -1.;
      c[4*i + j] = si * sj * std::conj(a[4*j + i]);
    }
  return c;
}

cplx NCGammaNonResAmplitude::Trace(const Mat4 & a)
{
  return a[0] + a[5] + a[10] + a[15];
}

cplx NCGammaNonResAmplitude::TraceMul(const Mat4 & a, const Mat4 & b)
{
  cplx t = 0.;
  for (int i = 0; i < 4; ++i)
    for (int k = 0; k < 4; ++k) t += a[4*i + k] * b[4*k + i];
  return t;
}

Mat4 NCGammaNonResAmplitude::Slash(const Vec4 & v) const
{
  Mat4 s = Zero();
  for (int m = 0; m < 4; ++m) s = Add(s, Scale(fG[m], kMetric[m] * v[m]));
  return s;
}

double NCGammaNonResAmplitude::Dot(const Vec4 & a, const Vec4 & b)
{
  return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3];
}

double NCGammaNonResAmplitude::LeviCivitaUp(int a, int b, int c, int d)
{
  if (a==b || a==c || a==d || b==c || b==d || c==d) return 0.;
  int p[4] = { a, b, c, d }, sign = 1;
  for (int i = 0; i < 4; ++i)
    for (int j = i+1; j < 4; ++j)
      if (p[i] > p[j]) sign = -sign;
  return -sign; // eps^{0123} = -1  <=>  eps_{0123} = +1
}

//____________________________________________________________________________
Kine NCGammaNonResAmplitude::MakeKine(const std::array<double,3> & k3,
                                      const std::array<double,3> & kg3,
                                      const std::array<double,3> & nhat) const
{
  Kine kin;
  const double M  = fPar.M;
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
void NCGammaNonResAmplitude::FormFactors(double q2, int nucleon,
                                         double & F1t, double & F2t, double & FAt) const
{
  const Params & p = fPar;
  const double tau = -q2 / (4. * p.M * p.M);
  const double GD  = 1. / std::pow(1. - q2 / (p.MD * p.MD), 2);
  const double GEp = GD, GMp = p.mup * GD, GMn = p.mun * GD;
  const double GEn = -p.mun * p.GEn_a * tau * GD / (1. + p.GEn_b * tau);
  const double F1p = (GEp + tau * GMp) / (1. + tau), F2p = (GMp - GEp) / (1. + tau);
  const double F1n = (GEn + tau * GMn) / (1. + tau), F2n = (GMn - GEn) / (1. + tau);
  const double w   = 1. - 4. * p.sin2W;
  const double FA  = p.gA / std::pow(1. - q2 / (p.MA * p.MA), 2);
  if (nucleon > 0) { F1t = w*F1p - F1n; F2t = w*F2p - F2n; FAt =  FA; }
  else             { F1t = w*F1n - F1p; F2t = w*F2n - F2p; FAt = -FA; }
}

Mat4 NCGammaNonResAmplitude::JNC(int mu, const Vec4 & q, int nucleon) const
{
  double F1t, F2t, FAt;
  FormFactors(Dot(q, q), nucleon, F1t, F2t, FAt);
  Mat4 j = Scale(fG[mu], F1t);
  for (int b = 0; b < 4; ++b)
    j = Add(j, Scale(fSigma[mu][b], kI / (2.*fPar.M) * kMetric[b] * q[b] * F2t));
  return Add(j, Scale(Mul(fG[mu], fG5), -FAt));
}

Mat4 NCGammaNonResAmplitude::JEMminus(int rho, const Vec4 & kg, int nucleon) const
{
  const double F1 = (nucleon > 0) ? 1. : 0.;
  const double F2 = (nucleon > 0) ? fPar.mup - 1. : fPar.mun;
  Mat4 j = Scale(fG[rho], F1);
  for (int n = 0; n < 4; ++n)
    j = Add(j, Scale(fSigma[rho][n], kI / (2.*fPar.M) * (-kMetric[n] * kg[n]) * F2));
  return j;
}

//____________________________________________________________________________
unsigned NCGammaNonResAmplitude::Enabled(unsigned terms) const
{
  unsigned on = 0;
  if (fPar.doNP)    on |= kNP;
  if (fPar.doPiEx)  on |= kPiEx;
  if (fPar.doOmega) on |= kOmega;
  if (fPar.doRho)   on |= kRho;
  return on & terms;
}

Mat4 NCGammaNonResAmplitude::Gamma(int mu, int rho, const Kine & kin, int nucleon, unsigned terms) const
{
  const unsigned on = Enabled(terms);
  const double M = fPar.M;
  const double e = std::sqrt(4. * kPiLoc * fPar.alpha);
  Vec4 q, s, u, t;
  for (int i = 0; i < 4; ++i) {
    q[i] = kin.k[i] - kin.kp[i];
    s[i] = kin.p[i] + q[i];
    u[i] = kin.pp[i] - q[i];
    t[i] = q[i] - kin.kg[i];
  }
  Mat4 G = Zero();
  if (on & kNP) {
    const Mat4 Ss = Scale(Add(Slash(s), Scale(fI, M)), 1. / (Dot(s, s) - M*M));
    const Mat4 Su = Scale(Add(Slash(u), Scale(fI, M)), 1. / (Dot(u, u) - M*M));
    const Mat4 jem = JEMminus(rho, kin.kg, nucleon);
    const Mat4 jnc = JNC(mu, q, nucleon);
    G = Scale(Add(Mul(jem, Mul(Ss, jnc)), Mul(jnc, Mul(Su, jem))), kI * e);
  }
  if (on & kPiEx) {
    double eps = 0.;
    for (int a = 0; a < 4; ++a)
      for (int b = 0; b < 4; ++b)
        eps += LeviCivitaUp(mu, rho, a, b) * kMetric[a] * q[a] * kMetric[b] * kin.kg[b];
    const double CN = (nucleon > 0) ? 1. : -1.;
    const double c  = e * CN * fPar.gA * M / (4. * kPiLoc*kPiLoc * fPar.fpi*fPar.fpi)
                    * (1. - 4. * fPar.sin2W) / (Dot(t, t) - fPar.mpi*fPar.mpi);
    G = Add(G, Scale(fG5, c * eps));
  }
  if (on & (kOmega | kRho)) {
    // Hill: L = -(e g2 / 16 pi^2 c_W) eps^{abcd} (3 g' omega_a + g rho_a) Z_b d_c A_d,
    // with g_omegaNN omega.Nbar gamma N and g_rhoNN rho.Nbar tau3 gamma N, giving
    // Gamma^{mu rho} = -(e / 4 pi^2) eps^{mu rho a b} gamma_a kg_b
    //                  * sum_V c_V F(q^2) F(t) / (t - m_V^2)
    const double tt = Dot(t, t);
    const double ff = 1. / ((1. - Dot(q, q) / (fPar.MAnom * fPar.MAnom))
                          * (1. - tt / (fPar.LambdaNN * fPar.LambdaNN)));
    double c = 0.;
    if (on & kOmega) c += 3. * fPar.gPrime * fPar.gOmegaNN / (tt - fPar.mOmega * fPar.mOmega);
    if (on & kRho)   c += fPar.gRho * fPar.gRhoNN * (nucleon > 0 ? 1. : -1.)
                          / (tt - fPar.mRho * fPar.mRho);
    c *= -e / (4. * kPiLoc * kPiLoc) * ff;
    for (int a = 0; a < 4; ++a)
      for (int b = 0; b < 4; ++b) {
        const double eps = LeviCivitaUp(mu, rho, a, b);
        if (eps != 0.) G = Add(G, Scale(fG[a], c * eps * kMetric[a] * kMetric[b] * kin.kg[b]));
      }
  }
  return G;
}

//____________________________________________________________________________
double NCGammaNonResAmplitude::ContractLT(const Kine & kin, int nucleon, bool antinu, unsigned terms) const
{
  const double M = fPar.M;
  const Mat4 A = Add(Slash(kin.pp), Scale(fI, M));
  const Mat4 B = Add(Slash(kin.p),  Scale(fI, M));

  std::array<std::array<Mat4,4>,4> AGB, Gbar;
  for (int m = 0; m < 4; ++m)
    for (int r = 0; r < 4; ++r) {
      const Mat4 G = Gamma(m, r, kin, nucleon, terms);
      AGB[m][r]  = Mul(A, Mul(G, B));
      Gbar[m][r] = Bar(G);
    }

  // lepton tensor with lower indices
  Vec4 kl, kpl;
  for (int i = 0; i < 4; ++i) { kl[i] = kMetric[i]*kin.k[i]; kpl[i] = kMetric[i]*kin.kp[i]; }
  const double q2   = -2. * Dot(kin.k, kin.kp);
  const double sgn  = antinu ? -1. : 1.;

  cplx LT = 0.;
  for (int m = 0; m < 4; ++m)
    for (int s = 0; s < 4; ++s) {
      double eps = 0.; // eps_{m s a b} k'^a k^b, eps_{abcd} = -eps^{abcd}
      for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
          eps -= LeviCivitaUp(m, s, a, b) * kin.kp[a] * kin.k[b];
      const cplx L = kpl[m]*kl[s] + kpl[s]*kl[m] + (m == s ? kMetric[m] : 0.) * q2 / 2.
                   + sgn * kI * eps;
      cplx T = 0.;
      for (int r = 0; r < 4; ++r) T += kMetric[r] * TraceMul(AGB[m][r], Gbar[s][r]);
      LT += L * T;
    }
  return LT.real();
}

//____________________________________________________________________________
double NCGammaNonResAmplitude::D5XSec(const Kine & kin, int nucleon, bool antinu) const
{
  if (!kin.valid) return 0.;
  const double LT = fPar.mesonInterference
    ? ContractLT(kin, nucleon, antinu, kAll)
    : ContractLT(kin, nucleon, antinu, kNP | kPiEx) + ContractLT(kin, nucleon, antinu, kOmega | kRho);
  const double xs = -fPar.GF*fPar.GF * LT * kin.kp[0] * kin.kg[0]
                  / (64. * fPar.M * kin.k[0] * std::pow(2.*kPiLoc, 5) * kin.pp[0] * kin.jacobian);
  return xs > 0. ? xs : 0.;
}
