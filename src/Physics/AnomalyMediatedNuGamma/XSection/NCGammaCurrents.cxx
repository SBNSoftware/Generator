//____________________________________________________________________________
/*
 Hadronic vertices for NC single-photon production. See NCGammaCurrents.h.
*/
//____________________________________________________________________________

#include <cmath>

#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaCurrents.h"

using namespace genie::ncgamma;

namespace { const cplx kI(0., 1.); }

//____________________________________________________________________________
void Currents::NucleonFormFactors(double q2, int nucleon,
                                  double & F1t, double & F2t, double & FAt) const
{
  const NucleonFF & p = fN;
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

Mat4 Currents::NucleonNC(int mu, const Vec4 & q, int nucleon) const
{
  const Dirac & D = Dirac::Instance();
  double F1t, F2t, FAt;
  NucleonFormFactors(Dirac::Dot(q, q), nucleon, F1t, F2t, FAt);
  Mat4 j = Dirac::Scale(D.G(mu), F1t);
  for (int b = 0; b < 4; ++b)
    Dirac::AddTo(j, D.Sigma(mu, b), kI / (2. * fN.M) * Dirac::Lower(q, b) * F2t);
  Dirac::AddTo(j, Dirac::Mul(D.G(mu), D.G5()), -FAt);
  return j;
}

Mat4 Currents::NucleonEM(int rho, const Vec4 & k, int nucleon) const
{
  const Dirac & D = Dirac::Instance();
  const double F1 = (nucleon > 0) ? 1. : 0.;
  const double F2 = (nucleon > 0) ? fN.mup - 1. : fN.mun;
  Mat4 j = Dirac::Scale(D.G(rho), F1);
  for (int n = 0; n < 4; ++n)
    Dirac::AddTo(j, D.Sigma(rho, n), kI / (2. * fN.M) * Dirac::Lower(k, n) * F2);
  return j;
}

//____________________________________________________________________________
void Currents::DeltaVectorFF(double q2, double & C3, double & C4, double & C5) const
{
  const double MV2 = fD.MV * fD.MV;
  const double DV  = 1. / std::pow(1. - q2 / MV2, 2);
  C3 = fD.C3V0 * DV / (1. - q2 / (4. * MV2));
  C4 = fD.C4V0 * DV / (1. - q2 / (4. * MV2));
  C5 = fD.C5V0 * DV / (1. - q2 / (0.776 * MV2));
}

Mat4 Currents::DeltaVectorStructure(int beta, int mu, const Vec4 & p, const Vec4 & k,
                                    double C3, double C4, double C5) const
{
  const Dirac & D = Dirac::Instance();
  const double M = fN.M;
  Vec4 pD; for (int i = 0; i < 4; ++i) pD[i] = p[i] + k[i];
  const double g = (beta == mu) ? kMetric[mu] : 0.;
  Mat4 v = Dirac::Zero();
  // C3/M (g^{beta mu} k-slash - k^beta gamma^mu)
  if (g != 0.) Dirac::AddTo(v, D.Slash(k), C3 / M * g);
  Dirac::AddTo(v, D.G(mu), -C3 / M * k[beta]);
  // C4/M^2 (g^{beta mu} k.pD - k^beta pD^mu) + C5/M^2 (g^{beta mu} k.p - k^beta p^mu)
  const double s = C4 / (M*M) * (g * Dirac::Dot(k, pD) - k[beta] * pD[mu])
                 + C5 / (M*M) * (g * Dirac::Dot(k, p)  - k[beta] * p[mu]);
  Dirac::AddTo(v, D.Id(), s);
  return v;
}

Mat4 Currents::DeltaNC(int beta, int mu, const Vec4 & p, const Vec4 & q) const
{
  const Dirac & D = Dirac::Instance();
  const double M = fN.M, q2 = Dirac::Dot(q, q);
  double C3, C4, C5;
  DeltaVectorFF(q2, C3, C4, C5);
  const double iv = 1. - 2. * fN.sin2W;   // isovector N-Delta transition
  Mat4 j = Dirac::Mul(DeltaVectorStructure(beta, mu, p, q, iv*C3, iv*C4, iv*C5), D.G5());
  // axial (Adler model): C3A = 0, C4A = -C5A/4
  const double C5A = fD.C5A0 / std::pow(1. - q2 / (fD.MA * fD.MA), 2), C4A = -C5A / 4.;
  Vec4 pD; for (int i = 0; i < 4; ++i) pD[i] = p[i] + q[i];
  const double g = (beta == mu) ? kMetric[mu] : 0.;
  Dirac::AddTo(j, D.Id(), C4A / (M*M) * (g * Dirac::Dot(q, pD) - q[beta] * pD[mu]) + C5A * g);
  return Dirac::Scale(j, 2.);   // Wang et al. Eq. (nc) defines (1/2) J_NC
}

Mat4 Currents::DeltaEM(int beta, int rho, const Vec4 & p, const Vec4 & k) const
{
  return Dirac::Mul(DeltaVectorStructure(beta, rho, p, k, fD.C3V0, fD.C4V0, fD.C5V0),
                    Dirac::Instance().G5());
}

//____________________________________________________________________________
// N(1520): invert Wang et al. Eqs. (a121520)-(s121520) for C3, C4, C5
void Currents::N1520VectorFF(double Q2, int nucleon, double & C3, double & C4, double & C5) const
{
  const double M = fN.M, MR = fR.MR, al = 1. / 137.03599976;
  // A(Q2) = A0 (1 + alpha Q2) exp(-beta Q2); shape: proton parameters, or neutron ones if requested
  const bool nshape = (nucleon < 0) && !fR.neutronProtonQ2Shape;
  auto amp = [Q2](double A0, const HelicityAmp & s) { return A0 * (1. + s.alpha * Q2) * std::exp(-s.beta * Q2); };
  const double A12 = amp(nucleon > 0 ? fR.pA12.A0 : fR.nA12.A0, nshape ? fR.nA12 : fR.pA12);
  const double A32 = amp(nucleon > 0 ? fR.pA32.A0 : fR.nA32.A0, nshape ? fR.nA32 : fR.pA32);
  const double S12 = amp(nucleon > 0 ? fR.pS12.A0 : fR.nS12.A0, nshape ? fR.nS12 : fR.pS12);
  const double d   = MR*MR - M*M;
  const double N12 = std::sqrt(kPi * al * ((MR + M)*(MR + M) + Q2) / (3. * M * d));
  const double N32 = std::sqrt(kPi * al * ((MR + M)*(MR + M) + Q2) / (M * d));
  const double NS  = -std::sqrt(kPi * al * ((MR - M)*(MR - M) + Q2) / (6. * M * d)) * ((MR + M)*(MR + M) + Q2) / (MR*MR);
  const double c4  = -(MR*MR - M*M - Q2) / (2.*M*M), c5 = -(MR*MR - M*M + Q2) / (2.*M*M);
  // rows: coefficients of (C3, C4, C5)
  const double a[3][3] = { { N12 * (M*M - M*MR + Q2) / (M*MR), N12 * c4, N12 * c5 },
                           { N32 * (M - MR) / M,               N32 * c4, N32 * c5 },
                           { NS * MR / M, NS * MR*MR / (M*M), NS * (MR*MR + M*M + Q2) / (2.*M*M) } };
  const double b[3] = { A12, A32, S12 };
  auto det3 = [](const double m[3][3]) {
    return m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
         + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]); };
  const double D = det3(a);
  double c[3];
  for (int k = 0; k < 3; ++k) {
    double m[3][3];
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) m[i][j] = (j == k) ? b[i] : a[i][j];
    c[k] = det3(m) / D;
  }
  C3 = c[0]; C4 = c[1]; C5 = c[2];
}

Mat4 Currents::N1520NC(int beta, int mu, const Vec4 & p, const Vec4 & q, int nucleon) const
{
  const double Q2 = -Dirac::Dot(q, q), w = 1. - 4. * fN.sin2W;
  double C3p, C4p, C5p, C3n, C4n, C5n;
  N1520VectorFF(Q2, +1, C3p, C4p, C5p);
  N1520VectorFF(Q2, -1, C3n, C4n, C5n);
  const bool isp = nucleon > 0;
  const double C3 = isp ? w*C3p - C3n : w*C3n - C3p;
  const double C4 = isp ? w*C4p - C4n : w*C4n - C4p;
  const double C5 = isp ? w*C5p - C5n : w*C5n - C5p;
  Mat4 j = DeltaVectorStructure(beta, mu, p, q, C3, C4, C5);          // vector: no gamma5 (negative parity)
  const double C5A = (isp ? 1. : -1.) * fR.C5A0 / std::pow(1. + Q2 / (fR.MA * fR.MA), 2);
  if (beta == mu) Dirac::AddTo(j, Dirac::Instance().G5(), C5A * kMetric[mu]);   // C5A g^{beta mu} gamma5
  return j;
}

Mat4 Currents::N1520EM(int beta, int rho, const Vec4 & p, const Vec4 & k, int nucleon) const
{
  double C3, C4, C5;
  N1520VectorFF(0., nucleon, C3, C4, C5);
  return DeltaVectorStructure(beta, rho, p, k, C3, C4, C5);           // no gamma5 (negative parity)
}
