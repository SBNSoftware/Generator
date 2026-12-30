//____________________________________________________________________________
/*
 Propagators for NC single-photon production. See NCGammaPropagators.h.
*/
//____________________________________________________________________________

#include <algorithm>
#include <cmath>

#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaPropagators.h"

using namespace genie::ncgamma;

Mat4 genie::ncgamma::Spin12Numerator(const Vec4 & P, double M)
{
  const Dirac & D = Dirac::Instance();
  return Dirac::Add(D.Slash(P), Dirac::Scale(D.Id(), M));
}

Mat4 genie::ncgamma::Spin32Numerator(int a, int b, const Vec4 & P, double M)
{
  const Dirac & D = Dirac::Instance();
  const double g = (a == b) ? kMetric[a] : 0.;
  Mat4 br = Dirac::Scale(D.Id(), g - 2. / 3. * P[a] * P[b] / (M*M));
  Dirac::AddTo(br, Dirac::Mul(D.G(a), D.G(b)), -1. / 3.);
  Dirac::AddTo(br, D.G(b), P[a] / (3. * M));
  Dirac::AddTo(br, D.G(a), -P[b] / (3. * M));
  return Dirac::Scale(Dirac::Mul(Spin12Numerator(P, M), br), -1.);
}

double genie::ncgamma::DeltaWidth(double s, double MN, double mpi, double fstar)
{
  const double rs = std::sqrt(s);
  if (rs <= MN + mpi) return 0.;
  const double lam = (s - (MN + mpi)*(MN + mpi)) * (s - (MN - mpi)*(MN - mpi));
  const double p   = std::sqrt(lam) / (2. * rs);
  return 1. / (6. * kPi) * std::pow(fstar / mpi, 2) * MN / rs * p * p * p;
}

//____________________________________________________________________________
namespace {
  const double kHbarc = 0.1973269804;   // GeV fm
  const double kRho0  = 0.17;           // fm^-3
  double CMMomentum(double W, double ma, double mb) {
    const double l = (W*W - (ma+mb)*(ma+mb)) * (W*W - (ma-mb)*(ma-mb));
    return l > 0. ? std::sqrt(l) / (2. * W) : 0.;
  }
  double OsetCoeff(double a, double b, double c, double x) { return a*x*x + b*x + c; }
}

double genie::ncgamma::DeltaPauliWidth(double s, double rho, double MN, double mpi, double fstar)
{
  const double free = DeltaWidth(s, MN, mpi, fstar);
  if (rho <= 0. || free <= 0.) return free;
  const double kF = std::cbrt(1.5 * kPi * kPi * rho) * kHbarc;   // GeV
  const double r  = CMMomentum(std::sqrt(s), MN, mpi) / kF;
  double f;
  if (r > 1.) { const double r2 = r*r; f = 1. - 2./(5.*r2) + 9./(35.*r2*r2) - 2./(21.*r2*r2*r2); }
  else        { f = 34./35.*r - 22./105.*r*r*r; }
  return free * f;
}

double genie::ncgamma::DeltaMinusImSigma(double s, double rho, double MN, double mpi)
{
  if (rho <= 0.) return 0.;
  // kinetic energy of a pion exciting a Delta of invariant mass sqrt(s) on a nucleon at rest
  double T = (s - MN*MN - mpi*mpi) / (2.*MN) - mpi;
  T = std::max(0., std::min(T, 0.315));       // constant above 315 MeV
  const double x  = T / mpi;
  const double Cq = OsetCoeff(-5.19, 15.35, 2.06, x) * 1e-3;     // GeV
  const double Ca2 = OsetCoeff(1.06, -6.64, 22.66, x) * 1e-3;
  const double Ca3 = (T >= 0.085) ? OsetCoeff(-13.46, 46.17, -20.34, x) * 1e-3
                                  : OsetCoeff(-13.46, 46.17, -20.34, 0.085/mpi) * 1e-3 * T / 0.085;
  const double al = OsetCoeff(0.382, -1.322, 1.466, x);
  const double be = OsetCoeff(-0.038, 0.204, 0.613, x);
  const double r  = rho / kRho0;
  return Cq * std::pow(r, al) + Ca2 * std::pow(r, be) + Ca3 * std::pow(r, 2.*be);
}

//____________________________________________________________________________
N1520Width::N1520Width(double MR, double Gamma0, double MN, double mpi, double MDelta, double fstar) :
  fWmin(MN + mpi), fdW(0.002)
{
  const double Mrho = 0.77526, Grho0 = 0.1491;
  auto specDelta = [&](double m) {
    const double g = DeltaWidth(m*m, MN, mpi, fstar);
    return MDelta * g / (kPi * (std::pow(m*m - MDelta*MDelta, 2) + MDelta*MDelta*g*g)); };
  auto specRho = [&](double m) {
    const double p = CMMomentum(m, mpi, mpi), p0 = CMMomentum(Mrho, mpi, mpi);
    const double g = (m > 2.*mpi) ? Grho0 * std::pow(p/p0, 3) * Mrho / m : 0.;
    return Mrho * g / (kPi * (std::pow(m*m - Mrho*Mrho, 2) + Mrho*Mrho*g*g)); };
  // rho_ab(W) for: N pi L=2, Delta pi L=0, Delta pi L=2, N rho L=0, N rho L=2
  auto rho = [&](int ch, double W) {
    if (ch == 0) return std::pow(CMMomentum(W, MN, mpi), 5) / W;
    const bool dpi = (ch == 1 || ch == 2);
    const int  L   = (ch == 2 || ch == 4) ? 2 : 0;
    const double mlo = dpi ? MN + mpi : 2.*mpi, mhi = W - (dpi ? mpi : MN);
    if (mhi <= mlo) return 0.;
    const int n = 400; double sum = 0.;
    for (int i = 0; i < n; ++i) {
      const double m = mlo + (i + 0.5) * (mhi - mlo) / n;
      const double p = dpi ? CMMomentum(W, m, mpi) : CMMomentum(W, MN, m);
      sum += 2.*m * (dpi ? specDelta(m) : specRho(m)) * std::pow(p, 2*L+1) / W;
    }
    return sum * (mhi - mlo) / n; };
  const double br[5] = { 0.60, 0.15, 0.125, 0.09, 0.035 };
  double rhoMR[5];
  for (int c = 0; c < 5; ++c) rhoMR[c] = rho(c, MR);
  const int nW = int((5.0 - fWmin) / fdW) + 2;
  fTab.resize(nW);
  for (int i = 0; i < nW; ++i) {
    const double W = fWmin + i * fdW; double g = 0.;
    for (int c = 0; c < 5; ++c) g += Gamma0 * br[c] * rho(c, W) / rhoMR[c];
    fTab[i] = g;
  }
}

double N1520Width::operator()(double W) const
{
  if (W <= fWmin) return 0.;
  const double x = (W - fWmin) / fdW;
  const int i = int(x);
  if (i + 1 >= int(fTab.size())) return fTab.back();
  return fTab[i] + (x - i) * (fTab[i+1] - fTab[i]);
}
