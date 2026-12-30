//____________________________________________________________________________
/*
 Dirac algebra for the NC single-photon amplitudes. See NCGammaDirac.h.
*/
//____________________________________________________________________________

#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaDirac.h"

using namespace genie::ncgamma;

namespace { const cplx kI(0., 1.); }

const Dirac & Dirac::Instance()
{
  static const Dirac d;
  return d;
}

Dirac::Dirac()
{
  for (auto & g : fG) g = Zero();
  fG5 = Zero(); fId = Zero();
  for (int i = 0; i < 4; ++i) fId[5*i] = 1.;
  fG[0][0] = 1.; fG[0][5] = 1.; fG[0][10] = -1.; fG[0][15] = -1.;
  // gamma^i = [[0, sigma_i], [-sigma_i, 0]]
  const cplx s[3][4] = { { 0., 1., 1., 0. }, { 0., -kI, kI, 0. }, { 1., 0., 0., -1. } };
  for (int i = 0; i < 3; ++i)
    for (int r = 0; r < 2; ++r)
      for (int c = 0; c < 2; ++c) {
        fG[i+1][4*r + (c+2)] =  s[i][2*r + c];
        fG[i+1][4*(r+2) + c] = -s[i][2*r + c];
      }
  fG5[2] = 1.; fG5[7] = 1.; fG5[8] = 1.; fG5[13] = 1.;
  for (int m = 0; m < 4; ++m)
    for (int n = 0; n < 4; ++n)
      fSigma[m][n] = Scale(Add(Mul(fG[m], fG[n]), Scale(Mul(fG[n], fG[m]), -1.)), 0.5 * kI);
}

Mat4 Dirac::Slash(const Vec4 & v) const
{
  Mat4 s = Zero();
  for (int m = 0; m < 4; ++m) AddTo(s, fG[m], kMetric[m] * v[m]);
  return s;
}

Mat4 Dirac::Zero() { Mat4 m; m.fill(0.); return m; }

Mat4 Dirac::Mul(const Mat4 & a, const Mat4 & b)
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

Mat4 Dirac::Add(const Mat4 & a, const Mat4 & b)
{
  Mat4 c;
  for (int i = 0; i < 16; ++i) c[i] = a[i] + b[i];
  return c;
}

Mat4 Dirac::Scale(const Mat4 & a, cplx s)
{
  Mat4 c;
  for (int i = 0; i < 16; ++i) c[i] = a[i] * s;
  return c;
}

void Dirac::AddTo(Mat4 & a, const Mat4 & b, cplx s)
{
  for (int i = 0; i < 16; ++i) a[i] += s * b[i];
}

Mat4 Dirac::Bar(const Mat4 & a)
{
  Mat4 c;
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j) {
      const double si = (i < 2) ? 1. : -1., sj = (j < 2) ? 1. : -1.;
      c[4*i + j] = si * sj * std::conj(a[4*j + i]);
    }
  return c;
}

cplx Dirac::Trace(const Mat4 & a) { return a[0] + a[5] + a[10] + a[15]; }

cplx Dirac::TraceMul(const Mat4 & a, const Mat4 & b)
{
  cplx t = 0.;
  for (int i = 0; i < 4; ++i)
    for (int k = 0; k < 4; ++k) t += a[4*i + k] * b[4*k + i];
  return t;
}

double Dirac::Dot(const Vec4 & a, const Vec4 & b)
{
  return a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3];
}

double Dirac::EpsUp(int a, int b, int c, int d)
{
  if (a==b || a==c || a==d || b==c || b==d || c==d) return 0.;
  int p[4] = { a, b, c, d }, sign = 1;
  for (int i = 0; i < 4; ++i)
    for (int j = i+1; j < 4; ++j)
      if (p[i] > p[j]) sign = -sign;
  return -sign; // eps^{0123} = -1
}
