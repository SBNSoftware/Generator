//____________________________________________________________________________
/*!

\namespace genie::ncgamma

\brief    Dirac algebra for the NC single-photon amplitudes: 4x4 complex
          matrices, gamma matrices (Dirac representation), sigma^{mu nu},
          the metric and the Levi-Civita symbol.

          Conventions: g = (+,-,-,-), eps_{0123} = +1 (eps^{0123} = -1),
          gamma5 = i gamma0 gamma1 gamma2 gamma3, u-bar u = 2M. Units: GeV.

\created  December 2026
*/
//____________________________________________________________________________

#ifndef _NC_GAMMA_DIRAC_H_
#define _NC_GAMMA_DIRAC_H_

#include <array>
#include <complex>

namespace genie {
namespace ncgamma {

  using cplx = std::complex<double>;
  using Mat4 = std::array<cplx, 16>;  ///< row-major 4x4 Dirac matrix
  using Vec4 = std::array<double, 4>; ///< contravariant (E, px, py, pz)

  constexpr double kPi = 3.14159265358979323846;
  constexpr double kMetric[4] = { 1., -1., -1., -1. };

  /// Gamma matrices and algebra; a single shared instance.
  class Dirac {
  public:
    static const Dirac & Instance();

    const Mat4 & G    (int mu)         const { return fG[mu]; }
    const Mat4 & G5   ()               const { return fG5; }
    const Mat4 & Id   ()               const { return fId; }
    const Mat4 & Sigma(int mu, int nu) const { return fSigma[mu][nu]; }
    Mat4 Slash(const Vec4 & v) const;   ///< gamma^mu v_mu

    static Mat4 Zero ();
    static Mat4 Mul  (const Mat4 & a, const Mat4 & b);
    static Mat4 Add  (const Mat4 & a, const Mat4 & b);
    static Mat4 Scale(const Mat4 & a, cplx s);
    static void AddTo(Mat4 & a, const Mat4 & b, cplx s = 1.); ///< a += s b
    static Mat4 Bar  (const Mat4 & a);  ///< gamma0 a^dagger gamma0
    static cplx Trace(const Mat4 & a);
    static cplx TraceMul(const Mat4 & a, const Mat4 & b);  ///< Tr[a b]

    static double Dot   (const Vec4 & a, const Vec4 & b);
    static double Lower (const Vec4 & a, int mu) { return kMetric[mu] * a[mu]; }
    static double EpsUp (int a, int b, int c, int d); ///< eps^{abcd}

  private:
    Dirac();
    std::array<Mat4,4> fG;
    Mat4 fG5, fId;
    std::array<std::array<Mat4,4>,4> fSigma;
  };

} // ncgamma namespace
} // genie namespace

#endif // _NC_GAMMA_DIRAC_H_
