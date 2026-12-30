//____________________________________________________________________________
/*
 Copyright (c) 2003-2025, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org
*/
//____________________________________________________________________________

#include <vector>

#include <TMath.h>
#include <Math/IFunction.h>
#include <Math/IntegratorMultiDim.h>

#include "Framework/Algorithm/AlgConfigPool.h"
#include "Framework/Conventions/Constants.h"
#include "Framework/Conventions/RefFrame.h"
#include "Framework/Conventions/Units.h"
#include "Framework/Messenger/Messenger.h"
#include "Framework/ParticleData/PDGCodes.h"
#include "Framework/ParticleData/PDGUtils.h"
#include "Physics/NuclearState/NuclearUtils.h"
#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaPXSec.h"

using namespace genie;
using namespace genie::constants;

namespace {

  /// Integrand in (ln E_gamma, cos theta_gamma, cos theta_l, phi_l);
  /// phi_gamma is integrated analytically (factor 2 pi).
  class NCGammaIntegrand : public ROOT::Math::IBaseFunctionMultiDim {
  public:
    NCGammaIntegrand(const NCGammaPXSec * m, int nucpdg, bool anti, double Ev, double rho = 0.) :
      fM(m), fNucPdg(nucpdg), fAnti(anti), fEv(Ev), fRho(rho) {}
    unsigned int NDim() const override { return 4; }
    ROOT::Math::IBaseFunctionMultiDim * Clone() const override {
      return new NCGammaIntegrand(fM, fNucPdg, fAnti, fEv, fRho);
    }
  private:
    double DoEval(const double * x) const override {
      const double Eg  = TMath::Exp(x[0]);
      const double sg  = TMath::Sqrt(TMath::Max(0., 1. - x[1]*x[1]));
      const double sl  = TMath::Sqrt(TMath::Max(0., 1. - x[2]*x[2]));
      const TVector3 kg(Eg*sg, 0., Eg*x[1]);
      const TVector3 nl(sl*TMath::Cos(x[3]), sl*TMath::Sin(x[3]), x[2]);
      return fM->FreeNucleonD5XSec(fNucPdg, fAnti, fEv, kg, nl, fRho) * Eg;
    }
    const NCGammaPXSec * fM;
    int fNucPdg; bool fAnti; double fEv, fRho;
  };

} // namespace

//____________________________________________________________________________
NCGammaPXSec::NCGammaPXSec() :
XSecAlgorithmI("genie::NCGammaPXSec")
{
}
//____________________________________________________________________________
NCGammaPXSec::NCGammaPXSec(string config) :
XSecAlgorithmI("genie::NCGammaPXSec", config)
{
}
//____________________________________________________________________________
NCGammaPXSec::~NCGammaPXSec()
{
}
//____________________________________________________________________________
ncgamma::Kine NCGammaPXSec::FreeNucleonKine(
  double Ev, const TVector3 & kg, const TVector3 & nl) const
{
  return fAmp->MakeKine({0., 0., Ev}, {kg.X(), kg.Y(), kg.Z()}, {nl.X(), nl.Y(), nl.Z()});
}
//____________________________________________________________________________
double NCGammaPXSec::FreeNucleonD5XSec(
  int nucleon_pdg, bool antinu, double Ev,
  const TVector3 & kg, const TVector3 & nl, double density) const
{
  if (kg.Mag() < fEgammaMin) return 0.;
  ncgamma::Kine kin = this->FreeNucleonKine(Ev, kg, nl);
  kin.density = density;
  return fAmp->D5XSec(kin, pdg::IsProton(nucleon_pdg) ? +1 : -1, antinu);
}
//____________________________________________________________________________
double NCGammaPXSec::XSec(
  const Interaction * interaction, KinePhaseSpace_t kps) const
{
  if (! this->ValidProcess   (interaction)) return 0.;
  if (! this->ValidKinematics(interaction)) return 0.;
  if (kps != kPSEgOlOgfE) {
    LOG("NCGamma", pWARN)
      << "Only " << KinePhaseSpace::AsString(kPSEgOlOgfE) << " is implemented";
    return 0.;
  }

  const InitialState & init = interaction->InitState();
  const Target &       tgt  = init.Tgt();

  // boost to the rest frame of the (on-shell) hit nucleon
  const TVector3 pN = tgt.HitNucP4().Vect();
  const double   MN = this->NucleonMass();
  const TVector3 beta = pN * (1. / TMath::Sqrt(pN.Mag2() + MN*MN));

  TLorentzVector * pv = init.GetProbeP4(kRfLab);
  TLorentzVector k(*pv);
  delete pv;
  TLorentzVector kl = interaction->Kine().FSLeptonP4();
  TLorentzVector kg = interaction->Kine().HadSystP4();
  k.Boost(-beta); kl.Boost(-beta); kg.Boost(-beta);

  // rotate so that the neutrino is along +z
  const TVector3 uz = k.Vect().Unit();
  TVector3 kg3 = kg.Vect(), nl3 = kl.Vect().Unit();
  const TVector3 ux = uz.Orthogonal().Unit(), uy = uz.Cross(ux);
  kg3.SetXYZ(kg3.Dot(ux), kg3.Dot(uy), kg3.Dot(uz));
  nl3.SetXYZ(nl3.Dot(ux), nl3.Dot(uy), nl3.Dot(uz));

  double xsec = this->FreeNucleonD5XSec(tgt.HitNucPdg(),
                  pdg::IsAntiNeutrino(init.ProbePdg()), k.E(), kg3, nl3,
                  this->LocalDensity(interaction));

  if (! interaction->TestBit(kIAssumeFreeNucleon)) {
    const int nucpdgc = tgt.HitNucPdg();
    xsec *= pdg::IsProton(nucpdgc) ? tgt.Z() : tgt.N();
  }
  return xsec;
}
//____________________________________________________________________________
double NCGammaPXSec::Integral(const Interaction * interaction) const
{
  if (! this->ValidProcess(interaction)) return 0.;

  const InitialState & init = interaction->InitState();
  const Target &       tgt  = init.Tgt();
  const double Ev = init.ProbeE(kRfHitNucRest);
  if (Ev <= fEgammaMin) return 0.;

  const int  nucpdg = tgt.HitNucPdg();
  const bool isp    = pdg::IsProton(nucpdg);
  const bool anti   = pdg::IsAntiNeutrino(init.ProbePdg());

  const double xmin[4] = { TMath::Log(fEgammaMin), -1., -1., 0.     };
  const double xmax[4] = { TMath::Log(Ev),          1.,  1., 2.*kPi };
  auto integral = [&](double rho) {
    NCGammaIntegrand f(this, nucpdg, anti, Ev, rho);
    ROOT::Math::IntegratorMultiDim ig(f, ROOT::Math::IntegrationMultiDim::kADAPTIVE,
                                      0., fIntRelTol, fIntMaxEval);
    return 2. * kPi * ig.Integral(xmin, xmax);
  };

  double xsec = 0.;
  const bool medium = fInMedium && tgt.IsNucleus() && !interaction->TestBit(kIAssumeFreeNucleon);
  if (!medium) {
    xsec = integral(0.);
  } else {
    // average over the nuclear density profile (Gauss-Legendre in r on [0, Rmax])
    const int A = tgt.A();
    const double Rmax = 3. * TMath::Power(A, 1./3.) + 4.;   // fm
    std::vector<double> xg(fNRadial), wg(fNRadial);
    for (int i = 0; i < fNRadial; ++i) {                      // Newton iteration for the Legendre roots
      double x = TMath::Cos(kPi * (i + 0.75) / (fNRadial + 0.5)), dp = 0.;
      for (int it = 0; it < 100; ++it) {
        double p0 = 1., p1 = x;
        for (int k = 2; k <= fNRadial; ++k) { const double p2 = ((2*k - 1) * x * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; }
        dp = fNRadial * (x * p1 - p0) / (x*x - 1.);
        const double dx = p1 / dp; x -= dx;
        if (TMath::Abs(dx) < 1E-14) break;
      }
      xg[i] = x; wg[i] = 2. / ((1. - x*x) * dp*dp);
    }
    double norm = 0.;
    for (int i = 0; i < fNRadial; ++i) {
      const double r = 0.5 * Rmax * (xg[i] + 1.), w = 0.5 * Rmax * wg[i];
      const double shape = utils::nuclear::Density(r, A);     // normalized to 1
      const double wr = w * 4. * kPi * r*r * shape;
      xsec += wr * integral(A * shape);
      norm += wr;
    }
    xsec /= norm;
  }

  LOG("NCGamma", pINFO)
    << "xsec(nu N -> nu N gamma, free " << (isp ? "p" : "n") << ", E = "
    << Ev << " GeV) = " << xsec / (1E-38 * units::cm2) << " 1E-38 cm2";

  if (! interaction->TestBit(kIAssumeFreeNucleon))
    xsec *= isp ? tgt.Z() : tgt.N();
  return xsec;
}
//____________________________________________________________________________
double NCGammaPXSec::LocalDensity(const Interaction * interaction) const
{
  const Target & tgt = interaction->InitState().Tgt();
  if (!fInMedium || !tgt.IsNucleus() || interaction->TestBit(kIAssumeFreeNucleon)) return 0.;
  return tgt.A() * utils::nuclear::Density(tgt.HitNucPosition(), tgt.A());
}
//____________________________________________________________________________
bool NCGammaPXSec::ValidProcess(const Interaction * interaction) const
{
  if (interaction->TestBit(kISkipProcessChk)) return true;
  const ProcessInfo &  proc = interaction->ProcInfo();
  const InitialState & init = interaction->InitState();
  if (! proc.IsAMNuGamma() || ! proc.IsWeakNC()) return false;
  if (! pdg::IsNeutrino(init.ProbePdg()) && ! pdg::IsAntiNeutrino(init.ProbePdg())) return false;
  return pdg::IsNeutronOrProton(init.Tgt().HitNucPdg());
}
//____________________________________________________________________________
bool NCGammaPXSec::ValidKinematics(const Interaction * interaction) const
{
  if (interaction->TestBit(kISkipKinematicChk)) return true;
  return interaction->InitState().ProbeE(kRfHitNucRest) > fEgammaMin;
}
//____________________________________________________________________________
void NCGammaPXSec::Configure(const Registry & config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}
//____________________________________________________________________________
void NCGammaPXSec::Configure(string config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}
//____________________________________________________________________________
void NCGammaPXSec::LoadConfig(void)
{
  ncgamma::Params p;
  double thw;
  GetParam("WeinbergAngle", thw);
  p.nucleon.sin2W = TMath::Power(TMath::Sin(thw), 2);
  p.nucleon.M     = kNucleonMass;
  p.meson.mpi0    = kPi0Mass;
  p.alpha         = kAem;
  p.GF            = kGF;
  // nucleon form factors
  GetParamDef("NCGamma-Ma",    p.nucleon.MA,    1.0);
  GetParamDef("NCGamma-Mv",    p.nucleon.MD,    0.84);
  GetParamDef("NCGamma-gA",    p.nucleon.gA,    1.267);
  GetParamDef("NCGamma-GEn-a", p.nucleon.GEn_a, 0.942);
  GetParamDef("NCGamma-GEn-b", p.nucleon.GEn_b, 4.61);
  // Delta(1232)
  GetParamDef("NCGamma-MDelta",      p.MDelta,     1.232);
  GetParamDef("NCGamma-Delta-fstar", p.fstar,      2.14);
  GetParamDef("NCGamma-Delta-C3V0",  p.delta.C3V0, 2.13);
  GetParamDef("NCGamma-Delta-C4V0",  p.delta.C4V0, -1.51);
  GetParamDef("NCGamma-Delta-C5V0",  p.delta.C5V0, 0.48);
  GetParamDef("NCGamma-Delta-Mv",    p.delta.MV,   0.84);
  GetParamDef("NCGamma-Delta-C5A0",  p.delta.C5A0, 1.00);
  GetParamDef("NCGamma-Delta-Ma",    p.delta.MA,   0.93);
  // t-channel mesons
  GetParamDef("NCGamma-fpi",      p.meson.fpi,      0.0924);
  GetParamDef("NCGamma-gOmegaNN", p.meson.gOmegaNN, 10.);
  GetParamDef("NCGamma-gPrime",   p.meson.gPrime,   20./3.);
  GetParamDef("NCGamma-gRho",     p.meson.gRho,     6.);
  GetParamDef("NCGamma-gRhoNN",   p.meson.gRhoNN,   3.);
  GetParamDef("NCGamma-MAnom",    p.meson.MAnom,    1.2);
  GetParamDef("NCGamma-LambdaNN", p.meson.LambdaNN, 1.5);
  // terms and interference groups
  GetParamDef("NCGamma-DoNP",      p.doNP,    true);
  GetParamDef("NCGamma-DoPiEx",    p.doPiEx,  true);
  GetParamDef("NCGamma-DoOmegaEx", p.doOmega, true);
  GetParamDef("NCGamma-DoRhoEx",   p.doRho,   true);
  GetParamDef("NCGamma-DoDelta",   p.doDelta, true);
  GetParamDef("NCGamma-DoN1520",   p.doN1520, true);
  GetParamDef("NCGamma-DeltaInMedium", fInMedium, true);
  p.deltaInMedium = fInMedium;
  GetParamDef("NCGamma-NRadial",   fNRadial,  8);
  GetParamDef("NCGamma-N1520-Width", p.GammaN1520,   0.115);
  GetParamDef("NCGamma-N1520-C5A0",  p.n1520.C5A0,  -2.14);
  GetParamDef("NCGamma-N1520-Ma",    p.n1520.MA,     1.0);
  GetParamDef("NCGamma-N1520-NeutronProtonQ2Shape", p.n1520.neutronProtonQ2Shape, true);
  GetParamDef("NCGamma-MesonInterference", p.mesonInterference, true);
  GetParamDef("NCGamma-DeltaInterference", p.deltaInterference, true);
  fAmp = std::make_unique<ncgamma::NCGammaAmplitude>(p);

  GetParamDef("NCGamma-EgammaMin",  fEgammaMin,  0.005);
  GetParamDef("NCGamma-IntRelTol",  fIntRelTol,  1E-3);
  GetParamDef("NCGamma-IntMaxEval", fIntMaxEval, 4000000);
}
//____________________________________________________________________________
