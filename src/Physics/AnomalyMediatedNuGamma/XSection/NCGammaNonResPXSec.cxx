//____________________________________________________________________________
/*
 Copyright (c) 2003-2025, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org
*/
//____________________________________________________________________________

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
#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaNonResPXSec.h"

using namespace genie;
using namespace genie::constants;

namespace {

  /// Integrand in (ln E_gamma, cos theta_gamma, cos theta_l, phi_l);
  /// phi_gamma is integrated analytically (factor 2 pi).
  class NCGammaIntegrand : public ROOT::Math::IBaseFunctionMultiDim {
  public:
    NCGammaIntegrand(const NCGammaNonResPXSec * m, int nucpdg, bool anti, double Ev) :
      fM(m), fNucPdg(nucpdg), fAnti(anti), fEv(Ev) {}
    unsigned int NDim() const override { return 4; }
    ROOT::Math::IBaseFunctionMultiDim * Clone() const override {
      return new NCGammaIntegrand(fM, fNucPdg, fAnti, fEv);
    }
  private:
    double DoEval(const double * x) const override {
      const double Eg  = TMath::Exp(x[0]);
      const double sg  = TMath::Sqrt(TMath::Max(0., 1. - x[1]*x[1]));
      const double sl  = TMath::Sqrt(TMath::Max(0., 1. - x[2]*x[2]));
      const TVector3 kg(Eg*sg, 0., Eg*x[1]);
      const TVector3 nl(sl*TMath::Cos(x[3]), sl*TMath::Sin(x[3]), x[2]);
      return fM->FreeNucleonD5XSec(fNucPdg, fAnti, fEv, kg, nl) * Eg;
    }
    const NCGammaNonResPXSec * fM;
    int fNucPdg; bool fAnti; double fEv;
  };

} // namespace

//____________________________________________________________________________
NCGammaNonResPXSec::NCGammaNonResPXSec() :
XSecAlgorithmI("genie::NCGammaNonResPXSec")
{
}
//____________________________________________________________________________
NCGammaNonResPXSec::NCGammaNonResPXSec(string config) :
XSecAlgorithmI("genie::NCGammaNonResPXSec", config)
{
}
//____________________________________________________________________________
NCGammaNonResPXSec::~NCGammaNonResPXSec()
{
}
//____________________________________________________________________________
ncgamma::Kine NCGammaNonResPXSec::FreeNucleonKine(
  double Ev, const TVector3 & kg, const TVector3 & nl) const
{
  return fAmp->MakeKine({0., 0., Ev}, {kg.X(), kg.Y(), kg.Z()}, {nl.X(), nl.Y(), nl.Z()});
}
//____________________________________________________________________________
double NCGammaNonResPXSec::FreeNucleonD5XSec(
  int nucleon_pdg, bool antinu, double Ev,
  const TVector3 & kg, const TVector3 & nl) const
{
  if (kg.Mag() < fEgammaMin) return 0.;
  const ncgamma::Kine kin = this->FreeNucleonKine(Ev, kg, nl);
  return fAmp->D5XSec(kin, pdg::IsProton(nucleon_pdg) ? +1 : -1, antinu);
}
//____________________________________________________________________________
double NCGammaNonResPXSec::XSec(
  const Interaction * interaction, KinePhaseSpace_t kps) const
{
  if (! this->ValidProcess   (interaction)) return 0.;
  if (! this->ValidKinematics(interaction)) return 0.;
  if (kps != kPSEgOlOgfE) {
    LOG("NCGammaNonRes", pWARN)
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
                  pdg::IsAntiNeutrino(init.ProbePdg()), k.E(), kg3, nl3);

  if (! interaction->TestBit(kIAssumeFreeNucleon)) {
    const int nucpdgc = tgt.HitNucPdg();
    xsec *= pdg::IsProton(nucpdgc) ? tgt.Z() : tgt.N();
  }
  return xsec;
}
//____________________________________________________________________________
double NCGammaNonResPXSec::Integral(const Interaction * interaction) const
{
  if (! this->ValidProcess(interaction)) return 0.;

  const InitialState & init = interaction->InitState();
  const Target &       tgt  = init.Tgt();
  const double Ev = init.ProbeE(kRfHitNucRest);
  if (Ev <= fEgammaMin) return 0.;

  const int  nucpdg = tgt.HitNucPdg();
  const bool isp    = pdg::IsProton(nucpdg);
  const bool anti   = pdg::IsAntiNeutrino(init.ProbePdg());

  NCGammaIntegrand f(this, nucpdg, anti, Ev);
  ROOT::Math::IntegratorMultiDim ig(f, ROOT::Math::IntegrationMultiDim::kADAPTIVE,
                                    0., fIntRelTol, fIntMaxEval);
  const double xmin[4] = { TMath::Log(fEgammaMin), -1., -1., 0.     };
  const double xmax[4] = { TMath::Log(Ev),          1.,  1., 2.*kPi };
  double xsec = 2. * kPi * ig.Integral(xmin, xmax);

  LOG("NCGammaNonRes", pINFO)
    << "xsec(nu N -> nu N gamma, free " << (isp ? "p" : "n") << ", E = "
    << Ev << " GeV) = " << xsec / (1E-38 * units::cm2) << " 1E-38 cm2";

  if (! interaction->TestBit(kIAssumeFreeNucleon))
    xsec *= isp ? tgt.Z() : tgt.N();
  return xsec;
}
//____________________________________________________________________________
bool NCGammaNonResPXSec::ValidProcess(const Interaction * interaction) const
{
  if (interaction->TestBit(kISkipProcessChk)) return true;
  const ProcessInfo &  proc = interaction->ProcInfo();
  const InitialState & init = interaction->InitState();
  if (! proc.IsAMNuGamma() || ! proc.IsWeakNC()) return false;
  if (! pdg::IsNeutrino(init.ProbePdg()) && ! pdg::IsAntiNeutrino(init.ProbePdg())) return false;
  return pdg::IsNeutronOrProton(init.Tgt().HitNucPdg());
}
//____________________________________________________________________________
bool NCGammaNonResPXSec::ValidKinematics(const Interaction * interaction) const
{
  if (interaction->TestBit(kISkipKinematicChk)) return true;
  return interaction->InitState().ProbeE(kRfHitNucRest) > fEgammaMin;
}
//____________________________________________________________________________
void NCGammaNonResPXSec::Configure(const Registry & config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}
//____________________________________________________________________________
void NCGammaNonResPXSec::Configure(string config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}
//____________________________________________________________________________
void NCGammaNonResPXSec::LoadConfig(void)
{
  ncgamma::Params p;
  double thw;
  GetParam("WeinbergAngle", thw);
  p.sin2W = TMath::Power(TMath::Sin(thw), 2);
  p.M     = kNucleonMass;
  p.mpi   = kPi0Mass;
  p.alpha = kAem;
  p.GF    = kGF;
  GetParamDef("NCGammaNonRes-Ma",     p.MA,     1.0);
  GetParamDef("NCGammaNonRes-Mv",     p.MD,     0.84);
  GetParamDef("NCGammaNonRes-gA",     p.gA,     1.267);
  GetParamDef("NCGammaNonRes-fpi",    p.fpi,    0.0924);
  GetParamDef("NCGammaNonRes-GEn-a",  p.GEn_a,  0.942);
  GetParamDef("NCGammaNonRes-GEn-b",  p.GEn_b,  4.61);
  GetParamDef("NCGammaNonRes-DoNP",   p.doNP,   true);
  GetParamDef("NCGammaNonRes-DoPiEx", p.doPiEx, true);
  GetParamDef("NCGammaNonRes-DoOmegaEx", p.doOmega, true);
  GetParamDef("NCGammaNonRes-DoRhoEx",   p.doRho,   true);
  GetParamDef("NCGammaNonRes-MesonInterference", p.mesonInterference, true);
  GetParamDef("NCGammaNonRes-gOmegaNN", p.gOmegaNN, 10.);
  GetParamDef("NCGammaNonRes-gPrime",   p.gPrime,   20./3.);
  GetParamDef("NCGammaNonRes-gRho",     p.gRho,     6.);
  GetParamDef("NCGammaNonRes-gRhoNN",   p.gRhoNN,   3.);
  GetParamDef("NCGammaNonRes-MAnom",    p.MAnom,    1.2);
  GetParamDef("NCGammaNonRes-LambdaNN", p.LambdaNN, 1.5);
  fAmp = std::make_unique<ncgamma::NCGammaNonResAmplitude>(p);

  GetParamDef("NCGammaNonRes-EgammaMin", fEgammaMin,  0.005);
  GetParamDef("NCGammaNonRes-IntRelTol", fIntRelTol,  1E-3);
  GetParamDef("NCGammaNonRes-IntMaxEval", fIntMaxEval, 2000000);
}
//____________________________________________________________________________
