//____________________________________________________________________________
/*
 Copyright (c) 2003-2025, The GENIE Collaboration
 For the full text of the license visit http://copyright.genie-mc.org
*/
//____________________________________________________________________________

#include <TMath.h>

#include "Framework/Algorithm/AlgFactory.h"
#include "Framework/Conventions/Constants.h"
#include "Framework/Conventions/KinePhaseSpace.h"
#include "Framework/EventGen/EVGThreadException.h"
#include "Framework/EventGen/EventGeneratorI.h"
#include "Framework/EventGen/RunningThreadInfo.h"
#include "Framework/GHEP/GHepParticle.h"
#include "Framework/GHEP/GHepRecord.h"
#include "Framework/Messenger/Messenger.h"
#include "Framework/Numerical/RandomGen.h"
#include "Framework/ParticleData/PDGCodes.h"
#include "Framework/ParticleData/PDGUtils.h"
#include "Physics/AnomalyMediatedNuGamma/EventGen/NCGammaGenerator.h"
#include "Physics/AnomalyMediatedNuGamma/XSection/NCGammaPXSec.h"
#include "Physics/NuclearState/PauliBlocker.h"

using namespace genie;
using namespace genie::constants;

namespace {
  void Fail(const char * reason)
  {
    genie::exceptions::EVGThreadException exception;
    exception.SetReason(reason);
    exception.SwitchOnFastForward();
    throw exception;
  }
}

//___________________________________________________________________________
NCGammaGenerator::NCGammaGenerator() :
HadronicSystemGenerator("genie::NCGammaGenerator")
{
}
//___________________________________________________________________________
NCGammaGenerator::NCGammaGenerator(string config) :
HadronicSystemGenerator("genie::NCGammaGenerator", config)
{
}
//___________________________________________________________________________
NCGammaGenerator::~NCGammaGenerator()
{
}
//___________________________________________________________________________
double NCGammaGenerator::Weight(
  const NCGammaPXSec * model, int nucpdg, bool anti, double Ev,
  const double * u, TVector3 & kg, TVector3 & nl, double density) const
{
  // u in [0,1)^5 -> (ln E_gamma, cos theta_gamma, phi_gamma, cos theta_l, phi_l)
  const double lo = TMath::Log(model->EgammaMin()), hi = TMath::Log(Ev);
  const double Eg = TMath::Exp(lo + (hi - lo) * u[0]);
  const double cg = 2.*u[1] - 1., sg = TMath::Sqrt(1. - cg*cg), pg = 2.*kPi*u[2];
  const double cl = 2.*u[3] - 1., sl = TMath::Sqrt(1. - cl*cl), pl = 2.*kPi*u[4];
  kg.SetXYZ(Eg*sg*TMath::Cos(pg), Eg*sg*TMath::Sin(pg), Eg*cg);
  nl.SetXYZ(sl*TMath::Cos(pl), sl*TMath::Sin(pl), cl);
  return model->FreeNucleonD5XSec(nucpdg, anti, Ev, kg, nl, density) * Eg; // dE_gamma = E_gamma dlnE_gamma
}
//___________________________________________________________________________
double NCGammaGenerator::MaxWeight(
  const NCGammaPXSec * model, int nucpdg, bool anti, double Ev) const
{
  const int ibin = int(Ev / fEvBinWidth);
  const auto key = std::make_tuple(nucpdg, anti, ibin);
  auto it = fMaxCache.find(key);
  if (it != fMaxCache.end()) return it->second;

  // scan at the upper edge of the bin, where the weights are largest
  const double Escan = (ibin + 1) * fEvBinWidth;
  TRandom3 & rnd = RandomGen::Instance()->RndKine();
  TVector3 kg, nl;
  double wmax = 0., u[5];
  for (int i = 0; i < fNScan; ++i) {
    for (double & x : u) x = rnd.Rndm();
    wmax = TMath::Max(wmax, this->Weight(model, nucpdg, anti, Escan, u, kg, nl));
  }
  wmax *= fSafetyFactor;
  LOG("NCGamma", pINFO)
    << "Max weight for nucleon " << nucpdg << (anti ? " (nubar)" : " (nu)")
    << ", E < " << Escan << " GeV: " << wmax;
  fMaxCache[key] = wmax;
  return wmax;
}
//___________________________________________________________________________
void NCGammaGenerator::ProcessEventRecord(GHepRecord * evrec) const
{
  const EventGeneratorI * evg = RunningThreadInfo::Instance()->RunningThread();
  const NCGammaPXSec * model =
    dynamic_cast<const NCGammaPXSec *>(evg->CrossSectionAlg());
  if (!model) {
    LOG("NCGamma", pFATAL) << "Cross section model is not genie::NCGammaPXSec";
    exit(1);
  }

  Interaction * interaction = evrec->Summary();
  GHepParticle * nu  = evrec->Probe();
  GHepParticle * hit = evrec->HitNucleon();
  const int  nucpdg = hit->Pdg();

  // store the struck-nucleon radius (as the QEL generators do) for the
  // in-medium Delta; free-nucleon max weights stay an upper bound near the peak
  interaction->InitStatePtr()->TgtPtr()->SetHitNucPosition(hit->X4()->Vect().Mag());
  const double density = model->LocalDensity(interaction);
  const bool anti   = pdg::IsAntiNeutrino(nu->Pdg());

  // hit-nucleon rest frame (on-shell), with the neutrino along +z
  const double   M    = model->NucleonMass();
  const TVector3 pN   = hit->P4()->Vect();
  const TVector3 beta = pN * (1. / TMath::Sqrt(pN.Mag2() + M*M));
  TLorentzVector k = *nu->P4();
  k.Boost(-beta);
  const double Ev = k.E();
  if (Ev <= model->EgammaMin()) Fail("No available phase space");

  const TVector3 uz = k.Vect().Unit(), ux = uz.Orthogonal().Unit(), uy = uz.Cross(ux);
  auto ToLab = [&](const ncgamma::Vec4 & v) {
    TLorentzVector p(v[1]*ux + v[2]*uy + v[3]*uz, v[0]);
    p.Boost(beta);
    return p;
  };

  double kF = 0.;
  if (fDoPauliBlocking && evrec->TargetNucleus())
    kF = fPauliBlocker->GetFermiMomentum(interaction->InitState().Tgt(), nucpdg,
                                         hit->X4()->Vect().Mag());

  double wmax = this->MaxWeight(model, nucpdg, anti, Ev);
  TRandom3 & rnd = RandomGen::Instance()->RndKine();
  TVector3 kg, nl;
  double u[5];
  bool accepted = false;
  for (int iter = 0; iter < fMaxIterations && !accepted; ++iter) {
    for (double & x : u) x = rnd.Rndm();
    const double w = this->Weight(model, nucpdg, anti, Ev, u, kg, nl, density);
    if (w > wmax) {
      LOG("NCGamma", pWARN)
        << "Weight " << w << " exceeds max " << wmax << " at E = " << Ev << "; raising max";
      wmax = w * fSafetyFactor;
      fMaxCache[std::make_tuple(nucpdg, anti, int(Ev / fEvBinWidth))] = wmax;
    }
    accepted = (w > wmax * rnd.Rndm());
    if (accepted && kF > 0.)
      accepted = ToLab(model->FreeNucleonKine(Ev, kg, nl).pp).P() >= kF;
  }
  if (!accepted) Fail("Could not select a valid kinematics");

  const ncgamma::Kine kin = model->FreeNucleonKine(Ev, kg, nl);

  const TLorentzVector p4l = ToLab(kin.kp);
  const TLorentzVector p4g = ToLab(kin.kg);
  const TLorentzVector p4N = ToLab(kin.pp);
  const TLorentzVector & vtx = *nu->X4();

  // nu' first (probe's only daughter), then the recoil nucleon so that it is
  // the hit nucleon's first daughter (GENIE convention), then the photon
  const int mom = evrec->HitNucleonPosition();
  const GHepStatus_t ist = evrec->TargetNucleus() ? kIStHadronInTheNucleus : kIStStableFinalState;
  evrec->AddParticle(nu->Pdg(), kIStStableFinalState, evrec->ProbePosition(), -1, -1, -1, p4l, vtx);
  evrec->AddParticle(nucpdg,    ist,                  mom,                    -1, -1, -1, p4N, vtx);
  evrec->AddParticle(kPdgGamma, kIStStableFinalState, mom,                    -1, -1, -1, p4g, vtx);
  this->AddTargetNucleusRemnant(evrec);

  Kinematics * kine = interaction->KinePtr();
  const TLorentzVector q = *nu->P4() - p4l;
  kine->SetQ2(-q.M2(), true);
  kine->SetW ((p4N + p4g).M(), true);
  kine->Sett ((q - p4g).M2(), true);
  kine->SetFSLeptonP4(p4l);
  kine->SetHadSystP4 (p4g);
  evrec->SetDiffXSec(model->XSec(interaction, kPSEgOlOgfE), kPSEgOlOgfE);
}
//___________________________________________________________________________
void NCGammaGenerator::Configure(const Registry & config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}
//___________________________________________________________________________
void NCGammaGenerator::Configure(string config)
{
  Algorithm::Configure(config);
  this->LoadConfig();
}
//___________________________________________________________________________
void NCGammaGenerator::LoadConfig(void)
{
  GetParamDef("MaxXSec-SafetyFactor", fSafetyFactor,  2.0);
  GetParamDef("MaxXSec-NScan",        fNScan,         50000);
  GetParamDef("MaxXSec-EvBinWidth",   fEvBinWidth,    0.02);
  GetParamDef("MaxIterations",        fMaxIterations, 1000000);
  GetParamDef("DoPauliBlocking",      fDoPauliBlocking, true);
  fPauliBlocker = dynamic_cast<const PauliBlocker *>(
    AlgFactory::Instance()->GetAlgorithm("genie::PauliBlocker", "Default"));
  fMaxCache.clear();
}
//___________________________________________________________________________
