//**************************************************
// \file DREMTubesEventAction.cc
// \brief: Implementation of DREMTubesEventAction
//         class
// \author: Lorenzo Pezzotti (CERN EP-SFT-sim)
//          @lopezzot
// \start date: 7 July 2021
//**************************************************

//Includers from project files
//
#include "DREMTubesEventAction.hh"
#include "DREMTubesRunAction.hh"
#include "DREMTubesDetectorConstruction.hh"
//Includers from Geant4
//
//#include "g4root.hh"
#include "G4AnalysisManager.hh"
#include "G4RunManager.hh"
#include "G4Event.hh"
#include "G4UnitsTable.hh"
#include "Randomize.hh"
#include "G4Exception.hh"
#include "G4Proton.hh"
#include "G4Neutron.hh"
#include "G4ParticleDefinition.hh"
#include "G4SystemOfUnits.hh"

//Includers from C++
//
#include <iomanip>
#include <vector>
#include <numeric>
#include <string>


//Define constructor
//
DREMTubesEventAction::DREMTubesEventAction()
    : G4UserEventAction(),
    EnergyScin(0.),
    EnergyCher(0.),
    NofCherDet(0),
    NofScinDet(0),
    EnergyDepCalo(0.),
    //EscapedEnergy(0.),
    EscapedEnergyl(0.),
    EscapedEnergyd(0.),
    BackscatterEnergy(0.),
    PSEnergy(0.),
    VectorSignals(0.),
    VectorSignalsCher(0.),
    VecSPMT(0.),
    VecCPMT(0.),
    VecTowerE(0.) {
}

//Define de-constructor
//
DREMTubesEventAction::~DREMTubesEventAction() {}

//Define SetColumnId() and ColumnId() methods
//
void DREMTubesEventAction::SetColumnId(const std::string& name, G4int id) {
    fColumnId[name] = id;
}

G4int DREMTubesEventAction::ColumnId(const std::string& name) const {
    auto it = fColumnId.find(name);
    if (it != fColumnId.end()) return it->second;
    std::string msg = "Ntuple column '" + name + "' is filled in EventAction "
                      "but was never created in RunAction (check the column name).";
    G4Exception("DREMTubesEventAction::ColumnId", "NtupleColumnNotFound",
                FatalException, msg.c_str());
    return -1; //never reached: FatalException stops the program
}

const char* DREMTubesEventAction::BalanceName(G4int term) {
    static const char* names[kBalNTerms] = {
        "EBal_DepositedAir",   //energy deposited outside EnergyDepCalo, PSEnergy, VecLeakCounter (world air, truth absorbers, backscatter disc)
        "EBal_Neutrinos",      //neutrinos leaving (absorbers, backscatter disc, world boundary)
        "EBal_EscMuons",       //muons leaving (total energy)
        "EBal_EscNeutrons",    //neutrons leaving (kinetic energy; anti-neutrons K + m_n + m_p)
        "EBal_EscPhotons",     //photons leaving
        "EBal_EscElectrons",   //e- (kinetic) and e+ (kinetic + 2 m_e) leaving
        "EBal_EscHadrons",     //other particles leaving (p, pi, K, ions; kinetic for baryons, total otherwise)
        "EBal_NuclearBinding", //nuclear binding energy lost in hadronic interactions (<0 = released, e.g. n capture)
        "EBal_Decays",         //mass not seen in decays (-m_e per mu+ decay, +m_e per mu- decay, +1.29 MeV per hyperon -> n decay; see AvailableEnergy)
        "EBal_Other"};         //rest, ~0: EM, neutron time cut (nKiller), numerical
    return names[term];
}

//Define AvailableEnergy() method
//
//Energy that a particle with kinetic energy ekin can still give to the medium
//before the particles it ends up as are stable or leave. It is the quantity
//that the energy balance (EBal_* columns) conserves step by step: with this
//definition every process that conserves energy and baryon number gives a zero
//mismatch, and what is left (nuclear binding, ...) is what we want to measure.
//
//  particle                       available energy    why
//  -----------------------------  ------------------  -------------------------
//  nucleons, nuclei (B >= 1)      K                   baryon number is conserved:
//                                                     nucleon masses are never released
//  hyperons (B = 1, m > m_n)      K + m - m_p         the mass excess over a nucleon
//                                                     is released when they decay
//  antibaryons, antinuclei (B<0)  K + m + |B| m_p     they annihilate with |B|
//                                                     nucleons of the medium
//  e-                             K                   stable, its mass stays
//  e+                             K + 2 m_e           annihilates with an atomic e-
//  everything else (B = 0):       K + m = E           their mass is released
//  photons, mesons, muons, taus,                      (decay, absorption, annihilation)
//  neutrinos
//
//Known small leftovers (they go to EBal_Decays):
//  mu+ -> e+ nu nu      -m_e      (the e+ takes 2 m_e from the medium)
//  mu- -> e- nu nu      +m_e      (the e- mass stays)
//  Lambda -> n pi0      +(m_n - m_p) = +1.29 MeV  (hyperons are measured from m_p)
//  n -> p e- nu         -(m_n - m_p - m_e) = -0.78 MeV  (no radioactive decay in FTFP_BERT)
//An annihilation of an antibaryon on a neutron instead of a proton leaves
//+(m_n - m_p) in the hadronic term (EBal_NuclearBinding).
//
G4double DREMTubesEventAction::AvailableEnergy(const G4ParticleDefinition* def, G4double ekin) {
    static const G4double mp = G4Proton::Definition()->GetPDGMass();
    static const G4double mn = G4Neutron::Definition()->GetPDGMass();
    const G4int baryon = def->GetBaryonNumber();
    const G4double mass = def->GetPDGMass();
    const G4int pdg = def->GetPDGEncoding();

    if (baryon > 0) {
        const G4bool hyperon = baryon == 1 && mass > mn + 1.*CLHEP::MeV;
        return hyperon ? ekin + mass - mp : ekin;
    }
    if (baryon < 0) return ekin + mass - baryon * mp; //- baryon = |B|
    if (pdg == 11) return ekin;                        //e-
    if (pdg == -11) return ekin + 2.*mass;             //e+
    return ekin + mass;
}

//Define BeginOfEventAction() and EndOfEventAction() methods
//
void DREMTubesEventAction::BeginOfEventAction(const G4Event*) {

    //Initialize data memebers at begin of each event
    //
    EnergyScin = 0.;
    EnergyCher = 0.;
    NofCherDet = 0;
    NofScinDet = 0;
    EnergyDepCalo = 0.;
    //EscapedEnergy = 0.;
    EscapedEnergyl = 0.;
    EscapedEnergyd = 0.;
    BackscatterEnergy = 0.;
    PSEnergy = 0.;
    fBalance.fill(0.);

    VectorSignals.clear();
    VectorSignalsCher.clear();
    VecSPMT.clear();
    VecCPMT.clear();
    VecTowerE.clear();
    VecLeakCounter.clear();

    VectorSignals.assign(NoFibersTower*NoModulesSiPM, 0.);
    VectorSignalsCher.assign(NoFibersTower*NoModulesSiPM, 0.);
    VecSPMT.assign(NoModulesActive, 0.);
    VecCPMT.assign(NoModulesActive, 0.);
    VecTowerE.assign(NoModulesActive, 0.);
    VecLeakCounter.assign(4*NofLeakCounterLayers+1, 0.);


}

void DREMTubesEventAction::EndOfEventAction(const G4Event* event) {

    G4AnalysisManager* analysisManager = G4AnalysisManager::Instance();

    //Add all p.e. in Scin and Cher fibers before calibration
    //
    NofScinDet = std::accumulate(VecSPMT.begin(),VecSPMT.end(),0);
    NofCherDet = std::accumulate(VecCPMT.begin(),VecCPMT.end(),0);

    G4int NofPheSciSiPM = std::accumulate(VectorSignals.begin(),VectorSignals.end(),0.);
    G4int NofPheCerSiPM = std::accumulate(VectorSignalsCher.begin(),VectorSignalsCher.end(),0.);

    // NofScinDet and NofCherDet take sum of photoelectrons deposited in PMT towers
    // also those in the SiPM modules, as if they were readout with PMTs
    // to add: sum separately photoelectrons in PMT and SiPM towers

    //Fill ntuple event by event
    //entries with vectors are automatically filled
    //scalar columns are filled by name (same names as in RunAction),
    //so the order of the lines below does not matter
    //
    //Primary particle
    const auto* vertex = event->GetPrimaryVertex();
    const auto* primary = vertex ? vertex->GetPrimary() : nullptr;
    const G4double primaryParticleEnergy = primary ? primary->GetKineticEnergy() : 0.;
    const G4int primaryPDGID = primary ? primary->GetPDGcode() : 0;
    const G4ThreeVector primaryPosition = (vertex && primary) ? vertex->GetPosition() : G4ThreeVector();

    analysisManager->FillNtupleDColumn(ColumnId("PrimaryParticleEnergy"), primaryParticleEnergy);
    analysisManager->FillNtupleIColumn(ColumnId("PrimaryPDGID"), primaryPDGID);
    analysisManager->FillNtupleDColumn(ColumnId("PrimaryX"), primaryPosition.x());
    analysisManager->FillNtupleDColumn(ColumnId("PrimaryY"), primaryPosition.y());

    //Energy deposited (truth level)
    analysisManager->FillNtupleDColumn(ColumnId("EnergyDepCalo"), EnergyDepCalo);
    analysisManager->FillNtupleDColumn(ColumnId("EnergyScin"), EnergyScin);
    analysisManager->FillNtupleDColumn(ColumnId("EnergyCher"), EnergyCher);
    analysisManager->FillNtupleDColumn(ColumnId("PSEnergy"), PSEnergy);

    //Backscattering
    analysisManager->FillNtupleDColumn(ColumnId("BackscatterEnergy"), BackscatterEnergy);    

    //Leakage energy (l = lateral, d = longitudinal)
    analysisManager->FillNtupleDColumn(ColumnId("EscapedEnergyl"), EscapedEnergyl);
    analysisManager->FillNtupleDColumn(ColumnId("EscapedEnergyd"), EscapedEnergyd);

    //Photoelectrons detected (PMT and SiPM)
    analysisManager->FillNtupleDColumn(ColumnId("NofPMTScinDet"), NofScinDet);
    analysisManager->FillNtupleDColumn(ColumnId("NofPMTCherDet"), NofCherDet);
    analysisManager->FillNtupleDColumn(ColumnId("NofSiPMScinDet"), NofPheSciSiPM);
    analysisManager->FillNtupleDColumn(ColumnId("NofSiPMCherDet"), NofPheCerSiPM);
    if (fSavePrimaryDirection) {
        const auto direction = primary && primary->GetTotalMomentum() > 0.
            ? primary->GetMomentumDirection() : G4ThreeVector();
        analysisManager->FillNtupleDColumn(ColumnId("PrimaryDirX"), direction.x());
        analysisManager->FillNtupleDColumn(ColumnId("PrimaryDirY"), direction.y());
        analysisManager->FillNtupleDColumn(ColumnId("PrimaryDirZ"), direction.z());
    }
    //Energy balance: sum of the EBal_* terms = available energy of the primary
    for (G4int i = 0; i < kBalNTerms; ++i) {
        analysisManager->FillNtupleDColumn(ColumnId(BalanceName(i)), fBalance[i]);
    }
    analysisManager->AddNtupleRow();
    //Vector entries in ntuple are automatically filled

}

//**************************************************