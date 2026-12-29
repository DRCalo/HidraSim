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
        "EBal_EscNeutrons",    //neutrons leaving (kinetic energy; anti-neutrons K + m + m_p)
        "EBal_EscPhotons",     //photons leaving
        "EBal_EscElectrons",   //e- (kinetic) and e+ (kinetic + 2 m_e) leaving
        "EBal_EscHadrons",     //other particles leaving (p, pi, K, ions; kinetic for baryons, total otherwise)
        "EBal_NuclearBinding", //nuclear binding energy lost in hadronic interactions (<0 = released, e.g. n capture)
        "EBal_Decays",         //mass not seen in decays (-m_e per mu+ decay: the e+ later annihilates with an atomic e-; +m_e per mu- decay)
        "EBal_Other"};         //rest, ~0: EM, neutron time cut (nKiller), numerical
    return names[term];
}

G4double DREMTubesEventAction::AvailableEnergy(const G4ParticleDefinition* def, G4double ekin) {
    static const G4double mp = G4Proton::Definition()->GetPDGMass();
    static const G4double mn = G4Neutron::Definition()->GetPDGMass();
    const G4double baryon = def->GetBaryonNumber();
    const G4double mass = def->GetPDGMass();
    //nucleons and nuclei: kinetic; hyperons (single baryon heavier than n):
    //kinetic + mass excess over the proton, released when they decay
    if (baryon > 0) return (baryon == 1 && mass > mn + 1.*CLHEP::MeV) ? ekin + mass - mp : ekin;
    //antibaryons annihilate with a nucleon of the medium
    if (baryon < 0) return ekin + mass + mp;
    if (def->GetPDGEncoding() == 11) return ekin;    //e-
    if (def->GetPDGEncoding() == -11) return ekin + 2.*mass; //e+ annihilates with an atomic e-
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