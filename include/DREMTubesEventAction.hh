//**************************************************
// \file DREMTubesEventAction.hh
// \brief: Definition of DREMTubesEventAction class
// \author: Lorenzo Pezzotti (CERN EP-SFT-sim) @lopezzot
// \start date: 7 July 2021
//**************************************************

//Prevent including header multiple times
//
#ifndef DREMTubesEventAction_h
#define DREMTubesEventAction_h 1

//Includers from Geant4
//
#include "G4UserEventAction.hh"
#include "globals.hh"

//Includers from C++
//
#include <map>
#include <string>
#include <vector>
#include <array>
class G4ParticleDefinition;

class DREMTubesEventAction : public G4UserEventAction {

    public:
        //Constructor
        //
        DREMTubesEventAction();
        void SetSavePrimaryDirection(G4bool value) { fSavePrimaryDirection = value; }
        //De-constructor
        //
        virtual ~DREMTubesEventAction();

        virtual void  BeginOfEventAction(const G4Event* event);
        virtual void    EndOfEventAction(const G4Event* event);

        void AddScin(G4double de);//Add energy in scintillating fibers
        void AddCher(G4double de);//Add energy in Cherenkov fibers
        void Addenergy(G4double de);//Add energy depositedin calo
        void SaveAbsorberMaterial(G4String AbsorberMaterialName);
        //void AddEscapedEnergy(G4double escapedenergy);
        void AddEscapedEnergyl(G4double escapedenergy);
        void AddEscapedEnergyd(G4double escapedenergy);
        void AddBackscatterEnergy(G4double energy);
        void AddPSEnergy(G4double de);
        //Energy balance (truth): one term per way the energy can go,
        //with EnergyDepCalo + PSEnergy + sum(VecLeakCounter) their sum equals the available energy of the primary event by event
        //(PrimaryParticleEnergy + 2 m_e for e+, + m for mesons/muons; see AvailableEnergy)
        enum BalanceTerm { kBalEdepAir, kBalEscNu, kBalEscMu, kBalEscN,
                           kBalEscGamma, kBalEscEM, kBalEscOther, kBalNuclear,
                           kBalDecay, kBalOther, kBalNTerms };
        void AddBalance(BalanceTerm term, G4double e) { fBalance[term] += e; }

        //Save vectors in ntuple
	//
        std::vector<G4double>& GetVectorSignals() {return VectorSignals;}
        std::vector<G4double>& GetVectorSignalsCher() {return VectorSignalsCher;}
	std::vector<G4double>& GetVecTowerE() {return VecTowerE;}
	std::vector<G4double>& GetVecSPMT() {return VecSPMT;}
	std::vector<G4double>& GetVecCPMT() {return VecCPMT;}
    std::vector<G4double>& GetVecLeakCounter() {return VecLeakCounter;}

        //Fill vector of scintillating fibers with energy deposition
        //
        void AddVectorScin(G4double de, G4int fiber);
        //Fill vector of cherenkov fibers with chernekov photoelectrons
        //
        void AddVectorCher(G4int fiber, G4int n);
        //Fill vector of energy in each tower
	//
	void AddVecTowerE(G4int TowerID, G4double de);
        //Fill vector of signals in scintillating PMTs
	//
    	void AddVecSPMT(G4int PMTID, G4double de);
    	//Fill vector of signals in Cherenkov PMTs
        //
	void AddVecCPMT(G4int PMTID, G4double de);
    //
    //  Fill leakage counter with deposited energy
    void AddVecLeakCounter(G4int LCID, G4double de);

    // Scalar ntuple columns are filled by name, not by number:
    // RunAction registers the id of each column (SetColumnId),
    // EventAction looks it up (ColumnId) when it fills the ntuple.
    // Adding or removing a column never changes the ids of the others.
    static const char* BalanceName(G4int term);
    //Energy a particle can still give to the medium: kinetic energy for
    //nucleons/nuclei and e-, K + m - m_p for hyperons, K + m + m_p for
    //antibaryons and K + 2 m_e for e+ (annihilation), total energy for
    //everything else (photons, mesons, muons, neutrinos)
    static G4double AvailableEnergy(const G4ParticleDefinition* def, G4double ekin);
    void SetColumnId(const std::string& name, G4int id);
    G4int ColumnId(const std::string& name) const;
    //

    private:
        G4bool fSavePrimaryDirection = false;
        G4double  EnergyScin; //Energy in scintillating fibers
        G4double  EnergyCher; //Energy in Cherenkov fibers
        G4int     NofCherDet; //Number of Cherenkov p.e. detected
    	G4int     NofScinDet; //Number of Scintillating p.e. detected
        G4double  EnergyDepCalo;  //Energy deposited in the calorimeter (tubes + air of its structure; no invisible energy)
        //G4double  EscapedEnergy; //Energy deposited in leakage absorber
        G4double  EscapedEnergyl; //Energy deposited in leakage lateral absorber
        G4double  EscapedEnergyd; //Energy deposited in leakage longitudinal absorber
        G4double BackscatterEnergy; //Energy from backscattering particles
	G4double  PSEnergy;

        //Vector of SiPMs filled with scintillating signals
    	//
        std::vector<G4double> VectorSignals;
        //Vector of SiPMs filled with Cherenkov signals
	//
        std::vector<G4double> VectorSignalsCher;
	//Vector of PMTs filled with scintillating signals
    	//
    	std::vector<G4double> VecSPMT;
    	//Vector of PMTs filled with Cherenkov signals
    	//
	std::vector<G4double> VecCPMT;
    	//Vector of energy deposited in towers
	//
    	std::vector<G4double> VecTowerE;
        //
   	    std::vector<G4double> VecLeakCounter;

        std::array<G4double, kBalNTerms> fBalance{};
        std::map<std::string, G4int> fColumnId; //Ids of the scalar ntuple columns, by name
        //

};

//Inline functions definition
//
//inline void DREMTubesEventAction::AddEscapedEnergy(G4double escapedenergy){
//    EscapedEnergy += escapedenergy;
//}
inline void DREMTubesEventAction::AddEscapedEnergyl(G4double escapedenergy){
    EscapedEnergyl += escapedenergy;
}
inline void DREMTubesEventAction::AddEscapedEnergyd(G4double escapedenergy){
    EscapedEnergyd += escapedenergy;
}
inline void DREMTubesEventAction::AddBackscatterEnergy(G4double energy){
    BackscatterEnergy += energy;
}

inline void DREMTubesEventAction::AddVectorScin(G4double de, G4int fiber) {
    VectorSignals.at(fiber) += de;
}

inline void DREMTubesEventAction::AddVectorCher(G4int fiber, G4int n) {
    VectorSignalsCher.at(fiber) = VectorSignalsCher.at(fiber) + n;
}

inline void DREMTubesEventAction::AddVecTowerE(G4int TowerID, G4double de) {
    VecTowerE.at(TowerID) += de;
}

inline void DREMTubesEventAction::AddVecSPMT(G4int PMTID, G4double de) {
    VecSPMT.at(PMTID) += de;
}

inline void DREMTubesEventAction::AddVecCPMT(G4int PMTID, G4double de) {
    VecCPMT.at(PMTID) += de;
}

inline void DREMTubesEventAction::AddVecLeakCounter(G4int LCID, G4double de) {
    VecLeakCounter.at(LCID) += de;
}

inline void DREMTubesEventAction::AddScin(G4double de){
    EnergyScin += de;
}

inline void DREMTubesEventAction::AddCher(G4double de){
    EnergyCher += de;
}

inline void DREMTubesEventAction::Addenergy(G4double de){
    EnergyDepCalo += de;
}

inline void DREMTubesEventAction::AddPSEnergy(G4double de){
    PSEnergy += de;
}
#endif

//**************************************************