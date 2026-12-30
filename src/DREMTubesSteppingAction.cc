//**************************************************
// \file DREMTubesSteppingAction.cc
// \brief: Implementation of 
//         DREMTubesSteppingAction.cc
// \author: Lorenzo Pezzotti (CERN EP-SFT-sim)
//          @lopezzot
// \start date: 7 July 2021
//**************************************************

//Includers from project files
//
#include "DREMTubesSteppingAction.hh"
#include "DREMTubesEventAction.hh"
#include "DREMTubesDetectorConstruction.hh"

//Includers from Geant4
//
#include "G4Material.hh"
#include "G4Step.hh"
#include "G4RunManager.hh"
#include "G4OpBoundaryProcess.hh"
#include "G4OpticalPhoton.hh"
#include "G4VProcess.hh"
#include "G4NavigationHistory.hh"

//Define constructor
//
DREMTubesSteppingAction::DREMTubesSteppingAction( DREMTubesEventAction* eventAction,
						  const DREMTubesDetectorConstruction* detConstruction,
                                                  const G4bool FullOptic)
    : G4UserSteppingAction(),
    fEventAction(eventAction),
    fDetConstruction(detConstruction),
    fFullOptic(FullOptic) {
		
        fSignalHelper = DREMTubesSignalHelper::Instance(); 
		
}

//Define de-constructor
//
DREMTubesSteppingAction::~DREMTubesSteppingAction() {}

//Define UserSteppingAction() method
//
void DREMTubesSteppingAction::UserSteppingAction( const G4Step* step ) {
    
    //Track status set by Geant4 for this step, before AuxSteppingAction
    //kills the tracks entering the truth absorbers: it tells a track that
    //leaves (still alive) from one a process already ended (decay, capture...)
    //
    const G4TrackStatus statusBefore = step->GetTrack()->GetTrackStatus();

    //Save auxiliary information
    //
    AuxSteppingAction( step );

    //Energy balance bookkeeping
    //
    EnergyBalance( step, statusBefore );

    //Save fast signal information
    //
    if( fFullOptic == false ){
        FastSteppingAction( step );
    }

    //Save slow signal information
    //
    else {
        G4cout<<"ERROR: FULL OPTICS NOT SUPPORTED IN THIS VERSION"<<G4endl;
	abort();
        //SlowSteppingAction( step );
    } 

}

//Define EnergyBalance() method
//For every step: available energy before = after + deposited + given to
//secondaries + mismatch. The mismatch is assigned to the process that
//limited the step (hadronic -> nuclear binding, decay, ...). A track that
//leaves (truth absorbers, backscatter disc, world boundary) or is killed
//takes its available energy into an escape/killed term. Summed over the
//event the terms give exactly the available energy of the primary.
//Optical photons are ignored (their energy is not taken from the parent).
//
void DREMTubesSteppingAction::EnergyBalance( const G4Step* step, G4TrackStatus statusBefore ) {

    const G4Track* track = step->GetTrack();
    const G4ParticleDefinition* def = track->GetParticleDefinition();
    //Optical photons are ignored (Geant4 does not take their energy from the parent)
    if ( def == G4OpticalPhoton::Definition() ) return;

    const G4StepPoint* pre = step->GetPreStepPoint();
    const G4StepPoint* post = step->GetPostStepPoint();
    const G4VPhysicalVolume* volume = pre->GetTouchableHandle()->GetVolume();
    const G4double edep = step->GetTotalEnergyDeposit();

    //deposits not already in EnergyDepCalo, PSEnergy or VecLeakCounter:
    //world air, truth absorbers, backscatter disc (same volumes excluded in AuxSteppingAction)
    const G4bool inAir = volume == fDetConstruction->GetWorldPV() ||
                         volume == fDetConstruction->GetLeakCntlPV() ||
                         volume == fDetConstruction->GetLeakCntdPV() ||
                         volume == fDetConstruction->GetBackscatterPV();

    if ( inAir ) fEventAction->AddBalance( DREMTubesEventAction::kBalEdepAir, edep );

    G4double eSec = 0.;
    if ( const auto* secondaries = step->GetSecondaryInCurrentStep() ) {
        for ( const G4Track* sec : *secondaries ) {
            if ( sec->GetParticleDefinition() == G4OpticalPhoton::Definition() ) continue;
            eSec += DREMTubesEventAction::AvailableEnergy( sec->GetParticleDefinition(), sec->GetKineticEnergy() );
        }
    }

    //Is the track still alive after the physics of this step (status before
    //AuxSteppingAction)? fSuspend: the track pauses while its optical photons
    //are tracked first, then goes on from the post-step point
    const G4bool alive = statusBefore == fAlive ||
                         statusBefore == fStopButAlive ||
                         statusBefore == fSuspend;

    //Does the track leave here? World boundary (Geant4 has already set
    //fStopAndKill), or alive and killed by AuxSteppingAction in the truth
    //absorbers or in the backscatter disc going back. A track that a process
    //ended in this step (e.g. a decay in flight in an absorber) does not
    //leave: its energy went to the secondaries and the mismatch below.
    const G4bool leaves =
        post->GetStepStatus() == fWorldBoundary ||
        ( alive &&
          ( volume == fDetConstruction->GetLeakCntlPV() ||
            volume == fDetConstruction->GetLeakCntdPV() ||
            ( volume == fDetConstruction->GetBackscatterPV() &&
              pre->GetStepStatus() == fGeomBoundary &&
              pre->GetTouchableHandle()->GetHistory()->GetTopTransform()
                  .TransformAxis( pre->GetMomentumDirection() ).z() < 0. ) ) );

    const G4double ePre = DREMTubesEventAction::AvailableEnergy( def, pre->GetKineticEnergy() );
    //after the step the track carries its available energy if it goes on
    //(or leaves), nothing if a process ended it (decay, capture, annihilation,
    //cuts): in that case the whole remainder goes to the mismatch below
    const G4double ePost = ( alive || leaves ) ?
        DREMTubesEventAction::AvailableEnergy( def, post->GetKineticEnergy() ) : 0.;

    if ( leaves ) {
        const G4int pdg = std::abs( def->GetPDGEncoding() );
        DREMTubesEventAction::BalanceTerm term = DREMTubesEventAction::kBalEscOther;
        if ( pdg == 12 || pdg == 14 || pdg == 16 ) term = DREMTubesEventAction::kBalEscNu;
        else if ( pdg == 13 ) term = DREMTubesEventAction::kBalEscMu;
        else if ( pdg == 2112 ) term = DREMTubesEventAction::kBalEscN;
        else if ( pdg == 22 ) term = DREMTubesEventAction::kBalEscGamma;
        else if ( pdg == 11 ) term = DREMTubesEventAction::kBalEscEM;
        fEventAction->AddBalance( term, ePost );
    }

    const G4double mismatch = ePre - ePost - edep - eSec;
    const G4VProcess* proc = post->GetProcessDefinedStep();
    const G4ProcessType type = proc ? proc->GetProcessType() : fNotDefined;
    if ( type == fHadronic ) fEventAction->AddBalance( DREMTubesEventAction::kBalNuclear, mismatch );
    else if ( type == fDecay ) fEventAction->AddBalance( DREMTubesEventAction::kBalDecay, mismatch );
    else fEventAction->AddBalance( DREMTubesEventAction::kBalOther, mismatch );
}

//Define AuxSteppingAction() method
//
void DREMTubesSteppingAction::AuxSteppingAction( const G4Step* step ) {

    // Get step info
    //
    G4VPhysicalVolume* volume 
        = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume();
    G4double edep = step->GetTotalEnergyDeposit();

    //--------------------------------------------------
    //Store auxiliary information from event steps
    //--------------------------------------------------

    //if ( volume == fDetConstruction->GetLeakCntPV() ){
        //Take care operator== works with pointers only
	//if there is a single placement of the volume
	//use names or cpNo if not the case
	//
    //    fEventAction->AddEscapedEnergy(step->GetTrack()->GetKineticEnergy());
    //    step->GetTrack()->SetTrackStatus(fStopAndKill);
    //} 
    if ( volume->GetName() == "leakageabsorberl"){
        fEventAction->AddEscapedEnergyl(step->GetTrack()->GetKineticEnergy());
        step->GetTrack()->SetTrackStatus(fStopAndKill);
    } 
    if ( volume->GetName() == "leakageabsorberd" ){
        fEventAction->AddEscapedEnergyd(step->GetTrack()->GetKineticEnergy());
        step->GetTrack()->SetTrackStatus(fStopAndKill);
    }

    // Backscattering particles
    const auto* preStep = step->GetPreStepPoint();

    if (volume == fDetConstruction->GetBackscatterPV() &&
        preStep->GetStepStatus() == fGeomBoundary) {

        G4ThreeVector globalDir = preStep->GetMomentumDirection();

        G4AffineTransform transform =
            preStep->GetTouchableHandle()
                ->GetHistory()->GetTopTransform();

        G4ThreeVector localDir =
            transform.TransformAxis(globalDir);

        if (localDir.z() < 0.) {

            // Particle moving backwards: backscattering
            fEventAction->AddBackscatterEnergy(
                preStep->GetKineticEnergy()
            );

            step->GetTrack()->SetTrackStatus(fStopAndKill);
        }
    }

    if ( volume->GetName() == "Clad_S_fiber" ||
         volume->GetName() == "Core_S_fiber" ||
	 volume->GetName() == "Abs_Scin_fiber"  ||
	 volume->GetName() == "Clad_C_fiber" ||
	 volume->GetName() == "Core_C_fiber" ||
         volume->GetName() == "Abs_Cher_fiber"  ) {
        fEventAction->AddVecTowerE(fDetConstruction->GetTowerID(step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber(3)),
				  edep );
    }
    	
    if ( volume->GetName() == "Preshower_scin" || volume->GetName() == "Preshower_pb" ){
        fEventAction->AddPSEnergy( edep );
    }
    
    if(volume->GetName() == "leakbox"){
        G4int LCID = step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber(0);
        fEventAction->AddVecLeakCounter(LCID, edep); 

    }

    if ( volume != fDetConstruction->GetWorldPV() &&
         //volume != fDetConstruction->GetLeakCntPV() &&
         volume != fDetConstruction->GetLeakCntlPV() &&
         volume != fDetConstruction->GetLeakCntdPV() &&
         volume->GetName() != "Preshower_scin" &&
         volume->GetName() != "Preshower_pb" &&
         volume->GetName() != "leakbox" &&
         volume != fDetConstruction->GetBackscatterPV() ) { fEventAction->Addenergy(edep); }
}
/*
//Define SlowSteppingAction() method
//
void DREMTubesSteppingAction::SlowSteppingAction( const G4Step* step ){
    
    //Random seed and random number generator
    //
    unsigned seed = std::chrono::system_clock::now().time_since_epoch().count();
    std::default_random_engine generator(seed);
    
    std::poisson_distribution<int> scin_distribution(0.008); 
    std::poisson_distribution<int> cher_distribution(0.25);
    
    G4double energydeposited = step->GetTotalEnergyDeposit();
    G4VPhysicalVolume* PreStepVolume 
        = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume();

    std::string Fiber;
    std::string S_fiber = "S_fiber";
    std::string C_fiber = "C_fiber";
    Fiber = PreStepVolume->GetName(); //name of current step fiber

    if ( strstr( Fiber.c_str(), S_fiber.c_str() ) ) { //scintillating fiber
        fEventAction->AddScin(energydeposited); 
    }

    if ( strstr( Fiber.c_str(), C_fiber.c_str() ) ) { //Cherenkov fiber
        fEventAction->AddCher(energydeposited);
    }

    G4String particlename = step->GetTrack()->GetDefinition()->GetParticleName();

    G4OpBoundaryProcessStatus theStatus = Undefined;

    G4ProcessManager* OpManager =
        G4OpticalPhoton::OpticalPhoton()->GetProcessManager();

    if (OpManager) {
        G4int MAXofPostStepLoops =
              OpManager->GetPostStepProcessVector()->entries();
        G4ProcessVector* fPostStepDoItVector =
              OpManager->GetPostStepProcessVector(typeDoIt);

        for ( G4int i=0; i<MAXofPostStepLoops; i++) {
            G4VProcess* fCurrentProcess = (*fPostStepDoItVector)[i];
            fOpProcess = dynamic_cast<G4OpBoundaryProcess*>(fCurrentProcess);
            if (fOpProcess) { theStatus = fOpProcess->GetStatus(); break;}
        }
    }

    if( particlename == "opticalphoton" ) { //optical photons
        switch ( theStatus ){

            case TotalInternalReflection:
                if(strstr(Fiber.c_str(),S_fiber.c_str())){ //scintillating fibre
                    if (scin_distribution(generator)==0 && step->GetTrack()->GetCurrentStepNumber() == 1){
                        step->GetTrack()->SetTrackStatus(fStopAndKill);
                    }
                }
                else if( strstr( Fiber.c_str(), C_fiber.c_str() ) ) { //Cherenkov fibre
                    if (cher_distribution(generator)==0 && step->GetTrack()->GetCurrentStepNumber() == 1){
                        step->GetTrack()->SetTrackStatus(fStopAndKill);
                    }
                }

            case Detection:

                if (step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetName() == "C_SiPM"){
                    fEventAction->AddCherenkov(1); 
                    fEventAction->AddVectorCherPE(step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber(), 1);
                }
                if (step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetName() == "S_SiPM"){
                    fEventAction->AddVectorScinEnergy(1, step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber());
                }
                   
                //Print info on Detection position and volumes
                //
                //G4cout<<"Detection "<<step->GetPreStepPoint()->GetMaterial()->GetName()<<
                //    " "<<step->GetPostStepPoint()->GetMaterial()->GetName()<<
                //    " "<<step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetName()<<
                //    " "<<step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber()<<G4endl;
            break;
           
            default: 
            break;

        } //end of switch cases

    }//end of optical photon loop

}
*/
//Define FastSteppingAction() method
//
void DREMTubesSteppingAction::FastSteppingAction( const G4Step* step ) { 
		
    // Get step info
    //
    G4VPhysicalVolume* volume 
        = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume();
    G4double edep = step->GetTotalEnergyDeposit();
    G4double steplength = step->GetStepLength();
    
    //--------------------------------------------------
    //Store information from Scintillation and Cherenkov
    //signals
    //--------------------------------------------------
   
    std::string Fiber;
    std::string S_fiber = "S_fiber";
    std::string C_fiber = "C_fiber";
    Fiber = volume->GetName(); 
    G4int TowerID;
    G4int SiPMID = 900;
    G4int SiPMTower;
    //G4int signalhit = 0;

    if ( strstr( Fiber.c_str(), S_fiber.c_str() ) ) //scintillating fiber/tube
    { 

            if ( step->GetTrack()->GetParticleDefinition() == G4OpticalPhoton::Definition() ) {
                step->GetTrack()->SetTrackStatus( fStopAndKill ); 
            }

        if ( step->GetTrack()->GetDefinition()->GetPDGCharge() == 0 || step->GetStepLength() == 0. ) { return; } //not ionizing particle
        
        // Get distance to SiPM 
        G4double distance_to_sipm = fSignalHelper->GetDistanceToSiPM(step);
        
        TowerID = fDetConstruction->GetTowerID(step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber(3));
        SiPMTower=fDetConstruction->GetSiPMTower(TowerID);
        fEventAction->AddScin(edep);

        // two smearing functions, to separate SiPM responses to PMT ones
        // smear signal
        G4int signalhit_pmt = fSignalHelper->SmearSSignalPMT( fSignalHelper->ApplyBirks( edep, steplength ) );

        // attenuate signal 
        signalhit_pmt = fSignalHelper->AttenuateSSignal(signalhit_pmt, distance_to_sipm);

        // add signal to tower
        if(SiPMTower == -1){
        fEventAction->AddVecSPMT( TowerID, signalhit_pmt ); }

        // add signal to SiPM
        if(SiPMTower > -1){ 
            // smear signal
            G4int signalhit_sipm = fSignalHelper->SmearSSignalSiPM( fSignalHelper->ApplyBirks( edep, steplength ) );
            // attenuate it
            signalhit_sipm = fSignalHelper->AttenuateSSignal(signalhit_sipm, distance_to_sipm);
            SiPMID = fDetConstruction->GetSiPMID(step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber(1));
            fEventAction->AddVectorScin( signalhit_sipm, SiPMTower*NoFibersTower+SiPMID ); 
            }
        }

    if ( strstr( Fiber.c_str(), C_fiber.c_str() ) ) //Cherenkov fiber/tube
    { 

        fEventAction->AddCher(edep);

        if ( step->GetTrack()->GetParticleDefinition() == G4OpticalPhoton::Definition() )
        {
                        
            G4OpBoundaryProcessStatus theStatus = Undefined;

            G4ProcessManager* OpManager = G4OpticalPhoton::OpticalPhoton()->GetProcessManager();

            if (OpManager) {
                G4int MAXofPostStepLoops = OpManager->GetPostStepProcessVector()->entries();
                G4ProcessVector* fPostStepDoItVector = OpManager->GetPostStepProcessVector(typeDoIt);

                for ( G4int i=0; i<MAXofPostStepLoops; i++) {
                    G4VProcess* fCurrentProcess = (*fPostStepDoItVector)[i];
                    fOpProcess = dynamic_cast<G4OpBoundaryProcess*>(fCurrentProcess);
                    if (fOpProcess) { theStatus = fOpProcess->GetStatus(); break; }
                }
            }

            switch ( theStatus ){
                                    
                case TotalInternalReflection: {

                // smear signal from opt photon    
                G4int c_signal_pmt = fSignalHelper->SmearCSignalPMT( );	

                // get distance to SiPM
                G4double distance_to_sipm = fSignalHelper->GetDistanceToSiPM(step);

                // attenuate signal
                c_signal_pmt = fSignalHelper->AttenuateCSignal(c_signal_pmt, distance_to_sipm);

                TowerID = fDetConstruction->GetTowerID(step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber(3));		
                SiPMTower=fDetConstruction->GetSiPMTower(TowerID);
                if (SiPMTower == -1){
                fEventAction->AddVecCPMT( TowerID, c_signal_pmt );}

                if(SiPMTower > -1){ 
                    // smear signal for SiPMs
                    G4int c_signal_sipm = fSignalHelper->SmearCSignalSiPM();
                    // attenate signal
                    c_signal_sipm = fSignalHelper->AttenuateCSignal(c_signal_sipm, distance_to_sipm);
                    
                    SiPMID = fDetConstruction->GetSiPMID(step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber(1));
                    fEventAction->AddVectorCher(SiPMTower*NoFibersTower+SiPMID, c_signal_sipm);
                }
                step->GetTrack()->SetTrackStatus( fStopAndKill );
            }
            default:
                step->GetTrack()->SetTrackStatus( fStopAndKill );
            } //end of swich cases

        } //end of optical photon

    } //end of Cherenkov fiber
    
}

//**************************************************
