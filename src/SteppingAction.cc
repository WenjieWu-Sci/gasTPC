/// @file SteppingAction.cc
/// @brief Records ionising deposits inside the TPC drift volume.

#include "SteppingAction.hh"
#include "ConfigManager.hh"
#include "EventAction.hh"
#include "TPCHit.hh"

#include "G4LogicalVolume.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VProcess.hh"

#include <algorithm>
#include <cmath>
#include <stdexcept>

SteppingAction::SteppingAction(EventAction* eventAction)
    : fEventAction(eventAction),
      fDriftVolumeName("DriftRegion")
{
    // Cathode face z-position (Geant4 internal units) for drift-distance calculation.
    // Cathode centre at –halfTPCLength + cathodeThickness/2.
    const double tpcLen_cm     = ConfigManager::Instance().GetDouble("tpc_length_cm", 20.0);
    const double cathThick_cm  = ConfigManager::Instance().GetDouble("cathode_thickness_cm", 0.1);
    fCathodeZ_mm = (-(tpcLen_cm / 2.0) + cathThick_cm / 2.0) * cm; // cm → Geant4 internal units
}

void SteppingAction::UserSteppingAction(const G4Step* step) {
    // ---- Check volume ----------------------------------------------------
    const G4LogicalVolume* vol =
        step->GetPreStepPoint()
            ->GetTouchableHandle()
            ->GetVolume()
            ->GetLogicalVolume();

    if (vol->GetName() != fDriftVolumeName) return;

    // ---- Energy deposit --------------------------------------------------
    const G4double edep = step->GetTotalEnergyDeposit();
    const G4double niel = step->GetNonIonizingEnergyDeposit();
    if (!std::isfinite(edep) || !std::isfinite(niel) || edep < 0.0 || niel < 0.0 ||
        niel > edep)
        throw std::runtime_error("SteppingAction: require finite 0 <= NIEL <= Edep_total");
    const G4double eion = edep - niel;
    if (!std::isfinite(eion) || eion < 0.0)
        throw std::runtime_error("SteppingAction: invalid Eion=Edep_total-NIEL");
    // No hidden NIEL tolerance: total-positive/pure-NIEL hits remain with Eion=0.
    if (edep <= 0.0) return;

    // ---- Kinematics ------------------------------------------------------
    const G4ThreeVector pos  = step->GetPreStepPoint()->GetPosition();
    const G4double      time = step->GetPreStepPoint()->GetGlobalTime();
    const G4Track*      trk  = step->GetTrack();

    // Drift distance from the cathode face (Geant4 mm → cm)
    const double driftDist_cm =
        std::max(0.0, (pos.z() - fCathodeZ_mm) / cm);

    // ---- Record hit ------------------------------------------------------
    // Eion, not total Edep, is the event-level W-conversion/allocation input.
    TPCHit hit;
    hit.position      = pos;
    hit.energyDeposit = edep;
    hit.nonIonizingEnergyDeposit = niel;
    hit.ionizationEnergyDeposit = eion;
    hit.time          = time;
    hit.trackID       = trk->GetTrackID();
    hit.pdgCode       = trk->GetDefinition()->GetPDGEncoding();
    hit.driftDistance_cm = driftDist_cm;

    // Creator process (photon physics diagnostics; primary track -> 0)
    if (const auto* cp = trk->GetCreatorProcess()) {
        const auto& pn = cp->GetProcessName();
        if (pn == "phot")       hit.creatorProc = 1;
        else if (pn == "compt") hit.creatorProc = 2;
        else if (pn == "Rayl")  hit.creatorProc = 3;
    }

    fEventAction->AddHit(hit);
}
