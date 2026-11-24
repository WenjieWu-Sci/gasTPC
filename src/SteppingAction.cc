/// @file SteppingAction.cc
/// @brief Records ionising deposits inside the TPC drift volume.

#include "SteppingAction.hh"
#include "G4RunManager.hh"
#include "G4GeometryTolerance.hh"
#include "G4Event.hh"
#include <iomanip>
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
      fDriftVolumeName("DriftRegion"),
      fDriftGeometry(DriftGeometryFromConfig(ConfigManager::Instance()))
{
    auto& cfg=ConfigManager::Instance();
    if (cfg.GetString("source_mode","fixed")=="cathode_bore_alpha") {
        fEntry.open(cfg.GetString("output_file","output")+"_entry.csv");
        if (!fEntry) throw std::runtime_error("Cannot open primary entry file");
        if (cfg.GetBool("record_alpha_projection",false)) {
            fProjection.open(cfg.GetString("output_file","output")+"_projection.csv");
            if (!fProjection) throw std::runtime_error("Cannot open projection file");
            fProjection << "eventID,primary,s0_mm,s1_mm,step_mm,edep_keV,stop,exit\n"
                        << std::setprecision(12);
        }
        fEntryDirection = cfg.GetBool("record_entry_direction", false);
        fEntry << "eventID,entry_keV,x_mm,y_mm,z_mm";
        if (fEntryDirection) fEntry << ",dir_x,dir_y,dir_z";
        fEntry << '\n' << std::setprecision(fEntryDirection ? 17 : 12);
    }
}

void SteppingAction::UserSteppingAction(const G4Step* step) {
    // ---- Check volume ----------------------------------------------------
    const G4LogicalVolume* vol =
        step->GetPreStepPoint()
            ->GetTouchableHandle()
            ->GetVolume()
            ->GetLogicalVolume();

    const bool active = vol->GetName() == fDriftVolumeName;
    if (fEventAction->RecordsAlphaLength() && step->GetTrack()->GetTrackID() == 1 &&
        step->GetTrack()->GetDefinition()->GetPDGEncoding() == 1000020040)
        fEventAction->AddAlphaStep(step->GetStepLength() / mm, active);
    if (!active) return;
    if (fEntry.is_open() && step->GetTrack()->GetTrackID()==1) {
        int id=G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID();
        if (id!=fLastEntry) {
            const auto* pre=step->GetPreStepPoint();
            const auto pt=pre->GetPosition()/mm;
            fEntry << id << ',' << pre->GetKineticEnergy()/keV << ',' << pt.x()
                   << ',' << pt.y() << ',' << pt.z();
            if (fEntryDirection) {
                const auto dir = pre->GetMomentumDirection();
                fEntry << ',' << dir.x() << ',' << dir.y() << ',' << dir.z();
            }
            fEntry << '\n';
            fLastEntry=id;
            fEntryPoint=pre->GetPosition();
            fEntryAxis=pre->GetMomentumDirection();
        }
    }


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
    if (fProjection.is_open()) {
        const auto id=G4RunManager::GetRunManager()->GetCurrentEvent()->GetEventID();
        const bool primary=step->GetTrack()->GetTrackID()==1;
        if (id==fLastEntry && (primary || edep>0)) {
            const auto post=step->GetPostStepPoint();
            fProjection << id << ',' << primary << ','
                        << (step->GetPreStepPoint()->GetPosition()-fEntryPoint).dot(fEntryAxis)/mm << ','
                        << (post->GetPosition()-fEntryPoint).dot(fEntryAxis)/mm << ','
                        << step->GetStepLength()/mm << ',' << edep/keV << ','
                        << (primary && post->GetKineticEnergy()==0.) << ','
                        << (primary && post->GetStepStatus()==fGeomBoundary) << '\n';
        }
    }
    if (edep <= 0.0) return;

    // ---- Kinematics ------------------------------------------------------
    const G4ThreeVector pos  = step->GetPreStepPoint()->GetPosition();
    const G4double      time = step->GetPreStepPoint()->GetGlobalTime();
    const G4Track*      trk  = step->GetTrack();

    // +Z drift to the anode gas-side active surface; strict active-volume bounds.
    // The navigator can assign an active-volume point within one surface tolerance
    // of the gas face. Preserve the recorded position and snap only its drift.
    const double z = pos.z()/cm;
    const double bounded = std::clamp(z, fDriftGeometry.cathodeZ_cm, fDriftGeometry.anodeZ_cm);
    const double tolerance = G4GeometryTolerance::GetInstance()->GetSurfaceTolerance()/cm;
    const double driftDist_cm = DriftDistanceToAnode(
        std::abs(z-bounded)<=tolerance ? bounded : z, fDriftGeometry);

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
