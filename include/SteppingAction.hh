#pragma once
/// @file SteppingAction.hh
/// @brief Records ionising energy deposits inside the TPC drift volume.
///
/// For every step that occurs in the "DriftRegion" logical volume the action
/// - reads position, time, energy deposit, track ID and PDG code,
/// - records inputs for EventAction's single event-level ionization allocation, and
/// - appends a TPCHit to the current EventAction.

#include "G4UserSteppingAction.hh"
#include "DriftGeometry.hh"
#include "G4ThreeVector.hh"

#include <string>
#include <fstream>

class EventAction;

class SteppingAction : public G4UserSteppingAction {
public:
    explicit SteppingAction(EventAction* eventAction);
    ~SteppingAction() override = default;

    void UserSteppingAction(const G4Step* step) override;

private:
    std::ofstream fProjection;
    G4ThreeVector fEntryPoint, fEntryAxis;
    std::ofstream fEntry;
    bool fEntryDirection = false;
    int fLastEntry = -1;
    EventAction*   fEventAction;
    std::string    fDriftVolumeName; ///< Logical-volume name to monitor
    DriftGeometry  fDriftGeometry;   ///< active gas surfaces in world cm
};
