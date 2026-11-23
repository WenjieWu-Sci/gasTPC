/// @file EventAction.cc
/// @brief Clears hit buffer at event start; forwards hits to RunAction at end.

#include "EventAction.hh"
#include "RunAction.hh"
#include "ConfigManager.hh"
#include "TPCHit.hh"

#include "G4Event.hh"
#include "G4SystemOfUnits.hh"

#include <iomanip>
#include <limits>
#include <stdexcept>

// Thread-local G4Allocator for TPCHit (declared extern in TPCHit.hh)
G4ThreadLocal G4Allocator<TPCHit>* TPCHitAllocator = nullptr;

// ---- TPCHit::Print (defined here to avoid a separate TPCHit.cc) ----------

void TPCHit::Print() {
    G4cout << "TPCHit | pos=("
           << position.x() / mm << ", "
           << position.y() / mm << ", "
           << position.z() / mm
           << ") mm | Edep=" << energyDeposit / keV << " keV"
           << " | NIEL=" << nonIonizingEnergyDeposit / keV << " keV"
           << " | Eion=" << ionizationEnergyDeposit / keV << " keV"
           << " | t=" << time / ns << " ns"
           << " | nPrimary=" << nPrimaryElectrons
           << " | nElectrons=" << nElectrons
           << " | PDG=" << pdgCode
           << G4endl;
}

// ---- EventAction ---------------------------------------------------------

EventAction::EventAction(RunAction* runAction, const IonizationModel& ionizationModel)
    : fRunAction(runAction), fIonizationModel(ionizationModel)
{
    auto& cfg = ConfigManager::Instance();
    if (cfg.GetBool("record_alpha_length", false)) {
        fAlphaLengthFile.open(cfg.GetString("output_file", "output") + "_alpha_length.csv");
        if (!fAlphaLengthFile) throw std::runtime_error("Cannot open alpha length file");
        fAlphaLengthFile << "eventID,active_mm,total_mm\n" << std::setprecision(17);
    }
}

void EventAction::AddAlphaStep(double length_mm, bool active) {
    fTotalLength_mm += length_mm;
    if (active) fActiveLength_mm += length_mm;
}

void EventAction::BeginOfEventAction(const G4Event* /*event*/) {
    fHits.clear();
    fActiveLength_mm = fTotalLength_mm = 0.0;
}

void EventAction::EndOfEventAction(const G4Event* event) {
    const int evtID = event->GetEventID();
    if (RecordsAlphaLength())
        fAlphaLengthFile << evtID << ',' << fActiveLength_mm << ',' << fTotalLength_mm << '\n';

    const bool useTotal = ConfigManager::Instance().GetBool("ionization_from_total_edep", false);
    std::vector<double> eion_eV;
    std::vector<double> drift_cm;
    eion_eV.reserve(fHits.size());
    drift_cm.reserve(fHits.size());
    for (const auto& hit : fHits) {
        eion_eV.push_back((useTotal ? hit.energyDeposit : hit.ionizationEnergyDeposit) / eV);
        drift_cm.push_back(hit.driftDistance_cm);
    }
    EventIonization ionization;
    bool ionizationValid = true;
    try {
        ionization = fIonizationModel.ComputeEventElectrons(eion_eV, drift_cm);
    } catch (const IonizationDomainError&) {
        if (!ConfigManager::Instance().GetBool("retain_out_of_domain_deposits", false)) throw;
        ionizationValid = false;
        G4cerr << "[EventAction] ionization_out_of_domain event=" << evtID << G4endl;
    }
    for (std::size_t i = 0; i < fHits.size(); ++i) {
        if (!ionizationValid) {
            fHits[i].nPrimaryElectrons = -1;
            fHits[i].nElectrons = -1;
            continue;
        }
        if (ionization.primary[i] > static_cast<long long>(std::numeric_limits<int>::max()) ||
            ionization.surviving[i] > static_cast<long long>(std::numeric_limits<int>::max()))
            throw std::runtime_error("EventAction: hit electron count exceeds TPCHit int");
        if (ionization.primary[i] < ionization.surviving[i])
            throw std::runtime_error("EventAction: primary must be >= surviving");
        fHits[i].nPrimaryElectrons = static_cast<int>(ionization.primary[i]);
        fHits[i].nElectrons = static_cast<int>(ionization.surviving[i]);
    }

    // Primary vertex/direction for the events-level record.
    G4ThreeVector pos(0.0, 0.0, 0.0), dir(0.0, 0.0, 1.0);
    if (const auto* vtx = event->GetPrimaryVertex(0)) {
        pos = vtx->GetPosition();
        if (const auto* prim = vtx->GetPrimary())
            dir = prim->GetMomentumDirection();
    }

    std::vector<PrimaryInfo> primaries;
    for (int i = 0; i < event->GetNumberOfPrimaryVertex(); ++i) {
        const auto* vertex = event->GetPrimaryVertex(i);
        if (!vertex) continue;
        for (int j = 0; j < vertex->GetNumberOfParticle(); ++j) {
            const auto* particle = vertex->GetPrimary(j);
            if (!particle) continue;
            PrimaryInfo info;
            info.pdgCode = particle->GetPDGcode();
            info.kineticKeV = particle->GetKineticEnergy() / keV;
            info.position = vertex->GetPosition();
            info.direction = particle->GetMomentumDirection();
            primaries.push_back(info);
        }
    }

    // Always forward, even with zero hits: the events file needs the full
    // denominator for acceptance fractions.
    fRunAction->FillEvent(evtID, fHits, pos, dir, primaries);
}

void EventAction::AddHit(const TPCHit& hit) {
    fHits.push_back(hit);
}
