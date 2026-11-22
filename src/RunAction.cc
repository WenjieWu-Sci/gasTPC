/// @file RunAction.cc
/// @brief Opens/closes output file; fills TTree (ROOT) or CSV (fallback).

#include "RunAction.hh"
#include "ConfigManager.hh"
#include "TPCHit.hh"

#include "G4Run.hh"
#include "G4SystemOfUnits.hh"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>

#ifdef HAS_ROOT
#include "TFile.h"
#include "TTree.h"
#endif

// ---- constructor / destructor --------------------------------------------

RunAction::RunAction() {
    auto& cfg = ConfigManager::Instance();
    fOutputFile = cfg.GetString("output_file", "output");
#ifdef HAS_ROOT
    fRecordSteps = cfg.GetBool("record_steps", false);
#else
    fRecordSteps = cfg.GetBool("record_steps", true);
#endif
    fStepsFile  = fOutputFile + "_steps.csv";
    fEventsFile = fOutputFile + "_events.csv";
    fPrimariesFile = fOutputFile + "_primaries.csv";
}

RunAction::~RunAction() = default;

// ---- BeginOfRunAction ----------------------------------------------------

void RunAction::BeginOfRunAction(const G4Run* run) {
    G4cout << "[RunAction] Starting run #" << run->GetRunID() << G4endl;

#ifdef HAS_ROOT
    const std::string fname = fOutputFile + ".root";
    fRootFile = new TFile(fname.c_str(), "RECREATE");
    if (!fRootFile || fRootFile->IsZombie()) {
        G4cerr << "[RunAction] ERROR: cannot open ROOT file '" << fname << "'\n";
        fRootFile = nullptr;
        return;
    }

    fTree = new TTree("tpc", "Gas TPC Simulation");

    fTree->Branch("eventID",    &fEventID);
    fTree->Branch("nHits",      &fNHits);
    fTree->Branch("primaryCount", &fPrimaryCount);
    fTree->Branch("primaryPDG", &fPrimaryPDG);
    fTree->Branch("primaryKinetic_keV", &fPrimaryKineticKeV);
    fTree->Branch("primaryDirX", &fPrimaryDirX);
    fTree->Branch("primaryDirY", &fPrimaryDirY);
    fTree->Branch("primaryDirZ", &fPrimaryDirZ);
    fTree->Branch("edepTotal_keV", &fEdepTotalKeV);
    fTree->Branch("nielTotal_keV", &fNielTotalKeV);
    fTree->Branch("eionTotal_keV", &fEionTotalKeV);
    fTree->Branch("nPrimaryElectronsTotal", &fPrimaryTotal);
    fTree->Branch("nSurvivingElectronsTotal", &fSurvivingTotal);
    fTree->Branch("posX",       &fPosX);
    fTree->Branch("posY",       &fPosY);
    fTree->Branch("posZ",       &fPosZ);
    fTree->Branch("edep",       &fEdep);
    fTree->Branch("time",       &fTime);
    fTree->Branch("trackID",    &fTrackID);
    fTree->Branch("pdg",        &fPDG);
    fTree->Branch("nElectrons", &fNElectrons);
    fTree->Branch("niel",       &fNiel);
    fTree->Branch("eion",       &fEion);
    fTree->Branch("nPrimaryElectrons", &fNPrimaryElectrons);
    fTree->Branch("drift_cm",   &fDriftCm);

    G4cout << "[RunAction] ROOT output → " << fname << G4endl;

#else
    fTextFile      = fOutputFile + "_summary.csv";
    fTotalElectrons = 0;
    fTotalPrimaryElectrons = 0;
    fTotalEdepKeV = 0.0;
    fTotalNielKeV = 0.0;
    fTotalEionKeV = 0.0;
    fTotalHits      = 0;
    fNEvents        = 0;
    G4cout << "[RunAction] Text summary → " << fTextFile << G4endl;
#endif

    if (fRecordSteps) {
        fSteps.open(fStepsFile);
        if (!fSteps.is_open()) {
            G4cerr << "[RunAction] ERROR: cannot open steps file '"
                   << fStepsFile << "'\n";
            fRecordSteps = false;
        } else {
            fSteps << "eventID,trackID,pdg,x_mm,y_mm,z_mm,edep_keV,n_e,creator,"
                      "niel_keV,eion_keV,n_e_primary,drift_cm\n";
            G4cout << "[RunAction] Step records → " << fStepsFile << G4endl;
        }
    }

    fEvents.open(fEventsFile);
    if (!fEvents.is_open()) {
        G4cerr << "[RunAction] ERROR: cannot open events file '"
               << fEventsFile << "'\n";
    } else {
        fEvents << "eventID,n_hits,edep_total_keV,zmin_mm,zmax_mm,rmax_mm,"
                   "x0_mm,y0_mm,z0_mm,theta_deg,phi_deg,"
                   "niel_total_keV,eion_total_keV,n_e_primary_total,n_e_surviving_total,primary_count\n";
        G4cout << "[RunAction] Event records → " << fEventsFile << G4endl;
    }

    fPrimaries.open(fPrimariesFile);
    if (!fPrimaries.is_open()) {
        G4cerr << "[RunAction] ERROR: cannot open primaries file '"
               << fPrimariesFile << "'\n";
    } else {
        fPrimaries << "eventID,primary_index,pdg,kinetic_keV,x0_mm,y0_mm,z0_mm,dir_x,dir_y,dir_z\n";
        G4cout << "[RunAction] Primary records → " << fPrimariesFile << G4endl;
    }
}

// ---- EndOfRunAction ------------------------------------------------------

void RunAction::EndOfRunAction(const G4Run* run) {
    const int nev = run->GetNumberOfEvent();

    if (fSteps.is_open())  fSteps.close();
    if (fEvents.is_open()) fEvents.close();
    if (fPrimaries.is_open()) fPrimaries.close();

#ifdef HAS_ROOT
    if (fRootFile && fTree) {
        fRootFile->Write();
        fRootFile->Close();
        delete fRootFile;
        fRootFile = nullptr;
        fTree     = nullptr;
    }
    G4cout << "[RunAction] Run finished. Events processed: " << nev << G4endl;

#else
    // Write CSV summary
    std::ofstream csv(fTextFile);
    if (!csv.is_open()) {
        G4cerr << "[RunAction] ERROR: cannot open text summary file '"
               << fTextFile << "'\n";
    } else {
        csv << "# Gas TPC simulation summary\n";
        csv << "# Events," << fNEvents << "\n";
        csv << "# TotalHits," << fTotalHits << "\n";
        csv << "# TotalElectrons," << fTotalElectrons << "\n";
        csv << "# TotalPrimaryElectrons," << fTotalPrimaryElectrons << "\n";
        csv << "# TotalEdep_keV," << fTotalEdepKeV << "\n";
        csv << "# TotalNIEL_keV," << fTotalNielKeV << "\n";
        csv << "# TotalEion_keV," << fTotalEionKeV << "\n";
        if (fNEvents > 0) {
            csv << "# AvgHitsPerEvent,"
                << static_cast<double>(fTotalHits) / fNEvents << "\n";
            csv << "# AvgElectronsPerEvent,"
                << static_cast<double>(fTotalElectrons) / fNEvents << "\n";
        }
    }
    G4cout << "[RunAction] Events: "    << nev
           << " | Total hits: "         << fTotalHits
           << " | Total electrons: "    << fTotalElectrons << G4endl;
#endif
}

// ---- FillEvent -----------------------------------------------------------

void RunAction::FillEvent(int eventID, const std::vector<TPCHit>& hits,
                          const G4ThreeVector& primPos,
                          const G4ThreeVector& primDir,
                          const std::vector<PrimaryInfo>& primaries) {
    double edep = 0.0, niel = 0.0, eion = 0.0;
    long long primary = 0, surviving = 0;
    for (const auto& h : hits) {
        edep += h.energyDeposit / keV;
        niel += h.nonIonizingEnergyDeposit / keV;
        eion += h.ionizationEnergyDeposit / keV;
        primary += h.nPrimaryElectrons;
        surviving += h.nElectrons;
    }

    const bool ionizationValid = primary >= 0;
    if (!ionizationValid) primary = surviving = -1; // unavailable sentinel
    if (fRecordSteps) {
        for (const auto& h : hits) {
            fSteps << eventID                    << ','
                   << h.trackID                  << ','
                   << h.pdgCode                  << ','
                   << h.position.x() / mm        << ','
                   << h.position.y() / mm        << ','
                   << h.position.z() / mm        << ','
                   << h.energyDeposit / keV      << ','
                   << h.nElectrons               << ','
                   << h.creatorProc              << ','
                   << h.nonIonizingEnergyDeposit / keV << ','
                   << h.ionizationEnergyDeposit / keV << ','
                   << h.nPrimaryElectrons        << ','
                   << h.driftDistance_cm         << '\n';
        }
    }

    if (fEvents.is_open()) {
        double zmin = 0.0, zmax = 0.0, rmax = 0.0;
        bool first = true;
        for (const auto& h : hits) {
            const double z = h.position.z() / mm;
            const double r = std::hypot(h.position.x() / mm,
                                        h.position.y() / mm);
            if (first) { zmin = zmax = z; rmax = r; first = false; }
            else {
                zmin = std::min(zmin, z); zmax = std::max(zmax, z);
                rmax = std::max(rmax, r);
            }
        }
        const auto& firstPos = primaries.empty() ? primPos : primaries.front().position;
        const auto& firstDir = primaries.empty() ? primDir : primaries.front().direction;
        const double theta = firstDir.theta() / deg;
        const double phi   = firstDir.phi()   / deg;
        fEvents << eventID                 << ','
                << hits.size()             << ','
                << edep                    << ','
                << (first ? -999.0 : zmin) << ','
                << (first ? -999.0 : zmax) << ','
                << (first ? -999.0 : rmax) << ','
                << firstPos.x() / mm        << ','
                << firstPos.y() / mm        << ','
                << firstPos.z() / mm        << ','
                << theta                   << ','
                << phi                     << ','
                << niel                    << ','
                << eion                    << ','
                << primary                 << ','
                << surviving               << ','
                << primaries.size()        << '\n';
    }

#ifdef HAS_ROOT
    if (!fTree) return;

    fEventID = eventID;
    fNHits   = static_cast<int>(hits.size());
    fPrimaryCount = static_cast<int>(primaries.size());
    fPrimaryPDG.clear(); fPrimaryKineticKeV.clear();
    fPrimaryDirX.clear(); fPrimaryDirY.clear(); fPrimaryDirZ.clear();
    for (const auto& primary : primaries) {
        fPrimaryPDG.push_back(primary.pdgCode);
        fPrimaryKineticKeV.push_back(primary.kineticKeV);
        fPrimaryDirX.push_back(primary.direction.x());
        fPrimaryDirY.push_back(primary.direction.y());
        fPrimaryDirZ.push_back(primary.direction.z());
    }
    fEdepTotalKeV = edep;
    fNielTotalKeV = niel;
    fEionTotalKeV = eion;
    fPrimaryTotal = primary;
    fSurvivingTotal = surviving;

    fPosX.clear(); fPosY.clear(); fPosZ.clear();
    fEdep.clear(); fNiel.clear(); fEion.clear(); fDriftCm.clear(); fTime.clear();
    fTrackID.clear(); fPDG.clear(); fNElectrons.clear();
    fNPrimaryElectrons.clear();

    for (const auto& h : hits) {
        fPosX.push_back(h.position.x() / mm);
        fPosY.push_back(h.position.y() / mm);
        fPosZ.push_back(h.position.z() / mm);
        fEdep.push_back(h.energyDeposit / keV);
        fNiel.push_back(h.nonIonizingEnergyDeposit / keV);
        fEion.push_back(h.ionizationEnergyDeposit / keV);
        fDriftCm.push_back(h.driftDistance_cm);
        fTime.push_back(h.time / ns);
        fTrackID.push_back(h.trackID);
        fPDG.push_back(h.pdgCode);
        fNElectrons.push_back(h.nElectrons);
        fNPrimaryElectrons.push_back(h.nPrimaryElectrons);
    }

    fTree->Fill();

#else
    if (fPrimaries.is_open()) {
        for (std::size_t i = 0; i < primaries.size(); ++i) {
            const auto& p = primaries[i];
            fPrimaries << eventID << ',' << i << ',' << p.pdgCode << ',' << p.kineticKeV << ','
                       << p.position.x() / mm << ',' << p.position.y() / mm << ',' << p.position.z() / mm << ','
                       << p.direction.x() << ',' << p.direction.y() << ',' << p.direction.z() << '\n';
        }
    }
    fNEvents++;
    fTotalHits += static_cast<long long>(hits.size());
    if (ionizationValid) {
        fTotalElectrons += surviving;
        fTotalPrimaryElectrons += primary;
    }
    fTotalEdepKeV += edep;
    fTotalNielKeV += niel;
    fTotalEionKeV += eion;
    (void)eventID;
#endif
}
