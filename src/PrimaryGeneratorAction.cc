/// @file PrimaryGeneratorAction.cc
/// @brief Reads particle, energy, position and direction from ConfigManager.
///
/// source_mode:
///   "fixed" – single direction from config (stock behaviour)
///   "cone"  – uniform sampling in theta in [cone_theta_min_deg, cone_theta_max_deg]
///             and phi in [cone_phi_min_deg, cone_phi_max_deg] (degrees, theta from +Z)
///   "slit"  – uniform points on a horizontal source disk; isotropic downward
///             directions rejected unless they thread the tilted cylindrical
///             slit hole (geometric transmission, no slit material simulated)
///   "cathode_hemisphere" – cathode-centre source, cos(theta_z) and phi uniform
///   "bb0nu" – reference double-beta joint kinematics and inward conditioning

#include "PrimaryGeneratorAction.hh"
#include "ConfigManager.hh"
#include "AlphaBoreGeometry.hh"
#include "SourceDistributions.hh"

#include <stdexcept>
#include <algorithm>

#include "G4Event.hh"
#include "G4RandomDirection.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"

#include <cmath>
#include <sstream>
#include <string>

namespace {

G4ThreeVector ParseVec3(const std::string& s, const G4ThreeVector& def) {
    std::stringstream ss(s);
    double x, y, z;
    char c1, c2;
    if (ss >> x >> c1 >> y >> c2 >> z) return {x, y, z};
    return def;
}

} // namespace

PrimaryGeneratorAction::PrimaryGeneratorAction()
    : fParticleGun(std::make_unique<G4ParticleGun>(1))
{
    auto& cfg = ConfigManager::Instance();

    // Particle type
    const std::string pName = cfg.GetString("particle", "gamma");
    auto* table = G4ParticleTable::GetParticleTable();
    auto* particleDef = table->FindParticle(pName);
    if (!particleDef) {
        G4cerr << "[PrimaryGeneratorAction] Particle '" << pName
               << "' not found – defaulting to gamma.\n";
        particleDef = table->FindParticle("gamma");
    }
    fParticleGun->SetParticleDefinition(particleDef);

    // Kinetic energy (read in keV from config)
    const double energy_keV = cfg.GetDouble("energy_keV", 662.0); // Cs-137 default
    fParticleGun->SetParticleEnergy(energy_keV * keV);

    // Start position – default to centre of TPC
    const double px = cfg.GetDouble("gun_pos_x_cm", 0.0) * cm;
    const double py = cfg.GetDouble("gun_pos_y_cm", 0.0) * cm;
    const double pz = cfg.GetDouble("gun_pos_z_cm", 0.0) * cm;
    fPosition = G4ThreeVector(px, py, pz);
    fParticleGun->SetParticlePosition(fPosition);

    fSourceMode = cfg.GetString("source_mode", "fixed");

    if (fSourceMode == "bb0nu" || fSourceMode == "bb0nu_volume") {
        fDriftGeometry = DriftGeometryFromConfig(cfg);
        if (fSourceMode == "bb0nu") {
            fSourceEpsilonMm = RequiredCathodeEpsilonMm(cfg);
            const auto source = CathodeSourcePositionCm(fDriftGeometry, fSourceEpsilonMm);
            fPosition = G4ThreeVector(source.x * cm, source.y * cm, source.z * cm);
            fParticleGun->SetParticlePosition(fPosition);
        } else if (cfg.GetString("geometry_mode", "builtin") != "builtin") {
            throw std::runtime_error("bb0nu_volume requires a built-in cylinder");
        }
        if (!cfg.HasKey("bb_isotope"))
            throw std::runtime_error("bb0nu: bb_isotope is required (Xe136 or Se82)");
        fBbIsotope = cfg.GetString("bb_isotope");
        fDoubleBeta = std::make_unique<DoubleBetaGenerator>(fBbIsotope);
        fParticleGun->SetParticleDefinition(table->FindParticle("e-"));
        fParticleGun->SetParticleEnergy(0.0 * keV);
        const auto file = cfg.GetString("bb_candidate_file",
                                        cfg.GetString("output_file", "output") + "_bb_candidates.csv");
        fBbCandidates.open(file);
        if (!fBbCandidates.is_open())
            throw std::runtime_error("bb0nu: cannot open candidate output '" + file + "'");
        fBbCandidates << "candidate_id,accepted,event_id,isotope,Q_keV,T1_keV,T2_keV,u,"
                         "d1_x,d1_y,d1_z,d2_x,d2_y,d2_z\n";
    } else if (fSourceMode == "mono_volume") {
        if (cfg.GetString("geometry_mode", "builtin") != "builtin")
            throw std::runtime_error("mono_volume requires a built-in cylinder");
        fDriftGeometry = DriftGeometryFromConfig(cfg);
    } else if (fSourceMode == "cathode_hemisphere") {
        fDriftGeometry = DriftGeometryFromConfig(cfg);
        fSourceEpsilonMm = RequiredCathodeEpsilonMm(cfg);
        const auto source = CathodeSourcePositionCm(fDriftGeometry, fSourceEpsilonMm);
        fPosition = G4ThreeVector(source.x * cm, source.y * cm, source.z * cm);
        fParticleGun->SetParticlePosition(fPosition);
    } else if (fSourceMode == "cone") {
        fThetaMin = cfg.GetDouble("cone_theta_min_deg", 90.0) * deg;
        fThetaMax = cfg.GetDouble("cone_theta_max_deg", 90.0) * deg;
        fPhiMin   = cfg.GetDouble("cone_phi_min_deg", -10.23) * deg;
        fPhiMax   = cfg.GetDouble("cone_phi_max_deg",  10.23) * deg;
        // false: theta uniform in [min,max];  true: cos(theta) uniform
        // (uniform over solid angle) — sensitivity check for the report's
        // unspecified convention.
        fThetaCosine = cfg.GetBool("cone_theta_cosine", false);
    } else if (fSourceMode == "cathode_bore_alpha") {
        const auto replay = cfg.GetString("alpha_exit_file", "");
        if (!replay.empty()) {
            fAlphaExit.open(replay);
            std::string header;
            if (!std::getline(fAlphaExit, header) ||
                header != "eventID,entry_keV,x_mm,y_mm,z_mm,dir_x,dir_y,dir_z")
                throw std::runtime_error("Invalid alpha exit phase-space header");
        }
        fAlphaBore=std::make_unique<AlphaBoreGeometry>(cfg);
        fPosition=fAlphaBore->source;
        fDiskRadius=fAlphaBore->diskRadius;
    } else if (fSourceMode == "slit") {
        // Fixed emission point is replaced by disk sampling; keep fPosition as
        // the disk centre (use gun_pos_*_cm as before).
        fDiskRadius = 0.5 * cfg.GetDouble("source_disk_diameter_mm", 10.0) * mm;
        fSlitCenter = ParseVec3(cfg.GetString("slit_center_mm", "0,0,119.0"),
                                G4ThreeVector(0, 0, 119.0)) * mm;
        fSlitRadius = 0.5 * cfg.GetDouble("slit_hole_diameter_mm", 0.5) * mm;
        const double tilt     = cfg.GetDouble("slit_tilt_deg", 30.0) * deg;
        const double azim     = cfg.GetDouble("slit_tilt_azimuth_deg", 0.0) * deg;
        const double thick    = cfg.GetDouble("slit_thickness_mm", 1.0) * mm;
        // Hole axis, pointing downward into the TPC.
        fSlitAxis = G4ThreeVector(std::cos(tilt) * std::cos(azim),
                                  std::cos(tilt) * std::sin(azim),
                                  -std::sin(tilt)).unit();
        // Hole length through the tilted plate: plate thickness / sin(tilt).
        fSlitBottom = fSlitCenter + fSlitAxis * (thick / std::sin(tilt));
    } else if (fSourceMode == "fixed") {
        // "fixed": single direction from config (stock behaviour)
        const double dx = cfg.GetDouble("gun_dir_x", 0.0);
        const double dy = cfg.GetDouble("gun_dir_y", 0.0);
        const double dz = cfg.GetDouble("gun_dir_z", 1.0);
        fDirection = G4ThreeVector(dx, dy, dz).unit();
        fParticleGun->SetParticleMomentumDirection(fDirection);
    } else {
        throw std::runtime_error("PrimaryGeneratorAction: unknown source_mode='" + fSourceMode + "'");
    }

    G4cout << "[PrimaryGeneratorAction] source_mode=" << fSourceMode;
    if (fSourceMode == "cathode_hemisphere") {
        G4cout << " epsilon_mm=" << fSourceEpsilonMm
               << " active_cathode_z_cm=" << fDriftGeometry.cathodeZ_cm
               << " active_L_cm=" << fDriftGeometry.activeLength_cm
               << " source_z_mm=" << fPosition.z() / mm;
    } else if (fSourceMode == "bb0nu" || fSourceMode == "bb0nu_volume") {
        G4cout << " isotope=" << fBbIsotope << " Q_keV=" << fDoubleBeta->Info().qKeV
               << " daughter_Z=" << fDoubleBeta->Info().daughterZ;
        if (fSourceMode == "bb0nu")
            G4cout << " epsilon_mm=" << fSourceEpsilonMm << " source_z_mm=" << fPosition.z() / mm;
        else G4cout << " vertex=uniform_active_cylinder orientation=4pi";
    }
    G4cout << G4endl;
}

G4ThreeVector PrimaryGeneratorAction::SampleConeDirection() const {
    double theta;
    if (fThetaCosine) {
        // uniform in cos(theta) over [thetaMin, thetaMax]
        const double cmin = std::cos(fThetaMax);  // cos decreases with theta
        const double cmax = std::cos(fThetaMin);
        theta = std::acos(cmin + (cmax - cmin) * G4UniformRand());
    } else {
        theta = fThetaMin + (fThetaMax - fThetaMin) * G4UniformRand();
    }
    const double phi   = fPhiMin   + (fPhiMax   - fPhiMin  ) * G4UniformRand();
    return {std::sin(theta) * std::cos(phi),
            std::sin(theta) * std::sin(phi),
            std::cos(theta)};
}

G4ThreeVector PrimaryGeneratorAction::SampleDiskPoint() const {
    const double r   = fDiskRadius * std::sqrt(G4UniformRand());
    const double phi = 2.0 * M_PI * G4UniformRand();
    return fPosition + G4ThreeVector(r * std::cos(phi), r * std::sin(phi), 0.0);
}

bool PrimaryGeneratorAction::ThreadsSlit(const G4ThreeVector& point,
                                         const G4ThreeVector& dir) const {
    // Ray must cross the top opening plane within the hole radius of the top
    // centre, and the bottom opening plane within the hole radius of the
    // bottom centre (the two openings are the limiting apertures).
    const double denom = dir.dot(fSlitAxis);
    if (denom <= 0.0) return false;  // must travel along the hole axis
    for (const G4ThreeVector& c : {fSlitCenter, fSlitBottom}) {
        const double t = (c - point).dot(fSlitAxis) / denom;
        if (t <= 0.0) return false;
        const G4ThreeVector hit = point + t * dir;
        if ((hit - c).mag() > fSlitRadius) return false;
    }
    return true;
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event) {
    if (fAlphaExit.is_open()) {
        std::string line;
        if (!std::getline(fAlphaExit, line))
            throw std::runtime_error("No alpha exit record for event");
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        int sourceId;
        double oldEnergy, x, y, z, dx, dy, dz;
        if (!(row >> sourceId >> oldEnergy >> x >> y >> z >> dx >> dy >> dz))
            throw std::runtime_error("Invalid alpha exit phase-space row");
        // At the boundary an outward direction would initialize inside the copper/bore.
        // Start that ray one nanometre on the active-gas side of its recorded surface.
        const double surfaceOffset = dz < 0 ? 1.e-6 : 0.;
        fParticleGun->SetParticlePosition(G4ThreeVector(x,y,z+surfaceOffset)*mm);
        fParticleGun->SetParticleMomentumDirection(G4ThreeVector(dx,dy,dz));
        fParticleGun->GeneratePrimaryVertex(event);
        return;
    }
    if (fAlphaBore) {
        G4ThreeVector point,dir;
        do {
            point=SampleDiskPoint();
            dir=G4RandomDirection();
        } while (dir.z()<=0 || !fAlphaBore->throughFace(point,dir,fAlphaBore->rear) ||
                                !fAlphaBore->throughFace(point,dir,fAlphaBore->exit));
        fParticleGun->SetParticlePosition(point);
        fParticleGun->SetParticleMomentumDirection(dir);
        fParticleGun->GeneratePrimaryVertex(event);
        return;
    }
    if (fSourceMode == "mono_volume" || fSourceMode == "bb0nu_volume") {
        const auto radius = ConfigManager::Instance().GetDouble("tpc_radius_cm", 10.);
        const double r = radius * std::sqrt(G4UniformRand());
        const double phi = 2.0 * M_PI * G4UniformRand();
        const double z = fDriftGeometry.cathodeZ_cm + fDriftGeometry.activeLength_cm * G4UniformRand();
        fPosition = G4ThreeVector(r * std::cos(phi), r * std::sin(phi), z) * cm;
        if (fSourceMode == "mono_volume") {
            fParticleGun->SetParticlePosition(fPosition);
            fParticleGun->SetParticleMomentumDirection(G4RandomDirection());
            fParticleGun->GeneratePrimaryVertex(event);
            return;
        }
    }
    if (fSourceMode == "bb0nu" || fSourceMode == "bb0nu_volume") {
        const auto uniform = [] { return G4UniformRand(); };
        std::vector<DoubleBetaCandidate> attempts;
        if (fSourceMode == "bb0nu_volume") {
            attempts.push_back(fDoubleBeta->SampleCandidate(uniform));
            attempts.back().accepted = true;
        } else {
            attempts = fDoubleBeta->SampleAccepted(uniform);
        }
        for (auto& candidate : attempts) {
            if (candidate.accepted) {
                candidate.eventId = event->GetEventID();
                ++fBbAcceptedCount;
            }
            ++fBbTotalCount;
            fBbCandidates << candidate.candidateId << ',' << candidate.accepted << ',';
            if (candidate.eventId) fBbCandidates << *candidate.eventId;
            fBbCandidates << ',' << fBbIsotope << ',' << fDoubleBeta->Info().qKeV << ','
                          << candidate.kinematics.T1_keV << ',' << candidate.kinematics.T2_keV << ','
                          << candidate.kinematics.u << ','
                          << candidate.direction1.x << ',' << candidate.direction1.y << ',' << candidate.direction1.z << ','
                          << candidate.direction2.x << ',' << candidate.direction2.y << ',' << candidate.direction2.z << '\n';
        }
        const auto& accepted = attempts.back();
        fParticleGun->SetParticlePosition(fPosition);
        fParticleGun->SetParticleMomentumDirection(G4ThreeVector(
            accepted.direction1.x, accepted.direction1.y, accepted.direction1.z));
        fParticleGun->SetParticleEnergy(accepted.kinematics.T1_keV * keV);
        fParticleGun->GeneratePrimaryVertex(event);
        fParticleGun->SetParticleMomentumDirection(G4ThreeVector(
            accepted.direction2.x, accepted.direction2.y, accepted.direction2.z));
        fParticleGun->SetParticleEnergy(accepted.kinematics.T2_keV * keV);
        fParticleGun->GeneratePrimaryVertex(event);
        return;
    } else if (fSourceMode == "cathode_hemisphere") {
        fParticleGun->SetParticlePosition(fPosition);
        const double mu = G4UniformRand();
        const double phi = 2.0 * M_PI * G4UniformRand();
        const auto direction = SampleCathodeHemisphereDirection(mu, phi);
        fParticleGun->SetParticleMomentumDirection(
            G4ThreeVector(direction.x, direction.y, direction.z));
    } else if (fSourceMode == "cone") {
        fParticleGun->SetParticlePosition(fPosition);
        fParticleGun->SetParticleMomentumDirection(SampleConeDirection());
    } else if (fSourceMode == "slit") {
        G4ThreeVector point, dir;
        do {
            point = SampleDiskPoint();
            // Isotropic over the downward hemisphere.
            const double u  = G4UniformRand();          // cos(theta), theta from -Z
            const double ph = 2.0 * M_PI * G4UniformRand();
            const double s  = std::sqrt(std::max(0.0, 1.0 - u * u));
            dir = {s * std::cos(ph), s * std::sin(ph), -u};
        } while (!ThreadsSlit(point, dir));
        fParticleGun->SetParticlePosition(point);
        fParticleGun->SetParticleMomentumDirection(dir);
    }
    fParticleGun->GeneratePrimaryVertex(event);
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() {
    if (fBbCandidates.is_open()) {
        fBbCandidates.close();
        G4cout << "[PrimaryGeneratorAction] bb0nu accepted=" << fBbAcceptedCount
               << " total_candidates=" << fBbTotalCount
               << " acceptance=" << (fBbTotalCount > 0 ? double(fBbAcceptedCount) / fBbTotalCount : 0.0)
               << G4endl;
    }
}
