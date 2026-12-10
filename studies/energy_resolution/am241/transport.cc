#include "AlphaBoreGeometry.hh"
#include "DetectorConstruction.hh"
#include "PhysicsList.hh"
#include "G4Alpha.hh"
#include "G4AlphaDecay.hh"
#include "G4DecayProducts.hh"
#include "G4DecayTable.hh"
#include "G4Event.hh"
#include "G4GenericIon.hh"
#include "G4GeometryTolerance.hh"
#include "G4IonTable.hh"
#include "G4ParticleGun.hh"
#include "G4PhysicsModelCatalog.hh"
#include "G4ProcessManager.hh"
#include "G4RadioactiveDecayPhysics.hh"
#include "G4RandomDirection.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4UserEventAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4UserTrackingAction.hh"
#include "G4VRadioactiveDecay.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <memory>
#include <sstream>
#include <unordered_map>

namespace fs = std::filesystem;

struct Record {
    std::ofstream events, steps, emissions, alphaPath;
    std::unordered_map<int, std::string> family;
    int id = -1;
    double birth = 0, excitation = 0, entry = 0;
    bool entered = false;
    G4ThreeVector pos, dir, source, initial;

    explicit Record(const fs::path& out)
      : events(out/"events.csv"), steps(out/"steps.csv"), emissions(out/"emissions.csv") {
        if (!events || !steps || !emissions) throw std::runtime_error("Cannot open output files");
        if (ConfigManager::Instance().GetBool("record_primary_alpha_path",false)) {
            alphaPath.open(out/"alpha-path.csv");
            if (!alphaPath) throw std::runtime_error("Cannot open alpha path output");
            alphaPath << std::setprecision(17)
                      << "event_id,x0_mm,y0_mm,z0_mm,x1_mm,y1_mm,z1_mm,stopped,exited\n";
        }
        events << std::setprecision(17) << "event_id,entered,alpha_birth_keV,entry_keV,x_mm,y_mm,z_mm,dir_x,dir_y,dir_z,excitation_keV,source_x_mm,source_y_mm,source_z_mm,initial_dx,initial_dy,initial_dz\n";
        steps << std::setprecision(12) << "event_id,family,x_mm,y_mm,drift_cm,edep_keV\n";
        emissions << std::setprecision(12) << "event_id,kind,energy_keV,model,track,parent,x_mm,y_mm,z_mm\n";
    }
    void reset(int index) {
        id=index; family.clear(); entered=false; entry=0; pos={}; dir={};
    }
    void finish() {
        events << id << ',' << entered << ',' << birth/keV << ',' << entry/keV
               << ',' << pos.x()/mm << ',' << pos.y()/mm << ',' << pos.z()/mm
               << ',' << dir.x() << ',' << dir.y() << ',' << dir.z() << ',' << excitation/keV
               << ',' << source.x()/mm << ',' << source.y()/mm << ',' << source.z()/mm
               << ',' << initial.x() << ',' << initial.y() << ',' << initial.z() << '\n';
    }
};

class Source : public G4VUserPrimaryGeneratorAction {
    Record& r;
    AlphaBoreGeometry hole;
    std::string mode;
    G4ParticleGun gun{1};
    std::ifstream replay;
    G4DecayTable* table = nullptr;
    G4ParticleDefinition* am = nullptr;
    G4ThreeVector disk(double radius) const {
        const double rho = radius*std::sqrt(G4UniformRand()), phi=CLHEP::twopi*G4UniformRand();
        return {rho*std::cos(phi),rho*std::sin(phi),0};
    }
    G4ThreeVector face(const G4ThreeVector& center) const {
        auto p=disk(hole.radius);
        p.setX(p.x()/hole.axis.z());
        return center+p.rotateZ(hole.axis.phi());
    }
    void aim() {
        // Joint uniform disk and uniform solid angle, conditioned on crossing both faces.
        // For fixed rear and exit horizontal area elements, dOmega = dz/r^3 dA_exit.
        const double dz=hole.exit.z()-hole.rear.z();
        if (hole.gap!=0 || hole.diskRadius<hole.radius/hole.axis.z())
            throw std::runtime_error("Tagged sampler requires flush disk enclosing rear ellipse");
        G4ThreeVector delta;
        do {
            r.source=face(hole.rear);
            delta=face(hole.exit)-r.source;
        } while (G4UniformRand()>std::pow(dz/delta.mag(),3));
        r.initial=delta.unit();
        if (!hole.throughFace(r.source,r.initial,hole.rear) || !hole.throughFace(r.source,r.initial,hole.exit))
            throw std::runtime_error("Sampled ray misses aperture");
    }
    void fire(G4Event* e,G4ParticleDefinition* def,double energy,const G4ThreeVector& p,const G4ThreeVector& u) {
        gun.SetParticleDefinition(def); gun.SetParticleEnergy(energy);
        gun.SetParticleMomentumDirection(u); gun.SetParticlePosition(p); gun.GeneratePrimaryVertex(e);
    }
  public:
    Source(Record& record,const std::string& type,const fs::path& input)
      : r(record),hole(ConfigManager::Instance()),mode(type) {
        if (mode=="replay") {
            replay.open(input);
            std::string header;
            if (!std::getline(replay,header) || header.rfind("event_id,entered,alpha_birth_keV,",0)!=0)
                throw std::runtime_error("Missing assembly event library");
        }
    }
    void GeneratePrimaries(G4Event* e) override {
        r.reset(e->GetEventID());
        if (mode=="replay") {
            std::string line;
            if (!std::getline(replay,line)) throw std::runtime_error("Assembly replay exhausted");
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream in(line);
            int id, entered;
            double birth, entry, x,y,z,dx,dy,dz,exc,sx,sy,sz,ix,iy,iz;
            if (!(in>>id>>entered>>birth>>entry>>x>>y>>z>>dx>>dy>>dz>>exc>>sx>>sy>>sz>>ix>>iy>>iz) || id!=r.id)
                throw std::runtime_error("Invalid assembly event library");
            r.birth=birth*keV; r.excitation=exc*keV; r.source={sx*mm,sy*mm,sz*mm}; r.initial={ix,iy,iz};
            if (entered) fire(e,G4Alpha::Definition(),r.birth,{x*mm,y*mm,(z+(dz<0?1.e-6:0))*mm},{dx,dy,dz});
            return;
        }
        if (!table) {
            am=G4IonTable::GetIonTable()->GetIon(95,241,0.);
            auto* manager=G4GenericIon::Definition()->GetProcessManager();
            for (int i=0;i<manager->GetProcessListLength();++i) {
                auto* rdm=dynamic_cast<G4VRadioactiveDecay*>((*manager->GetProcessList())[i]);
                if (rdm) table=rdm->GetDecayTable(am);
            }
            if (!table || table->entries()<20) throw std::runtime_error("Incomplete Am241 RDM table");
        }
        // Sample all alpha branches from RDM conditional on alpha decay (SF ~4e-12).
        G4AlphaDecay* channel;
        do { channel=dynamic_cast<G4AlphaDecay*>(table->SelectADecayChannel(am->GetPDGMass()+30*MeV)); }
        while (!channel);
        std::unique_ptr<G4DecayProducts> products(channel->DecayIt(am->GetPDGMass()));
        if (products->entries()!=2) throw std::runtime_error("Invalid alpha decay");
        auto* alpha=(*products)[0]; auto* recoil=(*products)[1];
        if (alpha->GetDefinition()!=G4Alpha::Definition() || recoil->GetDefinition()->GetAtomicNumber()!=93)
            throw std::runtime_error("Unexpected alpha decay daughters");
        r.birth=alpha->GetKineticEnergy();
        r.excitation=dynamic_cast<G4Ions*>(recoil->GetDefinition())->GetExcitationEnergy();
        if (mode=="tagged") aim();
        else { r.source=hole.source+disk(hole.diskRadius); r.initial=alpha->GetMomentumDirection(); }
        fire(e,alpha->GetDefinition(),r.birth,r.source,r.initial);
        fire(e,recoil->GetDefinition(),recoil->GetKineticEnergy(),r.source,-r.initial);
    }
};

class Tracking : public G4UserTrackingAction {
    Record& r;
    int it=G4PhysicsModelCatalog::GetModelID("model_RDM_IT");
    int arm=G4PhysicsModelCatalog::GetModelID("model_RDM_AtomicRelaxation");
  public:
    explicit Tracking(Record& record):r(record){}
    void PreUserTrackingAction(const G4Track* t) override {
        const auto* p=t->GetDefinition();
        const int id=t->GetTrackID(),parent=t->GetParentID(),pdg=p->GetPDGEncoding(),model=t->GetCreatorModelID();
        const bool rdm=dynamic_cast<const G4VRadioactiveDecay*>(t->GetCreatorProcess())!=nullptr;
        std::string f,kind;
        if (!parent || rdm) {
            if (p==G4Alpha::Definition() && !parent) { f="alpha";kind="alpha"; }
            else if (p->GetAtomicNumber()==93 && p->GetAtomicMass()==237) { f="recoil";kind="recoil"; }
            else if (rdm && model==it && pdg==22) { f="nuclear_gamma";kind="nuclear_gamma"; }
            else if (rdm && model==it && pdg==11) { f="other";kind="conversion_e"; }
            else if (rdm && model==arm && pdg==22) { f="other";kind="xray"; }
            else if (rdm && model==arm && pdg==11) { f="other";kind="atomic_e"; }
            else throw std::runtime_error("Unclassified radioactive decay product: "+p->GetParticleName());
            const auto& v=t->GetPosition();
            r.emissions<<r.id<<','<<kind<<','<<t->GetKineticEnergy()/keV<<','<<model<<','<<id<<','<<parent
                       <<','<<v.x()/mm<<','<<v.y()/mm<<','<<v.z()/mm<<'\n';
        } else f=r.family.at(parent);
        r.family[id]=f;
    }
};

class Steps : public G4UserSteppingAction {
    Record& r;
    DriftGeometry geom=DriftGeometryFromConfig(ConfigManager::Instance());
  public:
    explicit Steps(Record& record):r(record){}
    void UserSteppingAction(const G4Step* step) override {
        auto* pre=step->GetPreStepPoint();
        if (pre->GetPhysicalVolume()->GetLogicalVolume()->GetName()!="DriftRegion") return;
        const auto* t=step->GetTrack();
        auto v=pre->GetPosition();
        if (!r.entered && t->GetParentID()==0 && t->GetDefinition()==G4Alpha::Definition()) {
            r.entered=true; r.entry=pre->GetKineticEnergy(); r.pos=v; r.dir=pre->GetMomentumDirection();
        }
        if (r.alphaPath.is_open() && t->GetParentID()==0 && t->GetDefinition()==G4Alpha::Definition()) {
            const auto* post=step->GetPostStepPoint();
            const auto end=post->GetPosition();
            const bool exited=post->GetPhysicalVolume()!=pre->GetPhysicalVolume();
            const bool stopped=!exited && post->GetStepStatus()!=fGeomBoundary &&
                t->GetTrackStatus()==fStopAndKill && post->GetKineticEnergy()==0.;
            r.alphaPath<<r.id<<','<<v.x()/mm<<','<<v.y()/mm<<','<<v.z()/mm<<','
                       <<end.x()/mm<<','<<end.y()/mm<<','<<end.z()/mm<<','<<stopped<<','<<exited<<'\n';
        }
        double energy=step->GetTotalEnergyDeposit()/keV;
        if (energy<=0) return;
        const double z=std::clamp(v.z()/cm,geom.cathodeZ_cm,geom.anodeZ_cm);
        if (std::abs(v.z()-z*cm)>G4GeometryTolerance::GetInstance()->GetSurfaceTolerance())
            throw std::runtime_error("Invalid active hit position");
        r.steps<<r.id<<','<<r.family.at(t->GetTrackID())<<','<<v.x()/mm<<','<<v.y()/mm
               <<','<<DriftDistanceToAnode(z,geom)<<','<<energy<<'\n';
    }
};

class End : public G4UserEventAction {
    Record& r;
  public:
    explicit End(Record& record):r(record){}
    void EndOfEventAction(const G4Event*) override {r.finish();}
};

int main(int argc,char** argv) {
    if (argc!=6 && argc!=7) throw std::runtime_error("am241-study CONFIG OUT tagged|unconditional|replay N SEED [assembly-events]");
    std::string mode=argv[3];
    if (mode!="tagged" && mode!="unconditional" && mode!="replay") throw std::runtime_error("Invalid mode");
    auto& cfg=ConfigManager::Instance(); cfg.LoadFile(argv[1]);
    if (cfg.GetString("source_mode")!="cathode_bore_alpha") throw std::runtime_error("Bore geometry required");
    if (!fs::create_directory(argv[2])) throw std::runtime_error("Output already exists");
    Record r(argv[2]);
    G4Random::setTheSeed(std::stol(argv[5]));
    auto rm=std::make_unique<G4RunManager>();
    rm->SetUserInitialization(new DetectorConstruction());
    auto* physics=new PhysicsList();
    physics->RegisterPhysics(new G4RadioactiveDecayPhysics(0));
    rm->SetUserInitialization(physics);
    rm->SetUserAction(new Source(r,mode,argc==7?argv[6]:""));
    rm->SetUserAction(new End(r));
    rm->SetUserAction(new Tracking(r));
    rm->SetUserAction(new Steps(r));
    rm->Initialize();
    rm->BeamOn(std::stoi(argv[4]));
}
