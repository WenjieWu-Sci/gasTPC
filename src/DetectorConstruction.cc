/// @file DetectorConstruction.cc
/// @brief Builds TPC geometry (builtin C++ or GDML) and applies the E-field.

#include "DetectorConstruction.hh"
#include "ConfigManager.hh"
#include "ElectricField.hh"
#include "GasEOS.hh"
#include "AlphaBoreGeometry.hh"
#include "G4SubtractionSolid.hh"
#include "G4Transform3D.hh"
#include "GasMaterialConsistency.hh"

#include "G4Box.hh"
#include "G4ChordFinder.hh"
#include "G4ClassicalRK4.hh"
#include "G4Colour.hh"
#include "G4Element.hh"
#include "G4Isotope.hh"
#include "G4EqMagElectricField.hh"
#include "G4FieldManager.hh"
#ifdef HAS_GDML
#include "G4GDMLParser.hh"
#endif
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Version.hh"
#if G4VERSION_NUMBER >= 1140
  #include "G4IntegrationDriver.hh"
#else
  #include "G4MagInt_Driver.hh"
#endif
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "G4Tubs.hh"
#include "G4VisAttributes.hh"

#include <cmath>
#include <iostream>
#include <stdexcept>

// ---- constructor ---------------------------------------------------------

DetectorConstruction::DetectorConstruction() {
    auto& cfg = ConfigManager::Instance();

    fMode             = cfg.GetString("geometry_mode", "builtin");
    fGDMLFile         = cfg.GetString("gdml_file",     "gdml/simple_tpc.gdml");
    fGasName          = cfg.GetString("gas",            "Xe");
    fGasPressure_bar  = cfg.GetDouble("gas_pressure_bar", 1.0);

    // Convert cm (config) → mm (Geant4 internal)
    fTPCRadius        = cfg.GetDouble("tpc_radius_cm",       10.0) * cm;
    fTPCLength        = cfg.GetDouble("tpc_length_cm",       20.0) * cm;
    fAnodeThickness   = cfg.GetDouble("anode_thickness_cm",   0.1) * cm;
    fCathodeThickness = cfg.GetDouble("cathode_thickness_cm", 0.1) * cm;
    fFieldStrength    = cfg.GetDouble("field_strength_V_per_cm", 500.0);
    fDriftGeometry    = DriftGeometryFromConfig(cfg);
}

// ---- Construct -----------------------------------------------------------

G4VPhysicalVolume* DetectorConstruction::Construct() {
    G4cout << "[DetectorConstruction] active_cathode_z_cm=" << fDriftGeometry.cathodeZ_cm
           << " active_anode_z_cm=" << fDriftGeometry.anodeZ_cm
           << " active_L_cm=" << fDriftGeometry.activeLength_cm << G4endl;
    if (fMode == "gdml") return ConstructFromGDML();
    return ConstructBuiltin();
}

// ---- Material helpers ----------------------------------------------------

void DetectorConstruction::DefineGasMaterial(const std::string& gasName) {
    auto* nist = G4NistManager::Instance();

    if (gasName == "NeCO2_90_10" || gasName == "ArCO2_90_10" || gasName == "XeCO2_90_10") {
        auto* noble = nist->FindOrBuildElement(gasName.substr(0, 2));
        auto* carbon = nist->FindOrBuildElement("C");
        auto* oxygen = nist->FindOrBuildElement("O");
        const double mass = (0.9*noble->GetA() + 0.1*carbon->GetA() + 0.2*oxygen->GetA());
        const auto eos = ComputeIdealGasEOS(mass/(g/mole), fGasPressure_bar);
        if (auto* existing = G4Material::GetMaterial(gasName, false)) {
            if (!SameMaterialNumber(existing->GetDensity(), eos.rho_g_per_cm3*g/cm3))
                throw std::runtime_error("Mixture material density conflict");
            return;
        }
        auto* gas = new G4Material(gasName, eos.rho_g_per_cm3*g/cm3, 3,
                                   kStateGas, 293.15*kelvin, fGasPressure_bar*bar);
        gas->AddElement(noble, 0.9*noble->GetA()/mass);
        gas->AddElement(carbon, 0.1*carbon->GetA()/mass);
        gas->AddElement(oxygen, 0.2*oxygen->GetA()/mass);
        return;
    }
    if (gasName == "Ne" || gasName == "Ar" || gasName == "Xe") {
        // Adopted nominal Z=1 ideal EOS; not a real-gas EOS validation.
        const std::string name = gasName + "Gas";
        const auto [z, a] = NobleGasAtomFor(gasName);
        const auto eos = ComputeIdealGasEOS(a, fGasPressure_bar, 293.15, 1.0);
        if (auto* existing = G4Material::GetMaterial(name, false)) {
            RequireMaterialConsistentWithEOS(*existing, gasName, fGasPressure_bar);
            return;
        }
        auto* material = new G4Material(name, z, a * g / mole,
                                        eos.rho_g_per_cm3 * (g / cm3),
                                        kStateGas, 293.15 * kelvin, fGasPressure_bar * bar);
        RequireMaterialConsistentWithEOS(*material, gasName, fGasPressure_bar);
        G4cout << "[DetectorConstruction] EOS=ideal_Z1 P_abs_bar=" << fGasPressure_bar
               << " T_K=293.15 rho_g_cm3=" << eos.rho_g_per_cm3
               << " N_cm-3=" << eos.numberDensity_per_cm3 << G4endl;
        return;
    }

    if (gasName == "Xe") {
        // Use NIST xenon; falls back to manual definition if unavailable.
        if (!nist->FindOrBuildMaterial("G4_Xe")) {
            new G4Material("G4_Xe", 54., 131.293 * g / mole,
                           5.458e-3 * g / cm3,
                           kStateGas, 293.15 * kelvin, 1.0 * atmosphere);
        }
        return;
    }

    if (gasName == "SF6") {
        if (G4Material::GetMaterial("SF6Gas", false)) return;
        G4Element* S = nist->FindOrBuildElement("S");
        G4Element* F = nist->FindOrBuildElement("F");
        auto* sf6 = new G4Material("SF6Gas", 6.164e-3 * g / cm3, 2,
                                   kStateGas, 293.15 * kelvin, 1.0 * atmosphere);
        sf6->AddElement(S, 1);
        sf6->AddElement(F, 6);
        return;
    }

    if (gasName == "Se82F6") {
        constexpr double seMass = 81.9166995; // g/mol, Se-82
        auto* fluorine = nist->FindOrBuildElement("F");
        const double mass = seMass + 6 * fluorine->GetA() / (g / mole);
        const auto eos = ComputeIdealGasEOS(mass, fGasPressure_bar);
        if (auto* gas = G4Material::GetMaterial("Se82F6Gas", false)) {
            if (!SameMaterialNumber(gas->GetDensity(), eos.rho_g_per_cm3 * g / cm3))
                throw std::runtime_error("Se82F6 material density conflict");
            return;
        }
        auto* isotope = new G4Isotope("Se82", 34, 82, seMass * g / mole);
        auto* selenium = new G4Element("EnrichedSe82", "Se82", 1);
        selenium->AddIsotope(isotope, 100 * perCent);
        auto* gas = new G4Material("Se82F6Gas", eos.rho_g_per_cm3 * g / cm3,
                                   2, kStateGas, 293.15 * kelvin, fGasPressure_bar * bar);
        gas->AddElement(selenium, 1);
        gas->AddElement(fluorine, 6);
        G4cout << "[DetectorConstruction] EOS=ideal_Z1 P_abs_bar=" << fGasPressure_bar
               << " T_K=293.15 rho_g_cm3=" << eos.rho_g_per_cm3 << G4endl;
        return;
    }
    if (gasName == "SeF6") {
        if (G4Material::GetMaterial("SeF6Gas", false)) return;
        G4Element* Se = nist->FindOrBuildElement("Se");
        G4Element* F  = nist->FindOrBuildElement("F");
        auto* sef6 = new G4Material("SeF6Gas", 7.887e-3 * g / cm3, 2,
                                    kStateGas, 293.15 * kelvin, 1.0 * atmosphere);
        sef6->AddElement(Se, 1);
        sef6->AddElement(F,  6);
        return;
    }

    G4cerr << "[DetectorConstruction] Unknown gas '" << gasName
           << "' – defaulting to Xe.\n";
    DefineGasMaterial("Xe");
}

static G4Material* GetGasMaterial(const std::string& gasName) {
    if (gasName == "NeCO2_90_10" || gasName == "ArCO2_90_10" || gasName == "XeCO2_90_10")
        return G4Material::GetMaterial(gasName);
    if (gasName == "Ne") return G4Material::GetMaterial("NeGas");
    if (gasName == "Ar") {
        G4Material* m = G4Material::GetMaterial("ArGas", false);
        if (m) return m;
    } else if (gasName == "Xe") {
        G4Material* m = G4Material::GetMaterial("XeGas", false);
        if (m) return m;
        m = G4NistManager::Instance()->FindOrBuildMaterial("G4_Xe");
        if (m) return m;
    } else if (gasName == "SF6") {
        G4Material* m = G4Material::GetMaterial("SF6Gas", false);
        if (m) return m;
    } else if (gasName == "Se82F6") {
        return G4Material::GetMaterial("Se82F6Gas");
    } else if (gasName == "SeF6") {
        G4Material* m = G4Material::GetMaterial("SeF6Gas", false);
        if (m) return m;
    }
    return G4NistManager::Instance()->FindOrBuildMaterial("G4_AIR");
}

// ---- ConstructBuiltin ----------------------------------------------------

G4VPhysicalVolume* DetectorConstruction::ConstructBuiltin() {
    DefineGasMaterial(fGasName);

    auto* nist   = G4NistManager::Instance();
    auto* air    = nist->FindOrBuildMaterial("G4_AIR");
    auto* copper = nist->FindOrBuildMaterial("G4_Cu");
    auto* gas    = GetGasMaterial(fGasName);

    G4cout << "[DetectorConstruction] gas=" << fGasName
           << " material=" << gas->GetName()
           << " density=" << gas->GetDensity() / (g / cm3) << " g/cm3";
    if (gas->GetNumberOfElements() == 1) G4cout << " Z=" << gas->GetZ();
    else G4cout << " elements=" << gas->GetNumberOfElements();
    G4cout << G4endl;

    // ---- World -----------------------------------------------------------
    const G4double worldHalf = 2.0 * m;
    auto* worldSolid  = new G4Box("World", worldHalf, worldHalf, worldHalf);
    auto* worldLogic  = new G4LogicalVolume(worldSolid, air, "World");
    auto* worldPhys   = new G4PVPlacement(nullptr, G4ThreeVector(),
                                          worldLogic, "World",
                                          nullptr, false, 0, true);

    // ---- Drift region (full gas cylinder) --------------------------------
    const G4double halfTPCZ = fTPCLength / 2.0;
    auto* driftSolid = new G4Tubs("DriftRegion",
                                   0., fTPCRadius, halfTPCZ,
                                   0., 360. * deg);
    fDriftLogical = new G4LogicalVolume(driftSolid, gas, "DriftRegion");
    new G4PVPlacement(nullptr, G4ThreeVector(0, 0, 0),
                      fDriftLogical, "DriftRegion",
                      worldLogic, false, 0, true);

    // ---- Cathode (copper disk, –Z end) -----------------------------------
    const G4double cathHalf = fCathodeThickness / 2.0;
    auto* cathSolid  = new G4Tubs("Cathode", 0., fTPCRadius, cathHalf, 0., 360. * deg);
    G4LogicalVolume* plate = nullptr;
    G4ThreeVector plateCenter(0,0,-halfTPCZ+cathHalf);
    if (ConfigManager::Instance().GetString("source_mode","fixed")=="cathode_bore_alpha") {
        const AlphaBoreGeometry hole(ConfigManager::Instance());
        auto* tool = new G4Tubs("BoreTool",0,hole.radius,4*(fCathodeThickness+hole.radius)/hole.axis.z(),0,360*deg);
        G4RotationMatrix rot;
        rot.rotateY(hole.axis.theta());
        rot.rotateZ(hole.axis.phi());
        const G4Transform3D transform(rot,(hole.rear+hole.exit)*.5-plateCenter);
        const auto& cfg = ConfigManager::Instance();
        const bool hasPaperDensity = cfg.HasKey("paper_density_g_cm3");
        const auto plateMaterial = cfg.GetString("collimator_material", hasPaperDensity ? "paper" : "copper");
        const bool usePaper = plateMaterial == "paper";
        const bool useLead = plateMaterial == "lead";
        if ((!usePaper && !useLead && plateMaterial != "copper") || (!usePaper && hasPaperDensity))
            throw std::runtime_error("Invalid collimator material or conflicting paper density");
        auto* material = useLead ? nist->FindOrBuildMaterial("G4_Pb") : copper;
        const auto back = hole.exit-hole.rear;
        G4cout << "[Bore] material=" << material->GetName()
               << " rear_mm=" << hole.rear/mm << " exit_mm=" << hole.exit/mm
               << " axial_mm=" << back.mag()/mm << G4endl;
        if (usePaper) {
            const double density = cfg.GetDouble("paper_density_g_cm3", -1.);
            if (!std::isfinite(density) || !(density > 0.))
                throw std::runtime_error("Paper collimator density must be finite and positive");
            material = new G4Material("CollimatorPaper",density*g/cm3,3);
            material->AddElement(nist->FindOrBuildElement("C"),6);
            material->AddElement(nist->FindOrBuildElement("H"),10);
            material->AddElement(nist->FindOrBuildElement("O"),5);
        }
        auto* body = new G4SubtractionSolid(usePaper ? "FullCathodePaperWithBore" : "PerforatedCathode",
                                            cathSolid,tool,transform);
        plate = new G4LogicalVolume(cathSolid,gas,"InactiveBoreGas");
        const char* name = usePaper ? "PaperCollimator" : (useLead ? "LeadCollimator" : "CathodeCopper");
        auto* collimator = new G4LogicalVolume(body,material,usePaper ? name : "Cathode");
        new G4PVPlacement(nullptr,{},collimator,name,plate,false,0,true);
        if (hole.gap > 0) {
            // An extra millimetre behind the source avoids emitting on a material boundary.
            const double depth=hole.gap+mm;
            auto* gapSolid=new G4Tubs("SourceGap",0,fTPCRadius,depth/2,0,360*deg);
            auto* gapLogic=new G4LogicalVolume(gapSolid,gas,"InactiveSourceGas");
            new G4PVPlacement(nullptr,{0,0,-halfTPCZ-depth/2},gapLogic,"SourceGas",worldLogic,false,0,true);
        }
    } else {
        plate = new G4LogicalVolume(cathSolid,copper,"Cathode");
    }
    new G4PVPlacement(nullptr,plateCenter,plate,"Cathode",fDriftLogical,false,0,true);

    // ---- Anode (copper disk, +Z end) -------------------------------------
    const G4double anodeHalf = fAnodeThickness / 2.0;
    auto* anodeSolid = new G4Tubs("Anode", 0., fTPCRadius, anodeHalf, 0., 360. * deg);
    auto* anodeLogic = new G4LogicalVolume(anodeSolid, copper, "Anode");
    new G4PVPlacement(nullptr,
                      G4ThreeVector(0, 0, halfTPCZ - anodeHalf),
                      anodeLogic, "Anode",
                      fDriftLogical, false, 0, true);

    // ---- Visualisation attributes ----------------------------------------
    worldLogic->SetVisAttributes(G4VisAttributes::GetInvisible());

    auto* driftVis = new G4VisAttributes(G4Colour(0.2, 0.6, 1.0, 0.25));
    driftVis->SetVisibility(true);
    fDriftLogical->SetVisAttributes(driftVis);

    auto* cuVis = new G4VisAttributes(G4Colour(0.72, 0.45, 0.20));
    cuVis->SetForceSolid(true);
    plate->SetVisAttributes(cuVis);
    anodeLogic->SetVisAttributes(cuVis);

    return worldPhys;
}

// ---- ConstructFromGDML ---------------------------------------------------

G4VPhysicalVolume* DetectorConstruction::ConstructFromGDML() {
#ifdef HAS_GDML
    G4GDMLParser parser;
    parser.Read(fGDMLFile, /*validate=*/false);

    G4VPhysicalVolume* worldPhys = parser.GetWorldVolume();
    if (!worldPhys)
        throw std::runtime_error(
            "[DetectorConstruction] GDML: no world volume in " + fGDMLFile);

    fDriftLogical = G4LogicalVolumeStore::GetInstance()->GetVolume("DriftRegion", false);
    if (!fDriftLogical)
        throw std::runtime_error(
            "[DetectorConstruction] GDML: DriftRegion logical volume not found");
    DefineGasMaterial(fGasName);
    auto* gas = GetGasMaterial(fGasName);
    fDriftLogical->SetMaterial(gas);
    G4cout << "[DetectorConstruction] GDML DriftRegion material=" << gas->GetName()
           << " density=" << gas->GetDensity() / (g / cm3) << " g/cm3" << G4endl;
    return worldPhys;
#else
    throw std::runtime_error(
        "[DetectorConstruction] geometry_mode=\"gdml\" requested, but gasTPC "
        "was built against a Geant4 without GDML support.");
#endif
}

// ---- ConstructSDandField -------------------------------------------------

void DetectorConstruction::ConstructSDandField() {
    if (fFieldStrength <= 0.0) {
        G4cout << "[DetectorConstruction] field_strength_V_per_cm <= 0: "
                  "no electric field applied.\\n";
        return;
    }

    // Locate the drift logical volume (works for both modes).
    if (!fDriftLogical) {
        fDriftLogical =
            G4LogicalVolumeStore::GetInstance()->GetVolume("DriftRegion", false);
    }

    if (!fDriftLogical) {
        G4cerr << "[DetectorConstruction] Warning: 'DriftRegion' volume not found. "
               << "No electric field will be applied.\n";
        return;
    }

    // ---- Build the field stack -------------------------------------------
    auto* eField      = new ElectricField(fFieldStrength);
    auto* eqOfMotion  = new G4EqMagElectricField(eField);

    // 8 variables: (x, y, z, t, px, py, pz, E)
    const G4int nVar  = 8;
    auto* stepper     = new G4ClassicalRK4(eqOfMotion, nVar);

    const G4double minStep = 0.01 * mm;
#if G4VERSION_NUMBER >= 1140
    auto* intDriver   = new G4IntegrationDriver<G4ClassicalRK4>(
                            minStep, stepper, stepper->GetNumberOfVariables());
#else
    auto* intDriver   = new G4MagInt_Driver(minStep, stepper,
                                             stepper->GetNumberOfVariables());
#endif
    auto* chordFinder = new G4ChordFinder(intDriver);

    auto* fieldMgr    = new G4FieldManager(eField, chordFinder);
    fieldMgr->SetDetectorField(eField);

    // Propagate field into all daughter volumes.
    fDriftLogical->SetFieldManager(fieldMgr, /*forceToAllDaughters=*/true);

    G4cout << "[DetectorConstruction] Electric field: "
           << fFieldStrength << " V/cm applied to 'DriftRegion'.\n";
}
