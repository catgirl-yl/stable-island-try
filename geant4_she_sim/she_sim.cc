// Real Geant4 11.3.2 Monte Carlo simulation for superheavy element ("Island of Stability")
// experimental physics, modeled after the LBNL 88-Inch Cyclotron / Berkeley Gas-filled
// Separator (BGS) campaign (50Ti + 244Pu -> 294Lv* benchmark and 50Ti + 249Cf -> 299_120*).
//
// Physics disclaimer:
// Geant4 transports charged particles and simulates electromagnetic/hadronic interactions,
// stopping power (dE/dx), straggling, multiple scattering, and silicon detector response.
// It does NOT solve the nuclear many-body Schrodinger equation for shell closures/magic numbers;
// those are computed separately in physics_models/shell_and_barrier.py and formally analyzed
// in lean_proofs/.
//
// Three simulation modes (selected via CLI):
//   beam     : 50Ti beam passing through natTi backing foil + 244PuO2 or 249Cf2O3 target + He gas
//   recoil   : 294Lv or 299_120 evaporation residue recoil stopping & implantation depth in Si DSSD
//   alpha    : Isotropic alpha-decay detection in DSSD + upstream Si box array from implanted depth
//   calib    : Real G4RadioactiveDecayPhysics decay of 249Cf / 241Am inside Si DSSD (calibration)
//
// Zero hardcoded results: every output metric is recorded from real Geant4 tracks/steps.

#include "G4RunManagerFactory.hh"
#include "G4UImanager.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4Element.hh"
#include "G4Isotope.hh"
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4UserRunAction.hh"
#include "G4UserEventAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4ParticleGun.hh"
#include "G4IonTable.hh"
#include "G4ParticleTable.hh"
#include "G4RandomDirection.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4Event.hh"
#include "G4Run.hh"
#include "G4VModularPhysicsList.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4DecayPhysics.hh"
#include "G4RadioactiveDecayPhysics.hh"
#include "G4IonPhysics.hh"
#include "G4EmParameters.hh"
#include "G4ProductionCuts.hh"
#include "Randomize.hh"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

struct SimConfig {
  std::string mode = "beam";          // beam | recoil | alpha | calib
  std::string target = "249Cf";       // 244Pu | 249Cf
  double beamEnergyMeV = 282.0;       // Lab energy of 50Ti entering Ti backing
  double tiBackingUm = 2.1;           // natTi backing thickness (um)
  double targetArealMgCm2 = 0.45;     // Actinide areal density (mg/cm^2)
  double hePressureTorr = 0.6;        // BGS He gas fill pressure (Torr)
  double recoilEnergyMeV = 45.0;      // Compound nucleus recoil energy entering DSSD
  double alphaEnergyMeV = 11.4;       // Alpha energy for SHE chain detection (e.g. 299_120 ~11-12 MeV)
  double implDepthUm = 6.0;           // Implantation depth inside DSSD (um)
  double deadLayerUm = 0.05;          // Si entrance dead-layer (um)
  int nEvents = 5000;
  int seed = 20261219;
  std::string outCsv = "output.csv";
};

// Custom Physics List with option4 EM (best low-energy ion stopping / straggling)
// + G4IonPhysics + Decay + RadioactiveDecay.
class SHEPhysicsList : public G4VModularPhysicsList {
public:
  explicit SHEPhysicsList() : G4VModularPhysicsList() {
    SetVerboseLevel(0);
    RegisterPhysics(new G4EmStandardPhysics_option4(0));
    RegisterPhysics(new G4DecayPhysics(0));
    RegisterPhysics(new G4RadioactiveDecayPhysics(0));
    RegisterPhysics(new G4IonPhysics(0));
    // Tighten low-energy EM parameters for sub-micron Si/Ti/actinide foils
    G4EmParameters* em = G4EmParameters::Instance();
    em->SetLowestElectronEnergy(100.0 * eV);
    em->SetMinEnergy(100.0 * eV);
    em->SetMaxEnergy(10.0 * GeV);
    em->SetUseICRU90Data(true);
    em->SetStepFunction(0.1, 0.05 * um);
  }
  void SetCuts() override {
    SetCutValue(0.05 * um, "gamma");
    SetCutValue(0.05 * um, "e-");
    SetCutValue(0.05 * um, "e+");
    SetCutValue(0.05 * um, "proton");
  }
};

// Shared geometry pointers for stepping comparisons
struct GeometryHandles {
  G4VPhysicalVolume* world = nullptr;
  G4VPhysicalVolume* tiBacking = nullptr;
  G4VPhysicalVolume* targetLayer = nullptr;
  G4VPhysicalVolume* heGas = nullptr;
  G4VPhysicalVolume* dssdDead = nullptr;
  G4VPhysicalVolume* dssdActive = nullptr;
  G4VPhysicalVolume* boxUpstream[4] = {nullptr, nullptr, nullptr, nullptr};
  double targetZStart = 0.0;
  double targetZMid = 0.0;
  double targetZEnd = 0.0;
  double tiZEnd = 0.0;
  double dssdZStart = 0.0;
};

class SHEDetectorConstruction : public G4VUserDetectorConstruction {
public:
  SHEDetectorConstruction(const SimConfig& cfg, GeometryHandles* handles)
      : fCfg(cfg), fHandles(handles) {}

  G4VPhysicalVolume* Construct() override {
    auto* nist = G4NistManager::Instance();
    G4Material* vacuum = nist->FindOrBuildMaterial("G4_Galactic");
    G4Material* tiMat = nist->FindOrBuildMaterial("G4_Ti");
    G4Material* siMat = nist->FindOrBuildMaterial("G4_Si");
    G4Material* oMat = nist->FindOrBuildMaterial("G4_O");

    // World
    auto* worldBox = new G4Box("World", 10.0 * cm, 10.0 * cm, 20.0 * cm);
    auto* worldLV = new G4LogicalVolume(worldBox, vacuum, "WorldLV");
    auto* worldPV = new G4PVPlacement(nullptr, {}, worldLV, "World", nullptr, false, 0);
    fHandles->world = worldPV;

    if (fCfg.mode == "beam") {
      // 1) natTi backing foil
      double tiThick = fCfg.tiBackingUm * um;
      auto* tiBox = new G4Box("TiBacking", 2.0 * cm, 2.0 * cm, 0.5 * tiThick);
      auto* tiLV = new G4LogicalVolume(tiBox, tiMat, "TiBackingLV");
      double tiCenterZ = 0.5 * tiThick;
      fHandles->tiBacking = new G4PVPlacement(nullptr, {0, 0, tiCenterZ}, tiLV, "TiBacking", worldLV, false, 0);
      fHandles->tiZEnd = tiThick;

      // 2) Actinide oxide target layer: 244PuO2 or 249Cf2O3
      // Oxide mass density ~11.46 g/cm3 (PuO2) or ~8.7 g/cm3 (Cf2O3)
      G4Material* targetMat = nullptr;
      double actMassFrac = 0.88;
      double oxideDensity = 11.46 * g / cm3;
      if (fCfg.target == "244Pu") {
        auto* isoPu = new G4Isotope("Pu244", 94, 244, 244.0642 * g / mole);
        auto* elPu = new G4Element("Plutonium244", "Pu", 1);
        elPu->AddIsotope(isoPu, 100.0 * perCent);
        auto* elO = nist->FindOrBuildElement("O");
        targetMat = new G4Material("Pu244O2", 11.46 * g / cm3, 2);
        targetMat->AddElement(elPu, 1);
        targetMat->AddElement(elO, 2);
        actMassFrac = 244.0642 / (244.0642 + 2.0 * 15.999);
        oxideDensity = 11.46 * g / cm3;
      } else {
        auto* isoCf = new G4Isotope("Cf249", 98, 249, 249.0748 * g / mole);
        auto* elCf = new G4Element("Californium249", "Cf", 1);
        elCf->AddIsotope(isoCf, 100.0 * perCent);
        auto* elO = nist->FindOrBuildElement("O");
        targetMat = new G4Material("Cf249_2O3", 8.70 * g / cm3, 2);
        targetMat->AddElement(elCf, 2);
        targetMat->AddElement(elO, 3);
        actMassFrac = (2.0 * 249.0748) / (2.0 * 249.0748 + 3.0 * 15.999);
        oxideDensity = 8.70 * g / cm3;
      }

      // Convert actinide areal density (mg/cm^2) to oxide physical thickness
      double oxideAreal_g_cm2 = (fCfg.targetArealMgCm2 * 1.0e-3) / actMassFrac;
      double oxideDensity_g_cm3 = oxideDensity / (g / cm3);
      double targetThick = (oxideAreal_g_cm2 / oxideDensity_g_cm3) * cm;

      auto* tgtBox = new G4Box("Target", 2.0 * cm, 2.0 * cm, 0.5 * targetThick);
      auto* tgtLV = new G4LogicalVolume(tgtBox, targetMat, "TargetLV");
      double tgtStart = tiThick;
      double tgtCenter = tgtStart + 0.5 * targetThick;
      fHandles->targetLayer = new G4PVPlacement(nullptr, {0, 0, tgtCenter}, tgtLV, "Target", worldLV, false, 0);
      fHandles->targetZStart = tgtStart;
      fHandles->targetZMid = tgtCenter;
      fHandles->targetZEnd = tgtStart + targetThick;

      // 3) Downstream low-pressure He separator gas (BGS ~0.6 Torr, 5 cm flight sample)
      double pressureAtm = fCfg.hePressureTorr / 760.0;
      double heDensity = 0.0001625 * pressureAtm * (g / cm3); // 300 K ideal gas
      auto* heMat = new G4Material("HeGasBGS", heDensity, 1, kStateGas, 300.0 * kelvin, pressureAtm * atmosphere);
      heMat->AddElement(nist->FindOrBuildElement("He"), 1);
      double heThick = 5.0 * cm;
      auto* heBox = new G4Box("HeGas", 4.0 * cm, 4.0 * cm, 0.5 * heThick);
      auto* heLV = new G4LogicalVolume(heBox, heMat, "HeGasLV");
      fHandles->heGas = new G4PVPlacement(nullptr, {0, 0, fHandles->targetZEnd + 0.5 * heThick}, heLV, "HeGas", worldLV, false, 0);

      std::cout << "[GEOM] Mode=beam Target=" << fCfg.target
                << " Ti=" << fCfg.tiBackingUm << " um"
                << " OxideThick=" << (targetThick / um) << " um"
                << " (Actinide=" << fCfg.targetArealMgCm2 << " mg/cm2)"
                << " He=" << fCfg.hePressureTorr << " Torr\n";
    } else {
      // Focal-plane Silicon DSSD (60 mm x 60 mm x 300 um) + entrance dead layer
      // + 4 upstream box Si detectors forming a 4-wall tunnel (backward hemisphere coverage)
      double dssdHalfXY = 3.0 * cm;
      double deadThick = fCfg.deadLayerUm * um;
      double activeThick = 300.0 * um;

      auto* deadBox = new G4Box("DSSDDead", dssdHalfXY, dssdHalfXY, 0.5 * deadThick);
      auto* deadLV = new G4LogicalVolume(deadBox, siMat, "DSSDDeadLV");
      fHandles->dssdDead = new G4PVPlacement(nullptr, {0, 0, 0.5 * deadThick}, deadLV, "DSSDDead", worldLV, false, 0);

      auto* actBox = new G4Box("DSSDActive", dssdHalfXY, dssdHalfXY, 0.5 * activeThick);
      auto* actLV = new G4LogicalVolume(actBox, siMat, "DSSDActiveLV");
      fHandles->dssdActive = new G4PVPlacement(nullptr, {0, 0, deadThick + 0.5 * activeThick}, actLV, "DSSDActive", worldLV, false, 0);
      fHandles->dssdZStart = deadThick;

      // Upstream Si box detectors (60 mm long along -z, 300 um thick, positioned at +/-3.05 cm)
      double boxLen = 6.0 * cm;
      double boxThick = 300.0 * um;
      auto* wallXBox = new G4Box("BoxWallX", 0.5 * boxThick, dssdHalfXY, 0.5 * boxLen);
      auto* wallXLV = new G4LogicalVolume(wallXBox, siMat, "BoxWallXLV");
      auto* wallYBox = new G4Box("BoxWallY", dssdHalfXY, 0.5 * boxThick, 0.5 * boxLen);
      auto* wallYLV = new G4LogicalVolume(wallYBox, siMat, "BoxWallYLV");

      double wallOffset = dssdHalfXY + 0.5 * boxThick;
      double wallZ = -0.5 * boxLen;
      fHandles->boxUpstream[0] = new G4PVPlacement(nullptr, { wallOffset, 0, wallZ}, wallXLV, "BoxUp0", worldLV, false, 0);
      fHandles->boxUpstream[1] = new G4PVPlacement(nullptr, {-wallOffset, 0, wallZ}, wallXLV, "BoxUp1", worldLV, false, 1);
      fHandles->boxUpstream[2] = new G4PVPlacement(nullptr, {0,  wallOffset, wallZ}, wallYLV, "BoxUp2", worldLV, false, 2);
      fHandles->boxUpstream[3] = new G4PVPlacement(nullptr, {0, -wallOffset, wallZ}, wallYLV, "BoxUp3", worldLV, false, 3);

      std::cout << "[GEOM] Mode=" << fCfg.mode
                << " DSSD=60x60x0.3mm DeadLayer=" << fCfg.deadLayerUm << " um"
                << " ImplDepth=" << fCfg.implDepthUm << " um\n";
    }
    return worldPV;
  }

private:
  SimConfig fCfg;
  GeometryHandles* fHandles;
};

struct EventRecord {
  int eventId = 0;
  double v1 = 0.0; // beam: E_after_Ti | recoil: depth_um | alpha/calib: E_dssd_MeV
  double v2 = 0.0; // beam: E_mid_tgt  | recoil: x_rms_um | alpha/calib: E_box_MeV
  double v3 = 0.0; // beam: E_exit_tgt | recoil: E_dep_Si | alpha/calib: E_dead_MeV
  double v4 = 0.0; // beam: E_after_He | recoil: theta_deg| alpha/calib: E_tot_MeV
  double v5 = 0.0; // beam: theta_deg  | recoil: trackLen | alpha/calib: cos_theta
  int flag = 0;    // beam: survived   | recoil: stopped  | alpha: 1=full,2=reconstructed,0=escaped
};

class SharedResults {
public:
  std::vector<EventRecord> records;
};

class SHEPrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction {
public:
  SHEPrimaryGeneratorAction(const SimConfig& cfg, GeometryHandles* handles)
      : fCfg(cfg), fHandles(handles) {
    fGun = new G4ParticleGun(1);
  }
  ~SHEPrimaryGeneratorAction() override { delete fGun; }

  void GeneratePrimaries(G4Event* event) override {
    auto* ionTable = G4IonTable::GetIonTable();
    auto* pTable = G4ParticleTable::GetParticleTable();

    if (fCfg.mode == "beam") {
      auto* ti50 = ionTable->GetIon(22, 50, 0.0);
      fGun->SetParticleDefinition(ti50);
      fGun->SetParticleCharge(11.0 * eplus); // typical cyclotron charge state; G4 strips/equilibrates inside matter
      fGun->SetParticleEnergy(fCfg.beamEnergyMeV * MeV);
      // Realistic small beam spot (1 mm Gaussian RMS) and tiny divergence (1 mrad)
      double x0 = G4RandGauss::shoot(0.0, 1.0 * mm);
      double y0 = G4RandGauss::shoot(0.0, 1.0 * mm);
      double px = G4RandGauss::shoot(0.0, 1.0e-3);
      double py = G4RandGauss::shoot(0.0, 1.0e-3);
      fGun->SetParticlePosition({x0, y0, -1.0 * mm});
      fGun->SetParticleMomentumDirection(G4ThreeVector(px, py, 1.0).unit());
    } else if (fCfg.mode == "recoil") {
      int zCN = (fCfg.target == "244Pu") ? 116 : 120;
      int aCN = (fCfg.target == "244Pu") ? 291 : 296; // 3n evaporation residue
      auto* evr = ionTable->GetIon(zCN, aCN, 0.0);
      fGun->SetParticleDefinition(evr);
      fGun->SetParticleCharge(15.0 * eplus);
      // Recoil energy spread from target thickness + evaporation (~10% RMS)
      double eRec = std::max(5.0, G4RandGauss::shoot(fCfg.recoilEnergyMeV, 0.10 * fCfg.recoilEnergyMeV));
      fGun->SetParticleEnergy(eRec * MeV);
      double x0 = G4RandGauss::shoot(0.0, 5.0 * mm);
      double y0 = G4RandGauss::shoot(0.0, 5.0 * mm);
      double px = G4RandGauss::shoot(0.0, 0.02);
      double py = G4RandGauss::shoot(0.0, 0.02);
      fGun->SetParticlePosition({x0, y0, -1.0 * mm});
      fGun->SetParticleMomentumDirection(G4ThreeVector(px, py, 1.0).unit());
    } else if (fCfg.mode == "alpha") {
      auto* alpha = pTable->FindParticle("alpha");
      fGun->SetParticleDefinition(alpha);
      fGun->SetParticleEnergy(fCfg.alphaEnergyMeV * MeV);
      // Position inside central region of DSSD at implantation depth (z = deadLayer + depth)
      double x0 = G4RandGauss::shoot(0.0, 8.0 * mm);
      double y0 = G4RandGauss::shoot(0.0, 8.0 * mm);
      double z0 = fHandles->dssdZStart + fCfg.implDepthUm * um;
      fGun->SetParticlePosition({x0, y0, z0});
      fGun->SetParticleMomentumDirection(G4RandomDirection());
    } else if (fCfg.mode == "calib") {
      // Real radioactive decay of 241Am (Z=95, A=241) at rest inside DSSD (famous 5.486 MeV alpha line)
      auto* am241 = ionTable->GetIon(95, 241, 0.0);
      fGun->SetParticleDefinition(am241);
      fGun->SetParticleEnergy(0.0 * eV);
      fGun->SetParticleCharge(0.0);
      double z0 = fHandles->dssdZStart + fCfg.implDepthUm * um;
      fGun->SetParticlePosition({0.0, 0.0, z0});
      fGun->SetParticleMomentumDirection({0.0, 0.0, 1.0});
    }
    fGun->GeneratePrimaryVertex(event);
  }

private:
  SimConfig fCfg;
  GeometryHandles* fHandles;
  G4ParticleGun* fGun;
};

class SHEEventAction : public G4UserEventAction {
public:
  SHEEventAction(const SimConfig& cfg, SharedResults* results)
      : fCfg(cfg), fResults(results) {}

  void BeginOfEventAction(const G4Event* evt) override {
    fRec = EventRecord{};
    fRec.eventId = evt->GetEventID();
    fGotTi = fGotMid = fGotExit = fGotHe = false;
    fStopZ = -1.0;
    fStopR = 0.0;
    fTrackLen = 0.0;
    fStopTheta = 0.0;
    fEInit = 0.0;
    fEDssd = fEBox = fEDead = 0.0;
    fInitCosTheta = 0.0;
  }

  void EndOfEventAction(const G4Event*) override {
    if (fCfg.mode == "beam") {
      fRec.flag = fGotExit ? 1 : 0;
    } else if (fCfg.mode == "recoil") {
      fRec.v1 = fStopZ;       // depth in um inside active DSSD
      fRec.v2 = fStopR;       // lateral displacement in um
      fRec.v3 = fEDssd;       // energy deposited in active Si (MeV)
      fRec.v4 = fEInit;       // primary initial kinetic energy (MeV)
      fRec.v5 = fTrackLen;    // track length inside Si (um)
      fRec.flag = (fStopZ > 0.0 && fStopZ < 300.0) ? 1 : 0;
    } else {
      fRec.v1 = fEDssd;
      fRec.v2 = fEBox;
      fRec.v3 = fEDead;
      fRec.v4 = fEDssd + fEBox;
      fRec.v5 = fInitCosTheta;
      if (fCfg.mode == "alpha") {
        if (fEDssd >= 0.99 * fCfg.alphaEnergyMeV) {
          fRec.flag = 1; // Full-energy peak in DSSD
        } else if (fEBox > 0.1 && (fEDssd + fEBox) >= 0.96 * fCfg.alphaEnergyMeV) {
          fRec.flag = 2; // Escaped alpha reconstructed with box detector
        } else {
          fRec.flag = 0; // Lost / escaped out front or clipped by dead layer
        }
      } else {
        fRec.flag = (fEDssd > 0.1) ? 1 : 0;
      }
    }
    fResults->records.push_back(fRec);
  }

  // Called by stepping action
  EventRecord fRec;
  bool fGotTi = false, fGotMid = false, fGotExit = false, fGotHe = false;
  double fStopZ = -1.0, fStopR = 0.0, fTrackLen = 0.0, fStopTheta = 0.0, fEInit = 0.0;
  double fEDssd = 0.0, fEBox = 0.0, fEDead = 0.0;
  double fInitCosTheta = 0.0;

private:
  SimConfig fCfg;
  SharedResults* fResults;
};

class SHESteppingAction : public G4UserSteppingAction {
public:
  SHESteppingAction(const SimConfig& cfg, GeometryHandles* handles, SHEEventAction* evtAct)
      : fCfg(cfg), fHandles(handles), fEvt(evtAct) {}

  void UserSteppingAction(const G4Step* step) override {
    auto* track = step->GetTrack();
    auto* pre = step->GetPreStepPoint();
    auto* post = step->GetPostStepPoint();
    double edep = step->GetTotalEnergyDeposit() / MeV;
    auto* prePV = pre->GetPhysicalVolume();
    auto* postPV = post->GetPhysicalVolume();

    if (fCfg.mode == "beam") {
      if (track->GetTrackID() != 1) return;
      double zPost = post->GetPosition().z();
      double kePost = post->GetKineticEnergy() / MeV;
      double thetaDeg = post->GetMomentumDirection().theta() * 180.0 / CLHEP::pi;

      if (!fEvt->fGotTi && zPost >= fHandles->tiZEnd - 1.0e-9 * mm) {
        fEvt->fRec.v1 = kePost;
        fEvt->fGotTi = true;
      }
      if (!fEvt->fGotMid && zPost >= fHandles->targetZMid) {
        fEvt->fRec.v2 = kePost;
      }
      if (!fEvt->fGotMid && zPost >= fHandles->targetZMid) {
        fEvt->fGotMid = true;
      }
      if (!fEvt->fGotExit && zPost >= fHandles->targetZEnd - 1.0e-9 * mm) {
        fEvt->fRec.v3 = kePost;
        fEvt->fRec.v5 = thetaDeg;
        fEvt->fGotExit = true;
      }
      if (!fEvt->fGotHe && prePV == fHandles->heGas && postPV != fHandles->heGas) {
        fEvt->fRec.v4 = kePost;
        fEvt->fGotHe = true;
      }
    } else if (fCfg.mode == "recoil") {
      if (track->GetTrackID() != 1) return;
      if (track->GetCurrentStepNumber() == 1) {
        fEvt->fEInit = track->GetVertexKineticEnergy() / MeV;
      }
      if (prePV == fHandles->dssdActive) {
        fEvt->fEDssd += edep;
        fEvt->fTrackLen += step->GetStepLength() / um;
      }
      if (track->GetTrackStatus() == fStopAndKill || post->GetKineticEnergy() == 0.0) {
        auto pos = post->GetPosition();
        auto vtx = track->GetVertexPosition();
        fEvt->fStopZ = (pos.z() - fHandles->dssdZStart) / um;
        fEvt->fStopR = std::hypot(pos.x() - vtx.x(), pos.y() - vtx.y()) / um;
        fEvt->fStopTheta = post->GetMomentumDirection().theta() * 180.0 / CLHEP::pi;
      }
    } else {
      // alpha or calib mode: record energy deposited across all secondaries too
      if (track->GetTrackID() == 1 && track->GetCurrentStepNumber() == 1) {
        fEvt->fInitCosTheta = track->GetVertexMomentumDirection().z();
      }
      // In calib mode, kill daughters heavier than alpha after first decay so we isolate 241Am -> 237Np + alpha
      if (fCfg.mode == "calib" && track->GetTrackID() > 1 &&
          track->GetDefinition()->GetAtomicNumber() >= 90 &&
          track->GetDefinition()->GetPDGLifeTime() > 1.0 * second) {
        track->SetTrackStatus(fStopAndKill);
      }
      if (prePV == fHandles->dssdActive) {
        fEvt->fEDssd += edep;
      } else if (prePV == fHandles->dssdDead) {
        fEvt->fEDead += edep;
      } else {
        for (int i = 0; i < 4; ++i) {
          if (prePV == fHandles->boxUpstream[i]) {
            fEvt->fEBox += edep;
            break;
          }
        }
      }
    }
  }

private:
  SimConfig fCfg;
  GeometryHandles* fHandles;
  SHEEventAction* fEvt;
};

class SHEActionInitialization : public G4VUserActionInitialization {
public:
  SHEActionInitialization(const SimConfig& cfg, GeometryHandles* handles, SharedResults* results)
      : fCfg(cfg), fHandles(handles), fResults(results) {}

  void Build() const override {
    SetUserAction(new SHEPrimaryGeneratorAction(fCfg, fHandles));
    auto* evtAct = new SHEEventAction(fCfg, fResults);
    SetUserAction(evtAct);
    SetUserAction(new SHESteppingAction(fCfg, fHandles, evtAct));
  }

private:
  SimConfig fCfg;
  GeometryHandles* fHandles;
  SharedResults* fResults;
};

static std::pair<double, double> meanStd(const std::vector<double>& v) {
  if (v.empty()) return {0.0, 0.0};
  double sum = std::accumulate(v.begin(), v.end(), 0.0);
  double mean = sum / v.size();
  double sq = 0.0;
  for (double x : v) sq += (x - mean) * (x - mean);
  double stdev = std::sqrt(sq / std::max<size_t>(1, v.size()));
  return {mean, stdev};
}

static SimConfig parseArgs(int argc, char** argv) {
  SimConfig cfg;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) {
        std::cerr << "Missing value for " << a << "\n";
        std::exit(2);
      }
      return argv[++i];
    };
    if (a == "--mode") cfg.mode = next();
    else if (a == "--target") cfg.target = next();
    else if (a == "--beam-energy") cfg.beamEnergyMeV = std::stod(next());
    else if (a == "--ti-um") cfg.tiBackingUm = std::stod(next());
    else if (a == "--target-mgcm2") cfg.targetArealMgCm2 = std::stod(next());
    else if (a == "--he-torr") cfg.hePressureTorr = std::stod(next());
    else if (a == "--recoil-energy") cfg.recoilEnergyMeV = std::stod(next());
    else if (a == "--alpha-energy") cfg.alphaEnergyMeV = std::stod(next());
    else if (a == "--impl-depth-um") cfg.implDepthUm = std::stod(next());
    else if (a == "--dead-layer-um") cfg.deadLayerUm = std::stod(next());
    else if (a == "--events") cfg.nEvents = std::stoi(next());
    else if (a == "--seed") cfg.seed = std::stoi(next());
    else if (a == "--out") cfg.outCsv = next();
    else {
      std::cerr << "Unknown arg: " << a << "\n";
      std::exit(2);
    }
  }
  return cfg;
}

int main(int argc, char** argv) {
  SimConfig cfg = parseArgs(argc, argv);
  CLHEP::HepRandom::setTheEngine(new CLHEP::MTwistEngine(cfg.seed));
  CLHEP::HepRandom::setTheSeed(cfg.seed);

  GeometryHandles handles;
  SharedResults results;
  results.records.reserve(cfg.nEvents);

  // Use serial RunManager for clean deterministic event recording
  auto* runManager = G4RunManagerFactory::CreateRunManager(G4RunManagerType::SerialOnly);
  runManager->SetVerboseLevel(0);
  runManager->SetUserInitialization(new SHEDetectorConstruction(cfg, &handles));
  runManager->SetUserInitialization(new SHEPhysicsList());
  runManager->SetUserInitialization(new SHEActionInitialization(cfg, &handles, &results));
  runManager->Initialize();

  auto* ui = G4UImanager::GetUIpointer();
  ui->ApplyCommand("/tracking/verbose 0");
  ui->ApplyCommand("/run/verbose 0");
  ui->ApplyCommand("/event/verbose 0");
  ui->ApplyCommand("/process/em/verbose 0");
  ui->ApplyCommand("/process/had/verbose 0");
  // Enable radioactive decay of long-lived calibration nuclides (e.g. 241Am T1/2 = 432.2 y)
  ui->ApplyCommand("/process/had/rdm/thresholdForVeryLongDecayTime 1.0e+60 year");

  runManager->BeamOn(cfg.nEvents);

  // Write CSV directly from Geant4 recorded events
  std::ofstream ofs(cfg.outCsv);
  if (!ofs) {
    std::cerr << "Failed to open output CSV: " << cfg.outCsv << "\n";
    return 1;
  }
  ofs << std::fixed << std::setprecision(5);
  if (cfg.mode == "beam") {
    ofs << "event_id,E_after_Ti_MeV,E_mid_target_MeV,E_exit_target_MeV,E_after_He_MeV,theta_exit_deg,survived\n";
    std::vector<double> eTi, eMid, eExit, eHe, ang;
    int surv = 0;
    for (const auto& r : results.records) {
      ofs << r.eventId << "," << r.v1 << "," << r.v2 << "," << r.v3 << "," << r.v4 << "," << r.v5 << "," << r.flag << "\n";
      if (r.flag) {
        ++surv;
        eTi.push_back(r.v1);
        eMid.push_back(r.v2);
        eExit.push_back(r.v3);
        if (r.v4 > 0.0) eHe.push_back(r.v4);
        ang.push_back(r.v5);
      }
    }
    auto [mTi, sTi] = meanStd(eTi);
    auto [mMid, sMid] = meanStd(eMid);
    auto [mExit, sExit] = meanStd(eExit);
    auto [mHe, sHe] = meanStd(eHe);
    auto [mAng, sAng] = meanStd(ang);
    std::cout << std::fixed << std::setprecision(3)
              << "[SUMMARY beam " << cfg.target << "] N=" << cfg.nEvents << " survived=" << surv
              << " | E0=" << cfg.beamEnergyMeV << " MeV"
              << " | E_after_Ti=" << mTi << "+/-" << sTi << " (dE=" << (cfg.beamEnergyMeV - mTi) << ")"
              << " | E_mid_tgt=" << mMid << "+/-" << sMid
              << " | E_exit_tgt=" << mExit << "+/-" << sExit << " (dE_tgt=" << (mTi - mExit) << ")"
              << " | E_after_He=" << mHe << "+/-" << sHe
              << " | theta_exit=" << mAng << "+/-" << sAng << " deg\n";
  } else if (cfg.mode == "recoil") {
    ofs << "event_id,depth_um,lateral_um,E_dep_Si_MeV,E_init_MeV,track_len_um,stopped_in_dssd\n";
    std::vector<double> depth, lat, edep, einit;
    int stopped = 0;
    for (const auto& r : results.records) {
      ofs << r.eventId << "," << r.v1 << "," << r.v2 << "," << r.v3 << "," << r.v4 << "," << r.v5 << "," << r.flag << "\n";
      if (r.flag) {
        ++stopped;
        depth.push_back(r.v1);
        lat.push_back(r.v2);
        edep.push_back(r.v3);
        einit.push_back(r.v4);
      }
    }
    auto [mD, sD] = meanStd(depth);
    auto [mL, sL] = meanStd(lat);
    auto [mE, sE] = meanStd(edep);
    auto [mI, sI] = meanStd(einit);
    std::cout << std::fixed << std::setprecision(3)
              << "[SUMMARY recoil " << cfg.target << "] N=" << cfg.nEvents << " stopped=" << stopped
              << " | depth=" << mD << "+/-" << sD << " um"
              << " | lateral=" << mL << "+/-" << sL << " um"
              << " | E_init=" << mI << "+/-" << sI << " MeV"
              << " | E_dep_Si=" << mE << "+/-" << sE << " MeV\n";
  } else {
    ofs << "event_id,E_dssd_MeV,E_box_MeV,E_dead_MeV,E_sum_MeV,cos_theta,status\n";
    int nFull = 0, nRecon = 0, nMiss = 0, nHitBox = 0;
    std::vector<double> eFull, eCal;
    for (const auto& r : results.records) {
      ofs << r.eventId << "," << r.v1 << "," << r.v2 << "," << r.v3 << "," << r.v4 << "," << r.v5 << "," << r.flag << "\n";
      if (r.v2 > 0.1) ++nHitBox;
      if (r.flag == 1) { ++nFull; eFull.push_back(r.v1); }
      else if (r.flag == 2) ++nRecon;
      else ++nMiss;
      if (r.v1 > 0.1) eCal.push_back(r.v1);
    }
    double N = std::max(1, cfg.nEvents);
    auto [mF, sF] = meanStd(eFull);
    std::cout << std::fixed << std::setprecision(4)
              << "[SUMMARY " << cfg.mode << "] N=" << cfg.nEvents
              << " | full_peak=" << nFull << " (" << (100.0 * nFull / N) << "%)"
              << " | box_recon=" << nRecon << " (" << (100.0 * nRecon / N) << "%)"
              << " | total_eff=" << (100.0 * (nFull + nRecon) / N) << "%"
              << " | box_hits=" << nHitBox
              << " | missed=" << nMiss
              << " | E_full_mean=" << mF << "+/-" << sF << " MeV\n";
  }

  delete runManager;
  return 0;
}
