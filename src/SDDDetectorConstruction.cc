//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
// GEANT4 tag $Name: SDD-01-00
//
// Author: Kunal Kumar (kunal.kumar@ovgu.de)
//
// Citation: Kumar K, Fachet M, Hoeschen C. High-Spatial-Resolution Benchtop X-ray Fluorescence Imaging through Bragg-Diffraction-Based Focusing with Bent Mosaic Graphite Crystals: A Simulation Study. Int J Mol Sci. 2024 Apr 26;25(9):4733. doi: 10.3390/ijms25094733. PMID: 38731956; PMCID: PMC11083219.
//
// DOI: 10.3390/ijms25094733; PMID: 38731956; PMCID: PMC11083219
//
// History:
// -----------
// 15 Nov 2023 - Kunal Kumar:     Created. Built using B1 base example
// 2026        hserafio:         Adapted for the XRF attenuation-curve setup (xray_fluorescence geometry 5)
// -------------------------------------------------------------------
//
/// \file SDDDetectorConstruction.cc
/// \brief Implementation of the SDDDetectorConstruction class
//
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include "SDDDetectorConstruction.hh"

#include "G4RunManager.hh"
#include "G4NistManager.hh"
#include "G4Box.hh"
#include "G4Cons.hh"
#include "G4Orb.hh"
#include "G4Sphere.hh"
#include "G4Trd.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4VisAttributes.hh"
#include "G4SubtractionSolid.hh"
#include "G4Ellipsoid.hh"
#include "G4Tubs.hh"
#include "G4Polycone.hh"
#include "G4PhysicalConstants.hh"
#include "G4UnitsTable.hh"
#include "G4GenericMessenger.hh" // Added for macro commands

#include <algorithm>
#include <cmath>

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

SDDDetectorConstruction::SDDDetectorConstruction(G4bool visualize)
    : G4VUserDetectorConstruction(),
      visBool(false),
      visBoolSpecific(false),
      Fluo_Solution(0),
      fWorld_logic(0),
      fWorld_phys(0),
      fScoringVolume(0),
      fOffsetZ(0.),
      fTargetSolid(nullptr),
      fDetAxis(1.,0.,0.),
      fTargetTilt(0.),
      fTargetLogical(nullptr),  // Initialize new pointer
      fTargetPhysical(nullptr), // Initialize new pointer
      fTopSolid(nullptr),
      fTopLogical(nullptr),
      fTopPhysical(nullptr),
      fTopMaterialName("G4_Ni"),
      fTopThickness(0.),
      fBottomThickness(0.5*mm),
      fSampleNormal(0.,0.,1.),
      fSampleOffset(0.,0.,0.),
      fLayoutReady(false),
      tcx(0),
      tcy(0),
      tcz(0),
      setUnitTrackweight(false),
      sensorThickness(0.),
      pixelDia(0),
      activeDia(0),
      substrateThickness(0),
      botElectrodeHeight(0),
      tecThickness(0),
      headerThickness(0),
      coverHeight(0),
      windowThickness(0),
      studThickness(0),
      extenderThickness(0),
      elecBoxLength(0),
      logicPixel(0),
      sensorY(0),
      sensorX(0),
      nSensorsPerRow(0),
      setupBase_offset(0),
      sampleDia(0),
      samplePz(0)
{
    visBool = visualize;
    visBoolSpecific = false;

    targetPos.resize(3);
    std::fill(targetPos.begin(), targetPos.end(), 0);

    // Define the custom macro directory and commands for the target
    fMessenger = new G4GenericMessenger(this, "/target/", "Target control");
    fMessenger->DeclareMethod("material", &SDDDetectorConstruction::SetTargetMaterial, "Change target material");
    fMessenger->DeclareMethod("position", &SDDDetectorConstruction::SetTargetPosition, "Change target position");
    fMessenger->DeclareMethodWithUnit("thickness", "mm", &SDDDetectorConstruction::SetTargetThickness, "Change target thickness (full, along Z)");
    fMessenger->DeclareMethodWithUnit("tilt", "deg", &SDDDetectorConstruction::SetTargetTilt, "Rotate plate normal away from the SDD axis (0 = SDD looks along the normal)");
    fMessenger->DeclareMethodWithUnit("side", "mm", &SDDDetectorConstruction::SetTargetSide, "Change target side length (X and Y)");

    // Layered sample (Pessanha et al. 2019, Sec. 3): top layer over a substrate.
    // The top surface always sits at the focal point (origin), where the SDD points.
    fSampleMessenger = new G4GenericMessenger(this, "/xrf/sample/", "Two-layer sample");
    fSampleMessenger->DeclareMethod("topMaterial", &SDDDetectorConstruction::SetTopMaterial,
        "Top-layer material (the layer to be measured), e.g. G4_Ni, G4_Au, G4_Cu")
        .SetToBeBroadcasted(false);
    fSampleMessenger->DeclareMethodWithUnit("topThickness", "um", &SDDDetectorConstruction::SetTopThickness,
        "Top-layer thickness (0 = bare substrate, pure standard)")
        .SetToBeBroadcasted(false);
    fSampleMessenger->DeclareMethod("bottomMaterial", &SDDDetectorConstruction::SetTargetMaterial,
        "Substrate material, e.g. G4_Pb, LeadWhite")
        .SetToBeBroadcasted(false);
    fSampleMessenger->DeclareMethodWithUnit("bottomThickness", "um", &SDDDetectorConstruction::SetTargetThickness,
        "Substrate thickness (\"infinite\" for XRF: >= 300 um of Pb)")
        .SetToBeBroadcasted(false);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

SDDDetectorConstruction::~SDDDetectorConstruction()
{
    delete fMessenger;
    delete fSampleMessenger;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume* SDDDetectorConstruction::Construct()
{
    // Get nist material manager
    G4NistManager* nist = G4NistManager::Instance();

    // Option to switch on/off checking of volumes overlaps
    //
    G4bool checkOverlaps = true;

    //
    // World
    //
    G4double world_sizeXY = 600.*mm;
    G4double world_sizeZ  = 0.5*m;
    G4Material* world_mat = nist->FindOrBuildMaterial("G4_AIR");

    G4Box* solidWorld = new G4Box("World",
                                  0.5*world_sizeXY,
                                  0.5*world_sizeXY,
                                  0.5*world_sizeZ);

    fWorld_logic = new G4LogicalVolume(solidWorld,
                                       world_mat,
                                       "World");

    fWorld_phys = new G4PVPlacement(0,
                                    G4ThreeVector(),
                                    fWorld_logic,
                                    "World",
                                    0,
                                    false,
                                    0,
                                    checkOverlaps);


    // SDD detector first: it defines the SDD axis, fDetAxis
    ConstructDetector();

    // Build phantom, fluorescence material and the sample (plate + top layer).
    // Built after the detector and without an overlap check at the initial
    // placement (origin, no rotation), which reported false overlaps with the
    // SDD cover/window/solder. The check runs at the final position.
    PhantomUniform();

    // Orient the plate relative to the (now known) SDD axis
    // and stack the two sample layers with the top surface at the focal point
    fLayoutReady = true;
    ApplyTargetOrientation();
    CheckSampleOverlaps();

    return fWorld_phys;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void SDDDetectorConstruction::PhantomUniform()
{
    // Tissue material
    G4NistManager* nist = G4NistManager::Instance();
    G4Material* materialTissue = nist->FindOrBuildMaterial("G4_TISSUE_SOFT_ICRP");

    // Fluorescence material (kept for the phantom)
    G4double density;
    G4Material* Mo = nist->FindOrBuildMaterial("G4_Mo");
    G4Material* I  = nist->FindOrBuildMaterial("G4_I");
    G4double nistDensity_Mo = Mo->GetDensity();
    G4double nistDensity_I = I->GetDensity();
    G4double nistDensity_phantom = materialTissue->GetDensity();

    G4double fContrastFmassMo = 0.01;
    G4double fContrastFmassI = 0.01;
    G4double fmass_Tissue = 1. - fContrastFmassMo - fContrastFmassI;

    density = fContrastFmassMo * nistDensity_Mo
            + fContrastFmassI * nistDensity_I
            + fmass_Tissue * nistDensity_phantom;

    Fluo_Solution = new G4Material("CONTRAST", density, 3);
    Fluo_Solution->AddMaterial(materialTissue, fmass_Tissue);
    Fluo_Solution->AddMaterial(Mo, fContrastFmassMo);
    Fluo_Solution->AddMaterial(I, fContrastFmassI);

    //
    // Sample (logical volume only; placed in the world is DISABLED below,
    // so the phantom does not obstruct the XRF measurement on the plate)
    //
    sampleDia = 20.*mm;
    samplePz = 70.*mm;
    G4Tubs* solidSample = new G4Tubs("phantom", 0, sampleDia/2, samplePz/2,  0, twopi);
    G4LogicalVolume* logicSample = new G4LogicalVolume(solidSample, materialTissue, "phantom");

    G4Region* sample_Region = new G4Region("phantom");
    sample_Region->AddRootLogicalVolume(logicSample);

    G4double shiftSampleY = 0.*mm;
    fOffsetZ = 0.*mm;
    G4ThreeVector sampleTrans = G4ThreeVector(0.,0.,0.);
    sampleTrans.setZ(fOffsetZ);
    sampleTrans.setY(shiftSampleY);
    sampleTrans.setX(0.);

    G4RotationMatrix rot2 = G4RotationMatrix();
    rot2.rotateX(90.*deg);

    G4Transform3D transform = G4Translate3D(sampleTrans)*G4Rotate3D(rot2);

    // -------------------------------------------------------------------
    // PHANTOM PLACEMENT DISABLED - the tissue cylinder would attenuate
    // the 8 keV Cu K-alpha fluorescence before it reaches the detector.
    // Uncomment the next 7 lines if you want the phantom back in the world.
    // -------------------------------------------------------------------
    // new G4PVPlacement(transform,
    //                   logicSample,
    //                   "phantom",
    //                   fWorld_logic,
    //                   true,
    //                   0,
    //                   true);

    G4VisAttributes* vis  = new G4VisAttributes();
    vis->SetForceWireframe(false);
    vis->SetColour(0.9, 0., 0., 0.9);
    vis->SetForceSolid(true);
    logicSample->SetVisAttributes(vis);

    //
    // Cu-Fe target (99.48 % Cu, 0.52 % Fe by mass), the default substrate.
    // Placed directly in air (world) at the origin, where the detector
    // points, so that the fluorescence can escape and reach the SDD Be window.
    //
    G4Element* elCu = nist->FindOrBuildElement("Cu");
    G4Element* elFe = nist->FindOrBuildElement("Fe");

    G4Material* CuFeAlloy = new G4Material("CuFe_99.48_0.52", 8.94 * g/cm3, 2);
    CuFeAlloy->AddElement(elCu, 99.48 * perCent);
    CuFeAlloy->AddElement(elFe,  0.52 * perCent);

    // Placa plana 20 x 20 x 0.5 mm
    G4double plateSide      = 20. * mm;
    G4double plateThickness =  0.5 * mm;

    G4Box* solidTarget = new G4Box("Target",
                                   plateSide / 2.,
                                   plateSide / 2.,
                                   plateThickness / 2.);

    fTargetSolid = solidTarget;

    // Use class member instead of local pointer
    fTargetLogical = new G4LogicalVolume(solidTarget,
                                         CuFeAlloy,
                                         "Target");

    G4Region* target_Region = new G4Region("Target");
    target_Region->AddRootLogicalVolume(fTargetLogical);

    // Plate placed without rotation at (0,0,0), face normal along +Z;
    // ApplyTargetOrientation() sets the final orientation.
    G4ThreeVector targetTrans(0., 0., 0.);

    G4Transform3D transformTarget = G4Translate3D(targetTrans);   // no rotation

    // Use class member instead of anonymous new G4PVPlacement
    fTargetPhysical = new G4PVPlacement(transformTarget,
                                        fTargetLogical,
                                        "Target",
                                        fWorld_logic,        // daughter of the world (air), not of the phantom
                                        true,
                                        0,
                                        false);   // checked at the final position in CheckSampleOverlaps()

    G4VisAttributes* targetColor = new G4VisAttributes(G4Colour(0., 1., 0., 0.9));
    targetColor->SetForceSolid(true);
    fTargetLogical->SetVisAttributes(targetColor);

    fScoringVolume = fTargetLogical;      // score in the target, not in the phantom

    //
    // Top layer (the layer to be measured) over the "Target" plate (substrate).
    // Same area as the plate; position and rotation of both layers are set in
    // ApplyTargetOrientation() so that the top surface is at the focal point.
    // Thickness 0 => the layer becomes 1 nm of air (equivalent to no layer).
    //
    DefineSampleMaterials();
    fBottomThickness = plateThickness;

    // values set by macro before /run/initialize are applied here
    const G4bool topPresent = (fTopThickness > 0.);
    fTopSolid = new G4Box("TopLayer", plateSide / 2., plateSide / 2.,
                          topPresent ? 0.5 * fTopThickness : 0.5 * nm);
    G4Material* topMat = topPresent ? FindMaterial(fTopMaterialName) : nullptr;
    if (!topMat) topMat = nist->FindOrBuildMaterial("G4_AIR");
    fTopLogical = new G4LogicalVolume(fTopSolid, topMat, "TopLayer");
    target_Region->AddRootLogicalVolume(fTopLogical);
    fTopPhysical = new G4PVPlacement(G4Transform3D(),
                                     fTopLogical,
                                     "TopLayer",
                                     fWorld_logic,
                                     false,
                                     0,
                                     false);   // checked in CheckSampleOverlaps()

    G4VisAttributes* topColor = new G4VisAttributes(G4Colour(1., 0.8, 0., 0.9));
    topColor->SetForceSolid(true);
    fTopLogical->SetVisAttributes(topColor);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void SDDDetectorConstruction::DefineSampleMaterials()
{
    // Lead white (hydrocerussite) 2PbCO3.Pb(OH)2 = Pb3 C2 O8 H2, rho = 6.14 g/cm3
    if (G4Material::GetMaterial("LeadWhite", false)) return;
    G4NistManager* nist = G4NistManager::Instance();
    G4Material* leadWhite = new G4Material("LeadWhite", 6.14 * g/cm3, 4);
    leadWhite->AddElement(nist->FindOrBuildElement("Pb"), 3);
    leadWhite->AddElement(nist->FindOrBuildElement("C"),  2);
    leadWhite->AddElement(nist->FindOrBuildElement("O"),  8);
    leadWhite->AddElement(nist->FindOrBuildElement("H"),  2);
}

G4Material* SDDDetectorConstruction::FindMaterial(const G4String& name) const
{
    // Materials already defined (CuFe_99.48_0.52, LeadWhite, ...) first, then the NIST database
    G4Material* mat = G4Material::GetMaterial(name, false);
    if (!mat) mat = G4NistManager::Instance()->FindOrBuildMaterial(name);
    return mat;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void SDDDetectorConstruction::ConstructDetector()
{
    // Sensor configuration (Amptek XR100 FastSDD)
    sensorThickness = 500*um;                  // Sensor thickness XR100 FastSDD
    pixelDia = 9.44*mm;                         // dia for 70mm2 XR100 FastSDD
    activeDia = 7.11*mm;                        // dia for 40mm2 active area collimated XR100 FastSDD
    substrateThickness = 750.*um;               // Sensor substrate
    botElectrodeHeight = 50.*nm;                // Anode
    tecThickness = 4.5*mm;                      // Thermoelectric cooler
    headerThickness = 1.5*mm;                   // TO-8 header (Kovar)
    coverHeight = 8.636*mm - headerThickness;   // Sensor external cover
    windowThickness = 12.5*um;                  // Beryllium window
    studThickness = 6.096*mm;                   // Lower stud
    extenderThickness = 38.1*mm;                // Sensor extender
    elecBoxLength = 30.94*mm;                   // Electronics box

    // Distance params
    sensorY = 0.*mm;   // Sensor y-position
    sensorX = 0.*mm;   // Sensor x-position

    // A single detector (azimuth 90 deg, beside the sample), with the polar
    // angle below defining its viewing direction.
    G4double azimuthDet = 90.*deg;
    detAngle    = {azimuthDet};
    polarAngle  = {22.5*deg};
    detSensorZ  = {-13.*mm};
    nSensorsPerRow = static_cast<G4int>(detAngle.size());

    G4bool checkOverlaps = true;
    G4NistManager* nist = G4NistManager::Instance();
    G4Material* worldMaterial = nist->FindOrBuildMaterial("G4_AIR");

    //
    // Sensor
    //
    G4Material* sensorMaterial = nist->FindOrBuildMaterial("G4_Si");

    // Create pixel. Should only be nulled in the constructor otherwise no hits !!
    G4Tubs* solidPixel = new G4Tubs("Pixel",
                                    0.,
                                    pixelDia/2.,
                                    sensorThickness/2.,
                                    0.,
                                    twopi
                                    );

    logicPixel = new G4LogicalVolume(solidPixel,
                                     sensorMaterial,
                                     "Pixel"
                                     );

    G4Region* Pixel_Region = new G4Region("Pixel");
    Pixel_Region->AddRootLogicalVolume(logicPixel);

    //
    // ANODE Amptek
    //
    G4Tubs* solidAnode = new G4Tubs("Anode",
                                    0.,
                                    activeDia/2.,
                                    botElectrodeHeight/2.,
                                    0.,
                                    twopi
                                    );

    G4Material* anodeMaterial = nist->FindOrBuildMaterial("G4_Al");

    G4LogicalVolume* logicAnode = new G4LogicalVolume(solidAnode,
                                                      anodeMaterial,
                                                      "Anode"
                                                      );

    //
    // Sensor mother volume. Mother needs to be nulled here !!
    //
    G4Tubs* solidSensorMother = new G4Tubs("SensorMother",
                                           0.,
                                           pixelDia/2.,
                                           sensorThickness/2.,
                                           0.,
                                           twopi
                                           );

    G4LogicalVolume* logicSensorMother = new G4LogicalVolume(solidSensorMother,
                                                             worldMaterial,
                                                             "SensorMother"
                                                             );

    //
    // MULTILAYER COLLIMATOR SDD
    //
    G4double pz_MLCmother = 100.*um + 35.*um + 15.*um + 75.*um;
    G4Tubs* solidMLCmother = new G4Tubs("MLC",
                                        0.,
                                        (pixelDia + 0.5*mm)/2.,
                                        pz_MLCmother/2.,
                                        0.,
                                        twopi
                                        );

    G4LogicalVolume* logicMLCmother = new G4LogicalVolume(solidMLCmother,
                                                          worldMaterial,
                                                          "MLC"
                                                          );

    // W
    G4Tubs* solidMLCW = new G4Tubs("MLC_W",
                                   7.11*mm/2.,
                                   (pixelDia + 0.5*mm)/2.,
                                   100.*um/2.,
                                   0.,
                                   twopi
                                   );

    G4Material* materialMLCW = nist->FindOrBuildMaterial("G4_W");
    G4LogicalVolume* logicMLCW = new G4LogicalVolume(solidMLCW,
                                                     materialMLCW,
                                                     "MLC_W"
                                                     );

    // Cr
    G4Tubs* solidMLCCr = new G4Tubs("MLC_Cr",
                                    7.11*mm/2.,
                                    (pixelDia + 0.5*mm)/2.,
                                    35.*um/2.,
                                    0.,
                                    twopi
                                    );

    G4Material* materialMLCCr = nist->FindOrBuildMaterial("G4_Cr");
    G4LogicalVolume* logicMLCCr = new G4LogicalVolume(solidMLCCr,
                                                      materialMLCCr,
                                                      "MLC_W"
                                                      );

    // Ti
    G4Tubs* solidMLCTi = new G4Tubs("MLC_Ti",
                                    7.11*mm/2.,
                                    (pixelDia + 0.5*mm)/2.,
                                    15.*um/2.,
                                    0.,
                                    twopi
                                    );

    G4Material* materialMLCTi = nist->FindOrBuildMaterial("G4_Ti");
    G4LogicalVolume* logicMLCTi = new G4LogicalVolume(solidMLCTi,
                                                      materialMLCTi,
                                                      "MLC_Ti"
                                                      );

    // Al
    G4Tubs* solidMLCAl = new G4Tubs("MLC_Al",
                                    7.11*mm/2.,
                                    (pixelDia + 0.5*mm)/2.,
                                    75.*um/2.,
                                    0.,
                                    twopi
                                    );

    G4Material* materialMLCAl = nist->FindOrBuildMaterial("G4_Al");
    G4LogicalVolume* logicMLCAl = new G4LogicalVolume(solidMLCAl,
                                                      materialMLCAl,
                                                      "MLC_Al"
                                                      );


    //
    // Anode mother volume. Mother needs to be nulled here !!
    //
    G4Tubs* solidElectrodeMother = new G4Tubs("AnodeMother",
                                              0.,
                                              pixelDia/2.,
                                              botElectrodeHeight/2.,
                                              0.,
                                              twopi
                                              );

    G4LogicalVolume* logicAnodeMother = new G4LogicalVolume(solidElectrodeMother,
                                                            worldMaterial,
                                                            "AnodeMother"
                                                            );

    //
    // SUBSTRATE Amptek XR100
    //
    G4Tubs* solidSubstrate = new G4Tubs("ChipSubstrate",
                                        0.,
                                        (pixelDia + 2.*mm)/2.,
                                        substrateThickness/2.,
                                        0.,
                                        twopi
                                        );

    G4Material* substrateMaterial = nist->FindOrBuildMaterial("G4_ALUMINUM_OXIDE");
    G4LogicalVolume* substrateChip = new G4LogicalVolume(solidSubstrate,
                                                         substrateMaterial,
                                                         "ChipSubstrate");

    //
    // THERMOELECTRIC COOLER Amptek XR100
    //

    // Si columns as a box
    G4Box* solidTECcolumn = new G4Box("columnTEC",
                                      (pixelDia - 2.*mm)/2.,
                                      (pixelDia - 2.*mm)/2.,
                                      tecThickness/2.
                                      );

    G4Material* tecColumnMaterial = nist->FindOrBuildMaterial("G4_Si");
    G4LogicalVolume* logicTECcolumn = new G4LogicalVolume(solidTECcolumn,
                                                          tecColumnMaterial,
                                                          "columnTEC");

    // Tin-Antimony solder as plate inside mother (columnTEC)
    G4Box* solidTECsolder = new G4Box("solderTEC",
                                      6.*mm/2.,
                                      6.*mm/2.,
                                      0.001*mm/2.
                                      );

    G4LogicalVolume* logicTECsolder = new G4LogicalVolume(solidTECsolder,
                                                          worldMaterial,
                                                          "solderTEC");


    //
    // HEADER KOVAR Amptek XR100
    //
    G4Tubs* solidHeader = new G4Tubs("header", 0., 15.24*mm/2., headerThickness/2., 0, twopi);

    G4Element* elC = new G4Element("Carbon", "C", 6, 12.01*g/mole);
    G4Element* elSi = new G4Element("Silicon", "Si", 14, 28.0855*g/mole);
    G4Element* elMn = new G4Element("Manganese", "Mn", 25, 54.938044*g/mole);
    G4Element* elFe = new G4Element("Iron", "Fe", 26, 55.845*g/mole);
    G4Element* elCo = new G4Element("Cobalt", "Co", 27, 58.933195*g/mole);
    G4Element* elNi = new G4Element("Nickel", "Ni", 28, 58.6934*g/mole);
    G4double densityKovar = 8.36*g/cm3;
    G4Material* headerMaterial = new G4Material("Kovar", densityKovar, 6);
    headerMaterial->AddElement(elC, 0.01*perCent);
    headerMaterial->AddElement(elSi, 0.2*perCent);
    headerMaterial->AddElement(elMn, 0.3*perCent);
    headerMaterial->AddElement(elFe, 53.49*perCent);
    headerMaterial->AddElement(elCo, 17.*perCent);
    headerMaterial->AddElement(elNi, 29.*perCent);

    G4LogicalVolume* logicHeader = new G4LogicalVolume(solidHeader,
                                                       headerMaterial,
                                                       "header");

    //
    // COVER Amptek XR100
    //
    G4Tubs* solidCoverBase = new G4Tubs("coverBase", 0., 13.97*mm/2., coverHeight/2., 0, twopi);
    G4Tubs* solidCoverS1 = new G4Tubs("coverS1", 0., 13.47*mm/2., coverHeight/2., 0, twopi);
    G4Tubs* solidCoverS2 = new G4Tubs("coverS2", 0., 9.0*mm/2., coverHeight/2., 0, twopi);

    G4SubtractionSolid* solidCoverSub1= new G4SubtractionSolid("cover", solidCoverBase, solidCoverS1, 0 , G4ThreeVector(0,0,-0.25*mm));
    G4SubtractionSolid* solidCover= new G4SubtractionSolid("cover", solidCoverSub1, solidCoverS2, 0 , G4ThreeVector(0,0,coverHeight/2.));

    G4Material* coverMaterial = nist->FindOrBuildMaterial("G4_Ni");

    G4LogicalVolume* logicCover = new G4LogicalVolume(solidCover,
                                                      coverMaterial,
                                                      "cover");

    //
    // Be WINDOW Amptek XR100
    //
    G4Tubs* solidWindow = new G4Tubs("window", 0., 9.5*mm/2., windowThickness/2., 0, twopi);

    G4Material* windowMaterial = nist->FindOrBuildMaterial("G4_Be");

    G4LogicalVolume* logicWindow = new G4LogicalVolume(solidWindow,
                                                       windowMaterial,
                                                       "window");

    //
    // SOLDER Be WINDOW Amptek XR100
    //
    G4Tubs* solidSolder = new G4Tubs("solder", 9.5*mm/2., 10.2*mm/2., windowThickness/2., 0, twopi);

    G4Material* solderMaterial = nist->FindOrBuildMaterial("G4_Sn");

    G4LogicalVolume* logicSolder = new G4LogicalVolume(solidSolder,
                                                       solderMaterial,
                                                       "solder");

    //
    // MOUNTING STUD Amptek XR100
    //
    G4Tubs* solidStud = new G4Tubs("stud", 0., 2.845*mm/2., studThickness/2., 0, twopi);

    G4Element* elP = new G4Element("Phosphorus", "P", 15, 30.973762*g/mole);
    G4Element* elS = new G4Element("Sulfer", "S", 16, 32.065*g/mole);
    G4Element* elCr = new G4Element("Chromium", "Cr", 24, 51.9961*g/mole);
    G4double densityStud = 8.0*g/cm3;
    G4Material* studMaterial = new G4Material("studMaterial", densityStud, 8);
    studMaterial->AddElement(elC, 0.04*perCent);
    studMaterial->AddElement(elSi, 0.5*perCent);
    studMaterial->AddElement(elP, 0.02*perCent);
    studMaterial->AddElement(elS, 0.02*perCent);
    studMaterial->AddElement(elCr, 19.*perCent);
    studMaterial->AddElement(elMn, 1.*perCent);
    studMaterial->AddElement(elFe, 70.16*perCent);
    studMaterial->AddElement(elNi, 9.26*perCent);

    G4LogicalVolume* logicStud= new G4LogicalVolume(solidStud,
                                                    studMaterial,
                                                    "stud");

    //
    // EXTENDER TUBE Amptek XR100
    //
    G4Tubs* solidExtendM = new G4Tubs("ExtenderMain", 0., 17.8*mm/2., extenderThickness/2., 0, twopi);
    G4Tubs* solidExtendS = new G4Tubs("ExtenderMain", 0., 2.845*mm/2., extenderThickness/1.5, 0, twopi);
    G4SubtractionSolid* solidExtend= new G4SubtractionSolid("Extender", solidExtendM, solidExtendS, 0 , G4ThreeVector(0,0,0));

    G4Material* extender_mat = nist->FindOrBuildMaterial("G4_Al");
    G4LogicalVolume* logicExtend= new G4LogicalVolume(solidExtend,
                                                      extender_mat,
                                                      "Extender");

    G4double pX_ElecBox = 8.79*mm;
    G4Box* solidElecBox = new G4Box("ElecBox",
                                    pX_ElecBox/2.,
                                    25.4*mm/2.,
                                    elecBoxLength/2.
                                    );

    G4Material* ElecBox_mat = nist->FindOrBuildMaterial("G4_Al");
    G4LogicalVolume* logicElecBox = new G4LogicalVolume(solidElecBox,
                                                        ElecBox_mat,
                                                        "ElecBox");


    //
    // Physical volumes
    //

    // Pixels
    G4ThreeVector shiftPixels = G4ThreeVector(0.,0.,0.);
    G4Transform3D transformPixel = G4Translate3D(shiftPixels);

    new G4PVPlacement(transformPixel,
                      logicPixel,
                      "Pixel",
                      logicSensorMother,
                      false,
                      0,
                      checkOverlaps
                      );

    // MLC
    G4ThreeVector shiftMLCAl = G4ThreeVector(0.,0.,0.);
    shiftMLCAl.setZ(-pz_MLCmother/2 + 75.*um/2);
    G4Transform3D transformMLCAl = G4Translate3D(shiftMLCAl);

    new G4PVPlacement(transformMLCAl,
                      logicMLCAl,
                      "MLC_Al",
                      logicMLCmother,
                      false,
                      0,
                      checkOverlaps
                      );

    G4ThreeVector shiftMLCTi = G4ThreeVector(0.,0.,0.);
    shiftMLCTi.setZ(75.*um/2 + 15.*um/2);
    G4Transform3D transformMLCTi = transformMLCAl*G4Translate3D(shiftMLCTi);

    new G4PVPlacement(transformMLCTi,
                      logicMLCTi,
                      "MLC_Ti",
                      logicMLCmother,
                      false,
                      0,
                      checkOverlaps
                      );

    G4ThreeVector shiftMLCCr = G4ThreeVector(0.,0.,0.);
    shiftMLCCr.setZ(15.*um/2 + 35.*um/2);
    G4Transform3D transformMLCCr = transformMLCTi*G4Translate3D(shiftMLCCr);

    new G4PVPlacement(transformMLCCr,
                      logicMLCCr,
                      "MLC_Cr",
                      logicMLCmother,
                      false,
                      0,
                      checkOverlaps
                      );

    G4ThreeVector shiftMLCW = G4ThreeVector(0.,0.,0.);
    shiftMLCW.setZ(35.*um/2 + 100.*um/2);
    G4Transform3D transformMLCW = transformMLCCr*G4Translate3D(shiftMLCW);

    new G4PVPlacement(transformMLCW,
                      logicMLCW,
                      "MLC_W",
                      logicMLCmother,
                      false,
                      0,
                      checkOverlaps
                      );


    // Anode
    G4ThreeVector shiftAnode = G4ThreeVector(0.,0.,0.);
    G4Transform3D transformAnode = G4Translate3D(shiftAnode);

    new G4PVPlacement(transformAnode,
                      logicAnode,
                      "Anode",
                      logicAnodeMother,
                      true,
                      0,
                      checkOverlaps
                      );

    // solder in TEC
    new G4PVPlacement(0,
                      G4ThreeVector(),
                      logicTECsolder,
                      "solderTEC",
                      logicTECcolumn,
                      true,
                      0,
                      checkOverlaps);

    G4ThreeVector phantomTrans = G4ThreeVector(0.,0.,0.);
    phantomTrans.setZ(fOffsetZ);
    G4int sensorCpy = 0;

    for(G4int sensorNumber=0; sensorNumber<nSensorsPerRow; sensorNumber++)
    {
        G4RotationMatrix rot2 = G4RotationMatrix();
        rot2.rotateY(detAngle.at(sensorNumber));

        G4RotationMatrix rot3 = G4RotationMatrix();
        rot3.rotateX(polarAngle.at(sensorNumber));

        G4ThreeVector sensorTrans = G4ThreeVector(0.,0.,0.);
        sensorTrans.setZ(detSensorZ.at(sensorNumber));

        G4Transform3D transformSensor = G4Translate3D(phantomTrans)*G4Rotate3D(rot2)*G4Rotate3D(rot3)*G4Translate3D(sensorTrans);

        if (sensorNumber == 0)   // viewing axis = local +z of the sensor, in world frame
            fDetAxis = transformSensor.getRotation() * G4ThreeVector(0.,0.,1.);

        new G4PVPlacement(transformSensor,
                          logicSensorMother,
                          "SensorMother",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps
                          );

        // Bottom electrode
        G4ThreeVector translateAnodeMother = G4ThreeVector(0.,0.,0.);
        translateAnodeMother.setZ(-(sensorThickness/2.0 + botElectrodeHeight/2.0));

        G4Transform3D transformAnodeMother = transformSensor*G4Translate3D(translateAnodeMother);

        new G4PVPlacement(transformAnodeMother,
                          logicAnodeMother,
                          "AnodeMother",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps
                          );

        // MLC
        G4ThreeVector translateMLCmother = G4ThreeVector(0.,0.,0.);
        translateMLCmother.setZ(sensorThickness/2.0 + pz_MLCmother/2.);

        G4Transform3D transformMLCmother = transformSensor*G4Translate3D(translateMLCmother);

        new G4PVPlacement(transformMLCmother,
                          logicMLCmother,
                          "MLCmother",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps
                          );

        // Substrate
        G4ThreeVector substrateTranslation = G4ThreeVector(0.,0.,0.);
        substrateTranslation.setZ(- sensorThickness/2.0 - botElectrodeHeight - substrateThickness/2.0);

        G4Transform3D transformSubstrate = transformSensor*G4Translate3D(substrateTranslation);

        new G4PVPlacement(transformSubstrate,
                          substrateChip,
                          "ChipSubstrate",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps);

        // TEC column
        G4ThreeVector translationTECcolumn = G4ThreeVector(0.,0.,0.);
        translationTECcolumn.setZ(- sensorThickness/2.0 - botElectrodeHeight - substrateThickness - tecThickness/2.0);

        G4Transform3D transformTECcolumn = transformSensor*G4Translate3D(translationTECcolumn);

        new G4PVPlacement(transformTECcolumn,
                          logicTECcolumn,
                          "columnTEC",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps);

        // Header
        G4ThreeVector translationHeader = G4ThreeVector(0.,0.,0.);
        translationHeader.setZ(- sensorThickness/2.0 - botElectrodeHeight - substrateThickness - tecThickness - headerThickness/2.0);

        G4Transform3D transformHeader = transformSensor*G4Translate3D(translationHeader);

        new G4PVPlacement(transformHeader,
                          logicHeader,
                          "header",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps);

        // Cover
        G4ThreeVector translationCover = G4ThreeVector(0.,0.,0.);
        translationCover.setZ(- sensorThickness/2.0 - botElectrodeHeight - substrateThickness - tecThickness + coverHeight/2.0);

        G4Transform3D transformCover = transformSensor*G4Translate3D(translationCover);

        new G4PVPlacement(transformCover,
                          logicCover,
                          "cover",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps);

        // Window
        G4ThreeVector translationWin = G4ThreeVector(0.,0.,0.);
        translationWin.setZ(- sensorThickness/2.0 - botElectrodeHeight - substrateThickness - tecThickness + coverHeight - 0.25*mm + windowThickness/2.0);

        G4Transform3D transformWin = transformSensor*G4Translate3D(translationWin);

        new G4PVPlacement(transformWin,
                          logicWindow,
                          "window",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps);

        // Solder
        new G4PVPlacement(transformWin,
                          logicSolder,
                          "solder",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps);

        // Stud
        G4ThreeVector translationStud = G4ThreeVector(0.,0.,0.);
        translationStud.setZ(- sensorThickness/2.0 - botElectrodeHeight - substrateThickness - tecThickness - headerThickness - studThickness/2.0);

        G4Transform3D transformStud = transformSensor*G4Translate3D(translationStud);

        new G4PVPlacement(transformStud,
                          logicStud,
                          "stud",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps);

        // EXTENDER
        G4ThreeVector translationExtender = G4ThreeVector(0.,0.,0.);
        translationExtender.setZ(- sensorThickness/2.0 - botElectrodeHeight - substrateThickness - tecThickness - headerThickness - extenderThickness/2.0);

        G4Transform3D transformExtender= transformSensor*G4Translate3D(translationExtender);

        new G4PVPlacement(transformExtender,
                          logicExtend,
                          "Extender",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps);

        // ELECTRONIC BOX
        G4ThreeVector translationElecBox = G4ThreeVector(0.,0.,0.);
        translationElecBox.setZ(- sensorThickness/2.0 - botElectrodeHeight - substrateThickness - tecThickness - headerThickness - extenderThickness - elecBoxLength/2.0);

        G4Transform3D transformElecBox = transformSensor*G4Translate3D(translationElecBox);

        new G4PVPlacement(transformElecBox,
                          logicElecBox,
                          "ElecBox",
                          fWorld_logic,
                          false,
                          sensorCpy,
                          checkOverlaps);

        sensorCpy++;
    }

    if (visBool)
    {
        G4VisAttributes* coverColor = new G4VisAttributes(G4Colour(1., 0., 1., 0.1));
        coverColor->SetForceSolid(true);
        logicCover->SetVisAttributes(coverColor);

        G4VisAttributes* extenderColor = new G4VisAttributes(G4Colour(1., 1., 1., 1));
        extenderColor->SetForceSolid(true);
        logicExtend->SetVisAttributes(extenderColor);
        logicElecBox->SetVisAttributes(extenderColor);
    }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include "G4SDManager.hh"
#include "SDDDetectorSD.hh"

void SDDDetectorConstruction::ConstructSDandField()
{
    G4SDManager* SDman = G4SDManager::GetSDMpointer();
    SDDDetectorSD* SD = new SDDDetectorSD("/SDsdd", this);
    SDman->AddNewDetector(SD);
    logicPixel->SetSensitiveDetector(SD);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

// Macro commands for the target (= bottom layer / substrate)
void SDDDetectorConstruction::SetTargetMaterial(G4String materialName) {
    G4Material* mat = FindMaterial(materialName);
    if (mat && fTargetLogical) {
        fTargetLogical->SetMaterial(mat);
        G4RunManager::GetRunManager()->PhysicsHasBeenModified();
        G4cout << "Substrate (Target) material = " << materialName << G4endl;
    } else {
        G4cerr << "Error: Material " << materialName << " not found or target uninitialized!" << G4endl;
    }
}

// Offset of the sample (both layers together) from the focal point.
// (0,0,0) = top surface exactly where the SDD and the tube point.
void SDDDetectorConstruction::SetTargetPosition(G4ThreeVector pos) {
    fSampleOffset = pos;
    ApplyTargetOrientation();
    CheckSampleOverlaps();
    G4RunManager::GetRunManager()->GeometryHasBeenModified();
    G4cout << "Sample offset from focal point = " << G4BestUnit(pos, "Length") << G4endl;
}

// Substrate thickness (along the plate normal)
void SDDDetectorConstruction::SetTargetThickness(G4double thickness) {
    if (fTargetSolid && thickness > 0.) {
        fBottomThickness = thickness;
        fTargetSolid->SetZHalfLength(thickness/2.);
        ApplyTargetOrientation();          // recompute the position of both layers
        CheckSampleOverlaps();
        G4RunManager::GetRunManager()->GeometryHasBeenModified();
        G4cout << "Substrate (Target) thickness = " << G4BestUnit(thickness, "Length") << G4endl;
    } else {
        G4cerr << "Error: invalid target thickness or target uninitialized!" << G4endl;
    }
}

// Side length (X and Y) of both layers
void SDDDetectorConstruction::SetTargetSide(G4double side) {
    if (fTargetSolid && side > 0.) {
        fTargetSolid->SetXHalfLength(side/2.);
        fTargetSolid->SetYHalfLength(side/2.);
        if (fTopSolid) {
            fTopSolid->SetXHalfLength(side/2.);
            fTopSolid->SetYHalfLength(side/2.);
        }
        CheckSampleOverlaps();
        G4RunManager::GetRunManager()->GeometryHasBeenModified();
        G4cout << "Target side set to " << G4BestUnit(side, "Length") << G4endl;
    } else {
        G4cerr << "Error: invalid target side or target uninitialized!" << G4endl;
    }
}

// Top layer: material
void SDDDetectorConstruction::SetTopMaterial(G4String materialName) {
    G4Material* mat = FindMaterial(materialName);
    if (!mat) {
        G4cerr << "Error: Material " << materialName << " not found!" << G4endl;
        return;
    }
    fTopMaterialName = materialName;
    G4cout << "Top-layer material = " << materialName << G4endl;
    if (fTopSolid) SetTopThickness(fTopThickness);   // re-apply (thickness 0 keeps air)
}

// Top layer: thickness (0 = no layer -> 1 nm of air)
void SDDDetectorConstruction::SetTopThickness(G4double thickness) {
    if (thickness < 0.) {
        G4cerr << "Error: invalid top-layer thickness " << G4BestUnit(thickness, "Length") << G4endl;
        return;
    }
    fTopThickness = thickness;
    if (!fTopSolid) {   // before /run/initialize: store it, Construct() applies it
        G4cout << "Top-layer thickness " << G4BestUnit(thickness, "Length")
               << " (applied when the geometry is built)" << G4endl;
        return;
    }
    const G4bool present = (thickness > 0.);
    G4Material* mat = present ? FindMaterial(fTopMaterialName)
                              : G4NistManager::Instance()->FindOrBuildMaterial("G4_AIR");
    fTopLogical->SetMaterial(mat);
    fTopSolid->SetZHalfLength(present ? thickness/2. : 0.5*nm);
    ApplyTargetOrientation();
    CheckSampleOverlaps();
    G4RunManager::GetRunManager()->GeometryHasBeenModified();
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
    G4cout << "Top layer: " << (present ? fTopMaterialName : G4String("(none)"))
           << ", thickness = " << thickness/um << " um" << G4endl;
}

// Plate normal = direction from target centre to the SDD (-fDetAxis), rotated by fTargetTilt about Z.
// tilt = 0  -> SDD looks along the plate normal (best take-off geometry for the fluorescence).
// The two layers are stacked along -n, with the top surface of the top layer
// at the focal point (plus the optional /target/position offset):
//   top layer: from 0 to -tTop          (centre at -n*tTop/2)
//   substrate: from -tTop to -tTop-tBot (centre at -n*(tTop + tBot/2))
void SDDDetectorConstruction::ApplyTargetOrientation() {
    if (!fTargetPhysical || !fLayoutReady) return;
    G4ThreeVector n = -fDetAxis;
    n.rotateZ(fTargetTilt);
    n = n.unit();
    fSampleNormal = n;
    G4RotationMatrix active;              // takes local +z (box normal) to n
    active.rotateY(n.theta());
    active.rotateZ(n.phi());
    // G4PVPlacement stores the frame (passive) rotation = inverse
    fTargetPhysical->SetRotation(new G4RotationMatrix(active.inverse()));

    const G4double tTop = fTopSolid ? 2.*fTopSolid->GetZHalfLength() : 0.;
    const G4double tBot = 2.*fTargetSolid->GetZHalfLength();
    const G4ThreeVector surface = GetFocalPoint() + fSampleOffset;
    fTargetPhysical->SetTranslation(surface - n*(tTop + 0.5*tBot));
    if (fTopPhysical) {
        fTopPhysical->SetRotation(new G4RotationMatrix(active.inverse()));
        fTopPhysical->SetTranslation(surface - n*(0.5*tTop));
    }
    G4cout << "Target normal = " << n << "  (SDD axis = " << fDetAxis << ")"
           << "  angle(normal, SDD) = " << std::acos(std::min(1., n.dot(-fDetAxis)))/deg << " deg"
           << G4endl;
}

void SDDDetectorConstruction::SetTargetTilt(G4double tilt) {
    fTargetTilt = tilt;
    ApplyTargetOrientation();
    CheckSampleOverlaps();
    G4RunManager::GetRunManager()->GeometryHasBeenModified();
}

// Overlap check of both layers against each other and the detector
void SDDDetectorConstruction::CheckSampleOverlaps() {
    if (!fLayoutReady) return;
    G4bool bad = false;
    if (fTargetPhysical) bad |= fTargetPhysical->CheckOverlaps(2000, 0., true);
    if (fTopPhysical && fTopThickness > 0.) bad |= fTopPhysical->CheckOverlaps(2000, 0., true);
    if (bad)
        G4Exception("SDDDetectorConstruction::CheckSampleOverlaps", "XRFsample001", JustWarning,
                    "Overlap detected in the sample layers (see the messages above).");
}
