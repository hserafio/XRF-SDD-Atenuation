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
/// \file SDDDetectorConstruction.hh
/// \brief Definition of the SDDDetectorConstruction class

#ifndef SDDDetectorConstruction_h
#define SDDDetectorConstruction_h 1

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"
#include "G4GenericMessenger.hh"
#include "G4ThreeVector.hh"

#include <set>
#include <vector>

class G4VPhysicalVolume;
class G4LogicalVolume;
class G4Box;
class G4Material;

/// Detector construction class to define materials and geometry.

class SDDDetectorConstruction : public G4VUserDetectorConstruction
{
public:
    SDDDetectorConstruction(G4bool visualize);
    virtual ~SDDDetectorConstruction();

    virtual G4VPhysicalVolume* Construct();
    void ConstructSDandField();

    G4LogicalVolume* GetScoringVolume() const { return fScoringVolume; }
    G4bool GetVisBool() const { return visBool; }
    G4bool GetVisBoolSpecific() const { return visBoolSpecific; }
    G4double GetfOffsetZ() const { return fOffsetZ; }

    std::vector<G4double> GetTargetPos() const { return targetPos; }

    // Detector
    G4bool GetSetUnitTrackWeight() const {return setUnitTrackweight;}
    G4double GetPixelSize() const {return pixelDia;}
    G4double GetSensorThickness() const {return sensorThickness;}
    G4int GetNbSensors() const {return nSensorsPerRow;}

    // Bottom layer (substrate) = the original "Target" plate
    void SetTargetMaterial(G4String materialName); // /target/material  == /xrf/sample/bottomMaterial
    void SetTargetPosition(G4ThreeVector pos);     // /target/position  : sample offset from the focal point
    void SetTargetThickness(G4double thickness);   // /target/thickness == /xrf/sample/bottomThickness
    void SetTargetSide(G4double side);             // /target/side       <value> <unit>  (both layers)
    void SetTargetTilt(G4double tilt);             // /target/tilt       <value> <unit>
    // Top layer (the layer to be measured, e.g. a Ni foil)
    void SetTopMaterial(G4String materialName);    // /xrf/sample/topMaterial
    void SetTopThickness(G4double thickness);      // /xrf/sample/topThickness (0 = no layer)

    G4ThreeVector GetDetectorAxis() const { return fDetAxis; }
    // Point where the SDD and the tube aim = sample surface
    G4ThreeVector GetFocalPoint() const { return G4ThreeVector(0., 0., 0.); }
    G4ThreeVector GetSampleNormal() const { return fSampleNormal; }
    G4double GetTopThickness() const { return fTopThickness; }
    G4double GetBottomThickness() const { return fBottomThickness; }

private:
    G4GenericMessenger* fMessenger;
    G4GenericMessenger* fSampleMessenger;  // /xrf/sample/
    G4Box* fTargetSolid;               // kept so thickness/side can be changed from macro
    G4LogicalVolume* fTargetLogical;
    G4VPhysicalVolume* fTargetPhysical;
    G4ThreeVector fDetAxis;            // SDD viewing direction (world frame), filled in ConstructDetector()
    G4double fTargetTilt;              // angle of the plate normal away from the detector axis (about Z)
    void ApplyTargetOrientation();     // plate normal = -fDetAxis rotated by fTargetTilt about Z
                                       // and places both layers (surface at the focal point)

    // Top layer
    G4Box* fTopSolid;
    G4LogicalVolume* fTopLogical;
    G4VPhysicalVolume* fTopPhysical;
    G4String fTopMaterialName;         // requested material (used when thickness > 0)
    G4double fTopThickness;            // requested thickness (may be 0)
    G4double fBottomThickness;
    G4ThreeVector fSampleNormal;       // outward sample normal (towards the SDD)
    G4ThreeVector fSampleOffset;       // /target/position
    G4bool fLayoutReady;

    G4Material* FindMaterial(const G4String& name) const;
    void DefineSampleMaterials();      // LeadWhite = 2PbCO3.Pb(OH)2
    void CheckSampleOverlaps();

protected:
    void PhantomUniform(); // Uniform phantom containing sample material
    void ConstructDetector();

protected:
    G4bool visBool;
    G4bool visBoolSpecific;
    G4Material* Fluo_Solution;

    G4LogicalVolume* fWorld_logic;
    G4VPhysicalVolume* fWorld_phys;

    G4LogicalVolume*  fScoringVolume;

    G4double fOffsetZ;

    //
    // Target sphere
    //
    G4int tcx;
    G4int tcy;
    G4int tcz;
    std::vector<G4double> targetPos;

    //
    // Detector
    //

    // Track weight
    G4bool setUnitTrackweight;

    // Sensor configuration (Amptek XR100 FastSDD)
    G4double sensorThickness;
    G4double pixelDia;
    G4double activeDia;
    G4double substrateThickness;
    G4double botElectrodeHeight;
    G4double tecThickness;
    G4double headerThickness;
    G4double coverHeight;
    G4double windowThickness;
    G4double studThickness;
    G4double extenderThickness;
    G4double elecBoxLength;

    // Sensor
    G4LogicalVolume* logicPixel;
    G4double sensorY;
    G4double sensorX;

    std::vector<G4double> polarAngle;
    std::vector<G4double> detAngle;
    std::vector<G4double> detSensorZ;
    G4int nSensorsPerRow;
    G4double setupBase_offset;

    G4double sampleDia;
    G4double samplePz;
};

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#endif

