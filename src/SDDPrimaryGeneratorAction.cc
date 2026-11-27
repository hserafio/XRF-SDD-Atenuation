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
/// \file SDDPrimaryGeneratorAction.cc
/// \brief Implementation of the SDDPrimaryGeneratorAction class

#include "SDDPrimaryGeneratorAction.hh"
#include "SDDTubeSource.hh"
#include "SDDDetectorConstruction.hh"

#include "G4RunManager.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "G4Exception.hh"
#include "Randomize.hh"

#include <algorithm>
#include <cmath>

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

SDDPrimaryGeneratorAction::SDDPrimaryGeneratorAction(const SDDTubeSource* source)
    : G4VUserPrimaryGeneratorAction(),
      fParticleGun(nullptr),
      fSource(source),
      fDetector(nullptr)
{
    fParticleGun = new G4ParticleGun(1);
    fParticleGun->SetParticleDefinition(G4ParticleTable::GetParticleTable()->FindParticle("gamma"));

    fDetector = static_cast<const SDDDetectorConstruction*>(
        G4RunManager::GetRunManager()->GetUserDetectorConstruction());
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

SDDPrimaryGeneratorAction::~SDDPrimaryGeneratorAction()
{
    delete fParticleGun;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void SDDPrimaryGeneratorAction::GeneratePrimaries(G4Event* anEvent)
{
    if (!fSource || (!fSource->HasSpectrum() && fSource->GetMonoEnergy() <= 0.)) {
        G4Exception("SDDPrimaryGeneratorAction::GeneratePrimaries", "XRFgen001", FatalException,
                    "No spectrum loaded: copy data/ to the working directory (or set XRF_DIR) and use /xrf/source/spectrumFile data/miniX_Ag_30kV.dat");
        return;
    }

    // Beam axis: from the anode to the focal point, at psi from the SDD axis
    G4ThreeVector sourcePos, axis;
    fSource->BeamAxis(fDetector->GetFocalPoint(), fDetector->GetDetectorAxis(), sourcePos, axis);

    // Isotropic direction inside the cone of half angle alpha around the axis
    const G4double cosAlpha = std::cos(fSource->GetHalfAngle());
    const G4double cosTheta = 1. - G4UniformRand()*(1. - cosAlpha);
    const G4double sinTheta = std::sqrt(std::max(0., 1. - cosTheta*cosTheta));
    const G4double phi = twopi*G4UniformRand();
    const G4ThreeVector e1 = axis.orthogonal().unit();
    const G4ThreeVector e2 = axis.cross(e1).unit();
    const G4ThreeVector dir = (cosTheta*axis + sinTheta*(std::cos(phi)*e1 + std::sin(phi)*e2)).unit();

    fParticleGun->SetParticlePosition(sourcePos);
    fParticleGun->SetParticleMomentumDirection(dir);
    fParticleGun->SetParticleEnergy(fSource->SampleEnergy());
    fParticleGun->GeneratePrimaryVertex(anEvent);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
