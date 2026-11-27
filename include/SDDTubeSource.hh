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
/// \file SDDTubeSource.hh
/// \brief Definition of the SDDTubeSource class
//
// Author: hserafio (2026)
//
// Part of the xray_fluorescence + SDD-Spectrometer-Simulation (K. Kumar)
// project, geometry 5. See README.md for credits.
//
// -------------------------------------------------------------------

#ifndef SDDTubeSource_h
#define SDDTubeSource_h 1

#include "globals.hh"
#include "G4ThreeVector.hh"

#include <vector>

class G4GenericMessenger;

/// X-ray source of an Amptek Mini-X tube (Ag anode) for the XRF setup.
///
/// Geometry: point source (anode focal spot) at a distance D from the focal
/// point of the sample. The tube axis makes an angle psi with the SDD axis,
/// in the XY plane where the SDD is mounted. The beam is a cone of half
/// opening angle alpha aimed at the focal point, with alpha derived from the
/// requested spot diameter: tan(alpha) = (spot/2) / D (similar to the
/// knife-edge measurement of Pessanha et al. 2019, Sec. 2.2).
///
/// Spectrum: table read from a text file, with continuum nodes
/// "<E_keV> <dN/dE>" (linearly interpolated) and discrete lines
/// "line <E_keV> <N>". The default file data/miniX_Ag_30kV.dat is produced by
/// scripts/calibrar_espectro_miniX_Ag.py (model fitted to the Amptek 50 kV
/// curve and extrapolated to 30 kV). A measured spectrum can be used as well.
///
/// A single instance is created on the master thread by
/// SDDActionInitialization and read by the SDDPrimaryGeneratorAction of every
/// thread (read-only during a run). The /xrf/source/ commands change it
/// between runs:
///
///   /xrf/source/spectrumFile    <file>        tube spectrum (also searched in
///                                             $XRF_DIR/, ../ and ../../)
///   /xrf/source/distance        <value> <unit> anode to focal point (50 mm)
///   /xrf/source/angleToDetector <value> <unit> tube axis to SDD axis (45 deg)
///   /xrf/source/spotSize        <value> <unit> spot diameter (1.3 mm)
///   /xrf/source/halfAngle       <value> <unit> cone half angle (sets the spot)
///   /xrf/source/monoEnergy      <value> <unit> > 0: monoenergetic test beam
///   /xrf/source/print                          print the configuration

class SDDTubeSource
{
  public:
    SDDTubeSource();
    ~SDDTubeSource();

    // Spectrum
    G4bool LoadSpectrum(const G4String& fileName);      // false on failure
    static G4String ResolvePath(const G4String& name);  // "" if not found
    G4bool HasSpectrum() const { return !fCdf.empty(); }
    G4double SampleEnergy() const;                      // uses G4UniformRand
    const G4String& GetSpectrumFile() const { return fSpectrumFile; }

    // Beam geometry
    G4double GetDistance() const { return fDistance; }
    G4double GetAngleToDetector() const { return fAngleToDetector; }
    G4double GetSpotSize() const { return fSpotSize; }
    G4double GetHalfAngle() const;                      // from spot and distance
    G4double GetMonoEnergy() const { return fMonoEnergy; }

    // Source position and beam axis, given the focal point and the SDD
    // viewing direction (pointing from the SDD towards the sample).
    void BeamAxis(const G4ThreeVector& focalPoint, const G4ThreeVector& detAxis,
                  G4ThreeVector& sourcePos, G4ThreeVector& beamDir) const;

    void Print() const;

  private:
    // UI commands
    void SetSpectrumFile(G4String name);
    void SetDistance(G4double d);
    void SetAngleToDetector(G4double a);
    void SetSpotSize(G4double s);
    void SetHalfAngle(G4double a);
    void SetMonoEnergy(G4double e);
    void PrintCmd() { Print(); }

    G4GenericMessenger* fMessenger;

    G4String fSpectrumFile;
    G4double fDistance;
    G4double fAngleToDetector;
    G4double fSpotSize;
    G4double fMonoEnergy;

    // Sampling table: continuum segments (density linear between nodes) and
    // discrete lines. Entry k has start energy fE0[k], width fDE[k] (0 for a
    // line), densities at both ends fF0[k], fF1[k] and cumulative fCdf[k].
    std::vector<G4double> fE0, fDE, fF0, fF1, fCdf;
    G4double fMeanEnergy;
    G4double fLineFraction;
};

#endif
