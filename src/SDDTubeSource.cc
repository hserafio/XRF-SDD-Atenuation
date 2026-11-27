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
/// \file SDDTubeSource.cc
/// \brief Implementation of the SDDTubeSource class
//
// Author: hserafio (2026)
//
// Part of the xray_fluorescence + SDD-Spectrometer-Simulation (K. Kumar)
// project, geometry 5. See README.md for credits.
//
// -------------------------------------------------------------------

#include "SDDTubeSource.hh"

#include "G4GenericMessenger.hh"
#include "G4SystemOfUnits.hh"
#include "G4UnitsTable.hh"
#include "G4ios.hh"
#include "Randomize.hh"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

SDDTubeSource::SDDTubeSource()
    : fMessenger(nullptr),
      fSpectrumFile(""),
      fDistance(50.*mm),
      fAngleToDetector(45.*deg),
      fSpotSize(1.3*mm),
      fMonoEnergy(0.),
      fMeanEnergy(0.),
      fLineFraction(0.)
{
    fMessenger = new G4GenericMessenger(this, "/xrf/source/", "Mini-X tube (Ag anode): cone beam and spectrum");

    fMessenger->DeclareMethod("spectrumFile", &SDDTubeSource::SetSpectrumFile,
        "Tube spectrum file: '<E_keV> <dN/dE>' (continuum) and 'line <E_keV> <N>' (lines)")
        .SetToBeBroadcasted(false);
    fMessenger->DeclareMethodWithUnit("distance", "mm", &SDDTubeSource::SetDistance,
        "Distance from the anode focal spot to the sample focal point")
        .SetToBeBroadcasted(false);
    fMessenger->DeclareMethodWithUnit("angleToDetector", "deg", &SDDTubeSource::SetAngleToDetector,
        "Angle between the tube axis and the SDD axis (V geometry)")
        .SetToBeBroadcasted(false);
    fMessenger->DeclareMethodWithUnit("spotSize", "mm", &SDDTubeSource::SetSpotSize,
        "Spot diameter at the focal point (normal to the beam); sets the cone opening")
        .SetToBeBroadcasted(false);
    fMessenger->DeclareMethodWithUnit("halfAngle", "deg", &SDDTubeSource::SetHalfAngle,
        "Cone half angle (alternative to spotSize)")
        .SetToBeBroadcasted(false);
    fMessenger->DeclareMethodWithUnit("monoEnergy", "keV", &SDDTubeSource::SetMonoEnergy,
        "> 0: monoenergetic beam (tests). 0 = use the spectrum file")
        .SetToBeBroadcasted(false);
    fMessenger->DeclareMethod("print", &SDDTubeSource::PrintCmd, "Print the source configuration")
        .SetToBeBroadcasted(false);

    // Try to load the default spectrum (Mini-X Ag at 30 kV, the maximum
    // voltage of the bench setup). Macros normally set it explicitly.
    if (!ResolvePath("data/miniX_Ag_30kV.dat").empty()) LoadSpectrum("data/miniX_Ag_30kV.dat");
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

// Look for the file as given, then in $XRF_DIR/, ../ and ../../
// (the executable usually runs in build/, with data/ in the project root).
G4String SDDTubeSource::ResolvePath(const G4String& name)
{
    std::vector<G4String> candidates{name};
    if (!name.empty() && name[0] != '/') {
        if (const char* dir = std::getenv("XRF_DIR")) candidates.push_back(G4String(dir) + "/" + name);
        candidates.push_back("../" + name);
        candidates.push_back("../../" + name);
    }
    for (const auto& c : candidates) {
        std::ifstream f(c);
        if (f.good()) return c;
    }
    return "";
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

SDDTubeSource::~SDDTubeSource()
{
    delete fMessenger;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4bool SDDTubeSource::LoadSpectrum(const G4String& requested)
{
    const G4String fileName = ResolvePath(requested);
    if (fileName.empty()) {
        G4cerr << "SDDTubeSource: spectrum '" << requested << "' not found (also searched "
               << "in $XRF_DIR/, ../ and ../../). Copy data/ to the working directory "
               << "or set XRF_DIR to the project root." << G4endl;
        return false;
    }
    std::ifstream in(fileName);

    std::vector<std::pair<G4double, G4double>> nodes;   // (E, dN/dE)
    std::vector<std::pair<G4double, G4double>> lines;   // (E, N)
    std::string raw;
    G4int lineNo = 0;
    while (std::getline(in, raw)) {
        ++lineNo;
        const auto p = raw.find_first_not_of(" \t\r");
        if (p == std::string::npos || raw[p] == '#') continue;
        std::istringstream ss(raw);
        std::string first;
        ss >> first;
        if (first == "line" || first == "LINE") {
            G4double e = 0., w = 0.;
            if (!(ss >> e >> w) || e <= 0. || w < 0.) {
                G4cerr << "SDDTubeSource: invalid line " << lineNo << " in " << fileName << G4endl;
                return false;
            }
            if (w > 0.) lines.emplace_back(e*keV, w);
        } else {
            G4double e = 0., f = 0.;
            std::istringstream s2(raw);
            if (!(s2 >> e >> f) || e <= 0. || f < 0.) {
                G4cerr << "SDDTubeSource: invalid line " << lineNo << " in " << fileName << G4endl;
                return false;
            }
            nodes.emplace_back(e*keV, f);
        }
    }
    std::sort(nodes.begin(), nodes.end());

    std::vector<G4double> E0, DE, F0, F1, cdf;
    G4double sum = 0., sumE = 0., sumLines = 0.;
    for (std::size_t i = 0; i + 1 < nodes.size(); ++i) {
        const G4double e0 = nodes[i].first, e1 = nodes[i+1].first;
        const G4double f0 = nodes[i].second, f1 = nodes[i+1].second;
        const G4double de = e1 - e0;
        if (de <= 0.) continue;
        const G4double w = 0.5*(f0 + f1)*(de/keV);          // photons in the segment
        if (w <= 0.) continue;
        E0.push_back(e0); DE.push_back(de); F0.push_back(f0); F1.push_back(f1);
        sum += w;
        // mean energy of the trapezoidal segment
        const G4double eMean = e0 + de*(f0 + 2.*f1)/(3.*(f0 + f1));
        sumE += w*eMean;
        cdf.push_back(sum);
    }
    for (const auto& l : lines) {
        E0.push_back(l.first); DE.push_back(0.); F0.push_back(0.); F1.push_back(0.);
        sum += l.second; sumE += l.second*l.first; sumLines += l.second;
        cdf.push_back(sum);
    }
    if (sum <= 0.) {
        G4cerr << "SDDTubeSource: empty spectrum in " << fileName << G4endl;
        return false;
    }
    for (auto& c : cdf) c /= sum;
    cdf.back() = 1.;

    fE0.swap(E0); fDE.swap(DE); fF0.swap(F0); fF1.swap(F1); fCdf.swap(cdf);
    fSpectrumFile = fileName;
    fMeanEnergy = sumE/sum;
    fLineFraction = sumLines/sum;
    G4cout << "SDDTubeSource: spectrum '" << fileName << "' loaded: "
           << nodes.size() << " continuum nodes ("
           << G4BestUnit(nodes.empty() ? 0. : nodes.front().first, "Energy") << " - "
           << G4BestUnit(nodes.empty() ? 0. : nodes.back().first, "Energy") << "), "
           << lines.size() << " lines (" << 100.*fLineFraction << " % of the photons), "
           << "mean energy " << G4BestUnit(fMeanEnergy, "Energy") << G4endl;
    return true;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4double SDDTubeSource::SampleEnergy() const
{
    if (fMonoEnergy > 0.) return fMonoEnergy;

    const G4double u = G4UniformRand();
    const std::size_t k = std::min<std::size_t>(
        std::upper_bound(fCdf.begin(), fCdf.end(), u) - fCdf.begin(), fCdf.size() - 1);
    if (fDE[k] == 0.) return fE0[k];                      // discrete line

    // position inside a segment with linear density f0 -> f1 (exact inversion)
    const G4double a = fF0[k], b = fF1[k];
    const G4double v = G4UniformRand();
    G4double t;
    if (std::fabs(b - a) <= 1.e-9*(a + b)) t = v;
    else t = (std::sqrt(a*a + v*(b*b - a*a)) - a)/(b - a);
    return fE0[k] + t*fDE[k];
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4double SDDTubeSource::GetHalfAngle() const
{
    return std::atan(0.5*fSpotSize/fDistance);
}

void SDDTubeSource::BeamAxis(const G4ThreeVector& focalPoint, const G4ThreeVector& detAxis,
                             G4ThreeVector& sourcePos, G4ThreeVector& beamDir) const
{
    // uDet points from the focal point to the SDD. The tube is rotated by +psi
    // about Z (same XY plane as the SDD, on the other side of the sample normal).
    G4ThreeVector uDet = -detAxis.unit();
    G4ThreeVector uTube = uDet;
    uTube.rotateZ(fAngleToDetector);
    sourcePos = focalPoint + fDistance*uTube;
    beamDir = -uTube;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void SDDTubeSource::SetSpectrumFile(G4String name)
{
    if (!LoadSpectrum(name))
        G4Exception("SDDTubeSource::SetSpectrumFile", "XRFsrc001", JustWarning,
                    ("Spectrum not loaded: " + name + " (previous one kept)").c_str());
}

void SDDTubeSource::SetDistance(G4double d)
{
    if (d <= 0.) { G4cerr << "SDDTubeSource: invalid distance" << G4endl; return; }
    fDistance = d;
    Print();
}

void SDDTubeSource::SetAngleToDetector(G4double a)
{
    fAngleToDetector = a;
    Print();
}

void SDDTubeSource::SetSpotSize(G4double s)
{
    if (s < 0.) { G4cerr << "SDDTubeSource: invalid spot size" << G4endl; return; }
    fSpotSize = s;
    Print();
}

void SDDTubeSource::SetHalfAngle(G4double a)
{
    if (a < 0. || a >= 90.*deg) { G4cerr << "SDDTubeSource: invalid half angle" << G4endl; return; }
    fSpotSize = 2.*fDistance*std::tan(a);
    Print();
}

void SDDTubeSource::SetMonoEnergy(G4double e)
{
    fMonoEnergy = std::max(0., e);
    Print();
}

void SDDTubeSource::Print() const
{
    G4cout << "---- Mini-X source ---------------------------------------------\n"
           << "  spectrum        : " << (fMonoEnergy > 0. ? G4String("monoenergetic") : fSpectrumFile)
           << (fMonoEnergy > 0. ? "" : (HasSpectrum() ? "" : "  (NOT LOADED)")) << "\n";
    if (fMonoEnergy > 0.) G4cout << "  energy          : " << G4BestUnit(fMonoEnergy, "Energy") << "\n";
    else if (HasSpectrum())
        G4cout << "  mean energy     : " << G4BestUnit(fMeanEnergy, "Energy")
               << "   photons in lines: " << 100.*fLineFraction << " %\n";
    G4cout << "  distance        : " << G4BestUnit(fDistance, "Length") << "\n"
           << "  tube-SDD angle  : " << fAngleToDetector/deg << " deg\n"
           << "  spot diameter   : " << G4BestUnit(fSpotSize, "Length")
           << "   cone half angle: " << GetHalfAngle()/deg << " deg\n"
           << "----------------------------------------------------------------" << G4endl;
}
