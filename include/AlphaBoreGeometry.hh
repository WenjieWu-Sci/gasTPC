#pragma once
#include "ConfigManager.hh"
#include "DriftGeometry.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include <cmath>
#include <stdexcept>

// Horizontal plate, cylindrical bore; +z points from the cathode to the anode.
struct AlphaBoreGeometry {
    G4ThreeVector source, axis, rear, exit;
    double radius, diskRadius, gap;
    explicit AlphaBoreGeometry(const ConfigManager& cfg) {
        const double plate = cfg.GetDouble("cathode_thickness_cm", 0.1)*cm;
        gap = cfg.GetDouble("source_gap_mm", 0.)*mm;
        radius = cfg.GetDouble("slit_hole_diameter_mm", .5)*mm/2;
        diskRadius = cfg.GetDouble("source_disk_diameter_mm", 10.)*mm/2;
        const double tilt = cfg.GetDouble("slit_tilt_deg", 30.)*deg;
        const double phi = cfg.GetDouble("slit_tilt_azimuth_deg", 0.)*deg;
        if (!(plate>0 && gap>=0 && radius>0 && diskRadius>0 && tilt>0 && tilt<=90*deg))
            throw std::runtime_error("Invalid source/bore geometry");
        axis = {std::cos(tilt)*std::cos(phi), std::cos(tilt)*std::sin(phi), std::sin(tilt)};
        source = {cfg.GetDouble("gun_pos_x_cm",0.)*cm,cfg.GetDouble("gun_pos_y_cm",0.)*cm,
                  DriftGeometryFromConfig(cfg).cathodeZ_cm*cm - plate - gap};
        rear = source + axis*(gap/axis.z());
        exit = rear + axis*(plate/axis.z());
    }
    bool throughFace(const G4ThreeVector& vertex, const G4ThreeVector& dir,
                     const G4ThreeVector& face) const {
        const auto intersection = vertex + dir*((face.z()-vertex.z())/dir.z());
        return (intersection-face).cross(axis).mag2() <= radius*radius;
    }
};
