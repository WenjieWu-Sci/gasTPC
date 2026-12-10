#pragma once
#include "ConfigManager.hh"
#include "DriftGeometry.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include <algorithm>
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
        const bool x = cfg.HasKey("bore_exit_x_mm"), y = cfg.HasKey("bore_exit_y_mm");
        if (x != y) throw std::runtime_error("Both bore exit coordinates are required");
        if (x) {
            const double ex = cfg.GetDouble("bore_exit_x_mm", std::nan(""));
            const double ey = cfg.GetDouble("bore_exit_y_mm", std::nan(""));
            if (!std::isfinite(ex) || !std::isfinite(ey) || !std::isfinite(phi))
                throw std::runtime_error("Non-finite bore exit or azimuth");
            exit.setX(ex*mm);
            exit.setY(ey*mm);
            rear = exit - axis*(plate/axis.z());
            source = rear - axis*(gap/axis.z());
        }
        const double chamberRadius = cfg.GetDouble("tpc_radius_cm",10.)*cm;
        if (std::max(exit.perp(),rear.perp()) + radius/axis.z() >= chamberRadius)
            throw std::runtime_error("Bore intersects cylinder wall");
    }
    bool throughFace(const G4ThreeVector& vertex, const G4ThreeVector& dir,
                     const G4ThreeVector& face) const {
        const auto intersection = vertex + dir*((face.z()-vertex.z())/dir.z());
        return (intersection-face).cross(axis).mag2() <= radius*radius;
    }
};
