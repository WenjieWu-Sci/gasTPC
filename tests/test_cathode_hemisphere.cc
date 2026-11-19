// No-event statistical and configuration checks for cathode_hemisphere.
#include "ConfigManager.hh"
#include "SourceDistributions.hh"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
int checks = 0;
void Check(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
    ++checks;
}
template <class F> void Reject(F action, const std::string& text) {
    try { action(); } catch (const std::runtime_error& e) {
        Check(std::string(e.what()).find(text) != std::string::npos, e.what());
        return;
    }
    throw std::runtime_error("Expected rejection containing " + text);
}
struct Stats { double mean, variance, meanSE, varianceSE; };
Stats Summarize(const std::vector<double>& x) {
    const double n = x.size();
    double mean = 0;
    for (double v : x) mean += v;
    mean /= n;
    double m2 = 0, m4 = 0, unbiased = 0;
    for (double v : x) {
        const double d = v - mean;
        m2 += d * d;
        m4 += d * d * d * d;
        unbiased += d * d;
    }
    m2 /= n;
    m4 /= n;
    return {mean, unbiased / (n - 1), std::sqrt(m2 / n),
            std::sqrt(std::max(0.0, m4 - m2 * m2) / n)};
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("Usage: test_cathode_hemisphere OUTPUT_DIR");
        const std::filesystem::path outDir(argv[1]);
        std::filesystem::create_directories(outDir);
        const auto geometry = MakeBuiltinDriftGeometry(20.0, 0.1, 0.1);
        const auto source = CathodeSourcePositionCm(geometry, 1.0);
        Check(source.x == 0 && source.y == 0 && source.z == -9.8,
              "source position z_c+1mm = -9.8 cm");
        Reject([&] { CathodeSourcePositionCm(geometry, 0.0); }, "strictly inside");
        Reject([&] { CathodeSourcePositionCm(geometry, -1.0); }, "strictly inside");
        Reject([&] { CathodeSourcePositionCm(geometry, 198.0); }, "strictly inside");
        Reject([&] { CathodeSourcePositionCm(geometry, 199.0); }, "strictly inside");
        Reject([&] { CathodeSourcePositionCm(geometry, std::numeric_limits<double>::quiet_NaN()); }, "strictly inside");
        Reject([&] { CathodeSourcePositionCm(geometry, std::numeric_limits<double>::infinity()); }, "strictly inside");
        const auto configPath = outDir / "source.json";
        std::ofstream(configPath) << "{\n\"source_epsilon_mm\": 1.0\n}\n";
        ConfigManager cfg;
        cfg.LoadFile(configPath.string());
        Check(RequiredCathodeEpsilonMm(cfg) == 1.0, "explicit epsilon read");
        const auto missingPath = outDir / "missing.json";
        std::ofstream(missingPath) << "{\n\"geometry_mode\": \"builtin\"\n}\n";
        ConfigManager missing;
        missing.LoadFile(missingPath.string());
        Reject([&] { RequiredCathodeEpsilonMm(missing); }, "required");
        const auto malformedPath = outDir / "malformed.json";
        std::ofstream(malformedPath) << "{\n\"source_epsilon_mm\": \"oops\"\n}\n";
        ConfigManager malformed;
        malformed.LoadFile(malformedPath.string());
        Reject([&] { RequiredCathodeEpsilonMm(malformed); }, "invalid");

        const auto north = SampleCathodeHemisphereDirection(1.0, 0.0);
        Check(north.x == 0 && north.y == 0 && north.z == 1.0, "+Z direction");
        const auto equator = SampleCathodeHemisphereDirection(0.0, M_PI / 2.0);
        Check(std::abs(equator.x) < 1e-15 && std::abs(equator.y - 1.0) < 1e-15 && equator.z == 0,
              "equatorial direction");
        Check(SampleCathodeHemisphereDirection(0.5, M_PI).z == 0.5, "mu is cos(theta_z), not theta");
        Reject([] { SampleCathodeHemisphereDirection(-0.01, 0.0); }, "cos(theta_z)");
        Reject([] { SampleCathodeHemisphereDirection(1.01, 0.0); }, "cos(theta_z)");
        Reject([] { SampleCathodeHemisphereDirection(0.5, -0.1); }, "phi");
        Reject([] { SampleCathodeHemisphereDirection(0.5, 7.0); }, "phi");
        Reject([] { SampleCathodeHemisphereDirection(std::numeric_limits<double>::quiet_NaN(), 0.0); }, "cos(theta_z)");

        constexpr int n = 200000;
        std::mt19937 rng(12345);
        std::uniform_real_distribution<double> uniform(0.0, 1.0);
        std::vector<double> mus, phis;
        mus.reserve(n); phis.reserve(n);
        std::vector<SourceDirection> first;
        first.reserve(32);
        int bins[10][10] = {};
        for (int i = 0; i < n; ++i) {
            const double mu = uniform(rng);
            const double phi = 2.0 * M_PI * uniform(rng);
            const auto d = SampleCathodeHemisphereDirection(mu, phi);
            Check(d.z >= 0.0 && d.z <= 1.0 && std::abs(d.x * d.x + d.y * d.y + d.z * d.z - 1.0) < 1e-12,
                  "direction domain/unit norm");
            Check(phi >= 0.0 && phi < 2.0 * M_PI, "phi range");
            mus.push_back(mu);
            phis.push_back(phi);
            if (i < 32) first.push_back(d);
            ++bins[std::min(9, static_cast<int>(mu * 10))][std::min(9, static_cast<int>(phi / (2.0 * M_PI) * 10))];
        }
        const auto muStats = Summarize(mus), phiStats = Summarize(phis);
        Check(std::abs(muStats.mean - 0.5) <= 6.0 * muStats.meanSE, "cos(theta) mean is 1/2");
        Check(std::abs(muStats.variance - 1.0 / 12.0) <= 6.0 * muStats.varianceSE, "cos(theta) variance is 1/12");
        Check(std::abs(phiStats.mean - M_PI) <= 6.0 * phiStats.meanSE, "phi mean is pi");
        Check(std::abs(phiStats.variance - M_PI * M_PI / 3.0) <= 6.0 * phiStats.varianceSE,
              "phi variance is pi^2/3");
        double maxBinZ = 0.0;
        for (const auto& row : bins) {
            for (const int count : row) {
                const double expected = n / 100.0;
                const double z = std::abs(count - expected) / std::sqrt(expected * (1.0 - 0.01));
                maxBinZ = std::max(maxBinZ, z);
                Check(z <= 6.0, "10x10 mu/phi bin uniformity");
            }
        }
        std::mt19937 replay(12345);
        std::uniform_real_distribution<double> replayUniform(0.0, 1.0);
        for (const auto& expected : first) {
            const double mu = replayUniform(replay);
            const double phi = 2.0 * M_PI * replayUniform(replay);
            const auto actual = SampleCathodeHemisphereDirection(mu, phi);
            Check(actual.x == expected.x && actual.y == expected.y && actual.z == expected.z,
                  "same seed direction replay");
        }
        std::mt19937 different(54321);
        std::uniform_real_distribution<double> differentUniform(0.0, 1.0);
        bool nondegenerate = false;
        for (const auto& expected : first) {
            const double mu = differentUniform(different);
            const double phi = 2.0 * M_PI * differentUniform(different);
            const auto actual = SampleCathodeHemisphereDirection(mu, phi);
            if (actual.x != expected.x || actual.y != expected.y || actual.z != expected.z) nondegenerate = true;
        }
        Check(nondegenerate, "different seed nondegenerate directions");
        const auto summaryPath = outDir / "direction-summary.json";
        std::ofstream summary(summaryPath);
        summary << std::setprecision(17)
                << "{\n  \"samples\": " << n << ",\n  \"seed\": 12345,\n"
                << "  \"mu_mean\": " << muStats.mean << ",\n  \"mu_variance\": " << muStats.variance
                << ",\n  \"mu_mean_se\": " << muStats.meanSE << ",\n  \"mu_variance_se\": " << muStats.varianceSE
                << ",\n  \"phi_mean\": " << phiStats.mean << ",\n  \"phi_variance\": " << phiStats.variance
                << ",\n  \"phi_mean_se\": " << phiStats.meanSE << ",\n  \"phi_variance_se\": " << phiStats.varianceSE
                << ",\n  \"max_bin_z\": " << maxBinZ << ",\n  \"checks\": " << checks
                << ",\n  \"note\": \"mu=cos(theta_z), phi independent uniform; not theta-uniform or Lambert\"\n}\n";
        std::cout << "PASS: " << checks << " checks; mu mean=" << muStats.mean
                  << " var=" << muStats.variance << "; phi mean=" << phiStats.mean
                  << " var=" << phiStats.variance << "; max_bin_z=" << maxBinZ << "\n";
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
