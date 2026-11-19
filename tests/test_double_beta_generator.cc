// No-event reference double-beta numerical and distribution tests.
#include "DoubleBetaGenerator.hh"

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
Stats Summarize(const std::vector<double>& values) {
    const double n = values.size();
    double mean = 0;
    for (double v : values) mean += v;
    mean /= n;
    double m2 = 0, m4 = 0;
    for (double v : values) {
        const double d = v - mean;
        m2 += d * d;
        m4 += d * d * d * d;
    }
    m2 /= n;
    m4 /= n;
    return {mean, m2, std::sqrt(m2 / n), std::sqrt(std::max(0.0, m4 - m2 * m2) / n)};
}
struct Distribution {
    double acceptance = 0, acceptanceSE = 0, meanBetaProduct = 0;
    Stats tAll, tAccepted, uAll, uAccepted, d1All, d1Accepted, d2Accepted;
};
Distribution SampleDistribution(DoubleBetaGenerator& generator, std::uint32_t seed, int count) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    auto draw = [&] { return uniform(rng); };
    int accepted = 0;
    double betaProductSum = 0.0;
    std::vector<double> ta, tu, ua, da, tj, uj, d1j, d2j;
    ta.reserve(count); tu.reserve(count); ua.reserve(count); da.reserve(count);
    for (int i = 0; i < count; ++i) {
        const auto c = generator.SampleCandidate(draw);
        betaProductSum += c.kinematics.beta1 * c.kinematics.beta2;
        Check(std::abs(c.kinematics.T1_keV + c.kinematics.T2_keV - generator.Info().qKeV) <=
              1e-9 * generator.Info().qKeV, "T1+T2=Q within floating-point roundoff");
        Check(c.kinematics.u >= -1.0 && c.kinematics.u <= 1.0, "u range");
        const double dot = c.direction1.x * c.direction2.x + c.direction1.y * c.direction2.y +
                           c.direction1.z * c.direction2.z;
        Check(std::abs(dot - c.kinematics.u) < 1e-10, "relative angle/direction consistency");
        ta.push_back(c.kinematics.T1_keV);
        tu.push_back(c.kinematics.u);
        da.push_back(c.direction1.z);
        if (c.accepted) {
            ++accepted;
            Check(c.direction1.z > 0 && c.direction2.z > 0, "joint inward condition");
            tj.push_back(c.kinematics.T1_keV);
            uj.push_back(c.kinematics.u);
            d1j.push_back(c.direction1.z);
            d2j.push_back(c.direction2.z);
        }
    }
    Distribution out;
    out.meanBetaProduct = betaProductSum / count;
    out.acceptance = static_cast<double>(accepted) / count;
    out.acceptanceSE = std::sqrt(out.acceptance * (1 - out.acceptance) / count);
    out.tAll = Summarize(ta); out.tAccepted = Summarize(tj);
    out.uAll = Summarize(tu); out.uAccepted = Summarize(uj);
    out.d1All = Summarize(da); out.d1Accepted = Summarize(d1j);
    out.d2Accepted = Summarize(d2j);
    return out;
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("Usage: test_double_beta_generator OUTPUT_DIR");
        const std::filesystem::path outDir(argv[1]);
        std::filesystem::create_directories(outDir);
        for (double gamma : {0.7, 0.9, 1.0}) {
            const double actual = DoubleBetaGenerator::LogGammaAbs2(gamma, 0.0);
            Check(std::abs(actual - 2.0 * std::lgamma(gamma)) < 1e-10,
                  "real log-Gamma limit");
        }
        Check(DoubleBetaGenerator::AcceptanceAngle(0.0) == 0.5, "A(0)=1/2");
        Check(DoubleBetaGenerator::AcceptanceAngle(M_PI / 2) == 0.25, "A(pi/2)=1/4");
        Check(DoubleBetaGenerator::AcceptanceAngle(M_PI) == 0.0, "A(pi)=0");
        Reject([] { DoubleBetaGenerator::AcceptanceAngle(-0.1); }, "theta");
        Reject([] { DoubleBetaGenerator(0.0, 56); }, "Q>0");
        Reject([] { DoubleBetaGenerator(2457.8, 0); }, "Z>0");
        Reject([] { DoubleBetaGenerator(2457.8, 56, 32); }, "cdfBins>=64");
        Reject([] { DoubleBetaGenerator(std::numeric_limits<double>::quiet_NaN(), 56); }, "Q>0");
        Reject([] { DoubleBetaGenerator("unknown"); }, "unknown isotope");

        for (const double b : {0.0, 1e-16, 1e-6, 5e-5, 1e-4, 0.1, 0.5, 0.844256, 0.999999, 1.0}) {
            Check(DoubleBetaGenerator("Xe136", 64).SampleU(b, 0.0) == -1.0,
                  "uniform=0 maps exactly to u=-1");
            Check(DoubleBetaGenerator("Xe136", 64).SampleU(b, 1.0) == 1.0,
                  "uniform=1 maps exactly to u=+1");
            const auto near = DoubleBetaGenerator("Xe136", 64).SampleU(b, 1e-16);
            Check(std::isfinite(near) && near >= -1.0 && near <= 1.0,
                  "tiny positive lower-tail uniform is not rejected");
            Check(near - DoubleBetaGenerator("Xe136", 64).SampleU(b, 0.0) >= 0.0 &&
                  near - DoubleBetaGenerator("Xe136", 64).SampleU(b, 0.0) <= 1e-6,
                  "lower-tail continuity");
            const auto u = DoubleBetaGenerator("Xe136", 64).SampleU(b, 0.37);
            const double roundTrip = (u + 1.0) / 2.0 - b * (u * u - 1.0) / 4.0;
            Check(std::abs(roundTrip - 0.37) <= 1e-12,
                  "conditional-u CDF round trip");
        }
        Reject([] { DoubleBetaGenerator("Xe136", 64).SampleU(0.5, -1e-16); }, "outside [0,1]");
        Reject([] { DoubleBetaGenerator("Xe136", 64).SampleU(0.5, 1.0000000001); }, "outside [0,1]");
        Reject([] { DoubleBetaGenerator("Xe136", 64).SampleU(0.5, std::numeric_limits<double>::quiet_NaN()); }, "outside [0,1]");
        Reject([] { DoubleBetaGenerator("Xe136", 64).SampleU(-0.1, 0.5); }, "outside [0,1]");
        Reject([] { DoubleBetaGenerator("Xe136", 64).SampleU(1.000001, 0.5); }, "outside [0,1]");
        Reject([] { DoubleBetaGenerator("Xe136", 64).SampleU(std::numeric_limits<double>::quiet_NaN(), 0.5); }, "outside [0,1]");

        std::vector<std::string> lines;
        for (const std::string isotope : {"Xe136", "Se82"}) {
            DoubleBetaGenerator coarse(isotope, 2048), fine(isotope, 4096);
            Check(coarse.Info().name == isotope && coarse.Info().daughterZ == (isotope == "Xe136" ? 56 : 36),
                  "isotope identity");
            Check(coarse.Info().qKeV == (isotope == "Xe136" ? 2457.8 : 2997.9), "nominal Q");
            Check(coarse.UnnormalizedPdf(0.0) == 0.0 && coarse.UnnormalizedPdf(coarse.Info().qKeV) == 0.0,
                  "analytic endpoint pE*FC limit is zero without soft-energy cutoff");
            Check(std::isfinite(coarse.UnnormalizedPdf(1e-6)) && coarse.UnnormalizedPdf(1e-6) >= 0,
                  "soft interior remains finite");
            Check(std::isfinite(coarse.FermiLogShape(coarse.Info().qKeV / 2.0)), "interior log FC finite");
            const double convergence = std::abs(coarse.TotalWeight() - fine.TotalWeight()) / fine.TotalWeight();
            Check(convergence < 1e-3, "CDF trapezoid convergence 2048 vs 4096");
            const double acceptanceConvergence = std::abs(coarse.ExpectedAcceptance() - fine.ExpectedAcceptance()) /
                                                  fine.ExpectedAcceptance();
            Check(acceptanceConvergence < 1e-3, "acceptance integral convergence");
            const double mid = coarse.Info().qKeV / 2.0;
            const double betaMid = std::sqrt(mid * (mid + 2.0 * 510.99895069)) / (mid + 510.99895069);
            Check(std::abs(coarse.AcceptanceAtT(mid) - (0.25 - betaMid * betaMid / 16.0)) < 1e-15,
                  "A(T) form");

            constexpr int n = 50000;
            auto stats = SampleDistribution(coarse, 12345, n);
            Check(std::abs(stats.acceptance - coarse.ExpectedAcceptance()) <= 6.0 * stats.acceptanceSE,
                  "MC acceptance equals analytic A(T)");
            Check(std::abs(stats.uAll.mean + coarse.MeanBetaProduct() / 3.0) <= 6.0 * stats.uAll.meanSE,
                  "conditional-u mean -beta1beta2/3");
            Check(std::abs(stats.tAll.mean - coarse.ExpectedAllT1Mean()) <= 6.0 * stats.tAll.meanSE,
                  "unconditioned T1 mean matches CDF");
            Check(std::abs(stats.tAccepted.mean - coarse.ExpectedAcceptedT1Mean()) <= 6.0 * stats.tAccepted.meanSE,
                  "conditioned T1 mean matches acceptance-weighted CDF");
            Check(std::abs(stats.tAll.variance - coarse.ExpectedAllT1Variance()) <= 6.0 * stats.tAll.varianceSE,
                  "unconditioned T1 variance matches CDF");
            Check(std::abs(stats.tAccepted.variance - coarse.ExpectedAcceptedT1Variance()) <= 6.0 * stats.tAccepted.varianceSE,
                  "conditioned T1 variance matches acceptance-weighted CDF");
            Check(coarse.ExpectedAcceptedT1Variance() != coarse.ExpectedAllT1Variance(),
                  "conditioning changes T1 distribution shape even when its mean is Q/2");
            Check(stats.d1Accepted.mean > 0 && stats.d2Accepted.mean > 0, "accepted directions inward");
            Check(std::abs(stats.d1Accepted.mean - 0.5) > 6.0 * stats.d1Accepted.meanSE,
                  "conditioned marginal z is not strict hemisphere-uniform");

            DoubleBetaGenerator replayA(isotope, 256), replayB(isotope, 256), different(isotope, 256);
            std::mt19937 rngA(777), rngB(777), rngD(778);
            std::uniform_real_distribution<double> uA(0.0, 1.0), uB(0.0, 1.0), uD(0.0, 1.0);
            const auto a = replayA.SampleAccepted([&] { return uA(rngA); });
            const auto b = replayB.SampleAccepted([&] { return uB(rngB); });
            Check(a.size() == b.size(), "complete-candidate replay count");
            for (std::size_t i = 0; i < a.size(); ++i) {
                Check(a[i].candidateId == b[i].candidateId && a[i].accepted == b[i].accepted &&
                      a[i].kinematics.T1_keV == b[i].kinematics.T1_keV &&
                      a[i].kinematics.u == b[i].kinematics.u &&
                      a[i].direction1.z == b[i].direction1.z && a[i].direction2.z == b[i].direction2.z,
                      "complete-candidate replay");
            }
            const auto d = different.SampleAccepted([&] { return uD(rngD); });
            bool nondegenerate = a.size() != d.size();
            if (!nondegenerate && !a.empty() && !d.empty())
                nondegenerate = a.back().kinematics.T1_keV != d.back().kinematics.T1_keV;
            Check(nondegenerate, "different seed complete-candidate difference");
            for (std::size_t i = 0; i < a.size(); ++i) {
                Check(a[i].candidateId == static_cast<std::int64_t>(i), "candidate IDs contiguous");
                Check(!a[i].eventId.has_value(), "rejected candidates have null event ID before assignment");
            }
            Check(a.back().accepted, "final candidate accepted");
            lines.push_back("{\"isotope\":\"" + isotope + "\"," +
                "\"cdf_total_weight\":" + std::to_string(coarse.TotalWeight()) + "," +
                "\"cdf_convergence\":" + std::to_string(convergence) + "," +
                "\"expected_acceptance\":" + std::to_string(coarse.ExpectedAcceptance()) + "," +
                "\"mc_acceptance\":" + std::to_string(stats.acceptance) + "," +
                "\"acceptance_se\":" + std::to_string(stats.acceptanceSE) + "," +
                "\"mean_beta_product\":" + std::to_string(coarse.MeanBetaProduct()) + "," +
                "\"expected_t1_mean_all\":" + std::to_string(coarse.ExpectedAllT1Mean()) + "," +
                "\"expected_t1_mean_accepted\":" + std::to_string(coarse.ExpectedAcceptedT1Mean()) + "," +
                "\"expected_t1_variance_all\":" + std::to_string(coarse.ExpectedAllT1Variance()) + "," +
                "\"expected_t1_variance_accepted\":" + std::to_string(coarse.ExpectedAcceptedT1Variance()) + "," +
                "\"t1_mean_all\":" + std::to_string(stats.tAll.mean) + "," +
                "\"t1_mean_accepted\":" + std::to_string(stats.tAccepted.mean) + "," +
                "\"t1_variance_all\":" + std::to_string(stats.tAll.variance) + "," +
                "\"t1_variance_accepted\":" + std::to_string(stats.tAccepted.variance) + "," +
                "\"u_mean_all\":" + std::to_string(stats.uAll.mean) + "," +
                "\"u_mean_accepted\":" + std::to_string(stats.uAccepted.mean) + "," +
                "\"d1z_mean_all\":" + std::to_string(stats.d1All.mean) + "," +
                "\"d1z_mean_accepted\":" + std::to_string(stats.d1Accepted.mean) + "," +
                "\"d2z_mean_accepted\":" + std::to_string(stats.d2Accepted.mean) + "," +
                "\"candidates\":" + std::to_string(n) + "," +
                "\"accepted\":" + std::to_string(static_cast<int>(std::lround(stats.acceptance * n))) + "}");
        }
        std::ofstream out(outDir / "double-beta-distribution.json");
        out << "[\n" << lines[0] << ",\n" << lines[1] << "\n]\n";
        std::cout << "PASS: " << checks << " checks; FC/endpoints/CDF, joint acceptance and conditional bias, replay\n";
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
