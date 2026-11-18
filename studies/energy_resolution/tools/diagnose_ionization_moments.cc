// S2c-1 diagnostic only: do not use this as a replacement ionization model.
// Build and run from the gasTPC repository root; see the accompanying report.
#include "GasProperties.hh"
#include "IonizationModel.hh"
#include "RandomSeeds.hh"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Real = long double;
constexpr Real kSqrtTwo = 1.41421356237309504880168872420969808L;
constexpr Real kTailZ = 12.0L;
constexpr int kMcPerStep = 20000;
constexpr int kMcEvents = 1000;

struct Moments {
    Real mean = 0;
    Real variance = 0;
    Real mass = 0;
    Real p0 = 0;
    Real upperTailBound = 0;
    Real upperSecondTailBound = 0;
    long long nMax = 0;
};

Real Q(Real x) { return 0.5L * std::erfc(x / kSqrtTwo); }
Real Phi(Real x) { return Q(-x); }

// Difference of two normal CDFs, using Q on same-sign tails to avoid
// subtracting two nearly equal CDF values. This is independent of the model.
Real Interval(Real a, Real b) {
    if (!(b > a)) return 0;
    if (a >= 0) return Q(a) - Q(b);
    if (b <= 0) return Q(-b) - Q(-a);
    return Phi(b) - Phi(a);
}

Moments CurrentRoundedMoments(Real mu, Real fano) {
    // This is the probability law of the current positive-energy algorithm:
    // max(0, round(mu + sqrt(F*mu)*Z)), with continuous Gaussian bin edges.
    Moments out;
    if (!std::isfinite(mu) || mu < 0)
        throw std::runtime_error("diagnostic requires finite mu >= 0");
    if (!(mu > 0)) {
        out.mass = out.p0 = 1;
        return out; // IonizationModel returns before drawing for mu <= 0.
    }
    if (fano == 0) {
        const auto n = static_cast<long long>(std::floor(mu + 0.5L));
        out.mean = n;
        out.mass = 1;
        out.p0 = (n == 0) ? 1 : 0;
        out.variance = 0;
        out.nMax = n;
        return out;
    }
    if (!(fano > 0) || !std::isfinite(fano))
        throw std::runtime_error("diagnostic requires finite F >= 0");
    const Real sigma = std::sqrt(fano * mu);
    out.p0 = Phi((0.5L - mu) / sigma);
    out.mass = out.p0;
    // The final represented bin ends at nMax+0.5. Thus the omitted upper
    // tail is no larger than Q(kTailZ), including its moment contribution
    // being bounded separately below by the reported tail diagnostic.
    const Real upperReal = mu + kTailZ * sigma + 1.0L;
    if (upperReal > static_cast<Real>(std::numeric_limits<long long>::max() - 2))
        throw std::runtime_error("diagnostic mean too large for integer bins");
    out.nMax = std::max<long long>(1, static_cast<long long>(std::ceil(upperReal)));
    Real sum = 0, sum2 = 0;
    for (long long n = 1; n <= out.nMax; ++n) {
        const Real p = Interval((static_cast<Real>(n) - 0.5L - mu) / sigma,
                                (static_cast<Real>(n) + 0.5L - mu) / sigma);
        sum += static_cast<Real>(n) * p;
        sum2 += static_cast<Real>(n) * static_cast<Real>(n) * p;
        out.mass += p;
    }
    out.mean = sum;
    out.variance = std::max<Real>(0, sum2 - sum * sum);
    const Real a = (static_cast<Real>(out.nMax) + 0.5L - mu) / sigma;
    const Real phi = std::exp(-0.5L * a * a) /
        2.50662827463100050241576528481104525L;
    out.upperTailBound = Q(a);
    // For positive raw X above the last bin edge, round(X) <= X+0.5.
    // The Gaussian second-moment tail formula therefore bounds the omitted
    // N^2 contribution, not just its probability.
    const Real shifted = mu + 0.5L;
    out.upperSecondTailBound = (shifted * shifted + sigma * sigma) * Q(a)
        + (2 * shifted * sigma + sigma * sigma * a) * phi;
    if (out.upperTailBound > Q(kTailZ))
        throw std::runtime_error("tail construction failed its 12-sigma bound");
    return out;
}

Real IntegerVarianceFloor(Real mean) {
    if (!(mean >= 0) || !std::isfinite(mean))
        throw std::runtime_error("integer variance floor requires finite mean >= 0");
    const Real m = std::floor(mean);
    const Real f = mean - m;
    return f * (1 - f);
}

struct McMoments {
    Real mean = 0;
    Real variance = 0;
    Real meanSE = 0;
    Real varianceSE = 0;
};

McMoments Summarize(const std::vector<int>& values) {
    if (values.size() < 2) throw std::runtime_error("MC needs at least two values");
    Real s1 = 0, s2 = 0, s3 = 0, s4 = 0;
    for (const int value : values) {
        const Real x = value;
        s1 += x;
        s2 += x * x;
        s3 += x * x * x;
        s4 += x * x * x * x;
    }
    const Real n = values.size();
    const Real mean = s1 / n;
    const Real m2 = std::max<Real>(0, s2 / n - mean * mean);
    const Real m4 = std::max<Real>(0, s4 / n - 4 * mean * s3 / n
                                      + 6 * mean * mean * s2 / n
                                      - 3 * mean * mean * mean * mean);
    McMoments out;
    out.mean = mean;
    out.variance = (s2 - n * mean * mean) / (n - 1);
    out.meanSE = std::sqrt(m2 / n);
    out.varianceSE = std::sqrt(std::max<Real>(0, m4 - m2 * m2) / n);
    return out;
}

std::uint32_t ParseRoot(const char* text) {
    std::uint32_t root = 0;
    const std::string s(text);
    const auto result = std::from_chars(s.data(), s.data() + s.size(), root, 10);
    if (s.empty() || result.ec != std::errc{} || result.ptr != s.data() + s.size() ||
        root == 0 || root > 2147483647U)
        throw std::runtime_error("root seed must be a decimal integer in [1,2147483647]");
    return root;
}

void Header(std::ostream& out, const std::string& columns) { out << columns << '\n'; }
void SetFormat(std::ostream& out) { out << std::setprecision(17) << std::scientific; }

std::string GasRow(const GasProperties& gas) {
    return gas.name + "," + std::to_string(gas.wValue) + "," + std::to_string(gas.fanoFactor);
}

void SelfChecks() {
    const auto deterministic = CurrentRoundedMoments(2.5L, 0);
    if (deterministic.mean != 3 || deterministic.variance != 0 || deterministic.mass != 1)
        throw std::runtime_error("F=0 half-integer rounding self-check failed");
    const auto integer = CurrentRoundedMoments(3.0L, 0);
    if (integer.mean != 3 || integer.variance != 0)
        throw std::runtime_error("F=0 integer self-check failed");
    const auto belowHalf = CurrentRoundedMoments(0.25L, 0);
    if (belowHalf.mean != 0 || belowHalf.mass != 1 || belowHalf.p0 != 1)
        throw std::runtime_error("F=0 sub-half self-check failed");
    if (IntegerVarianceFloor(3.25L) != 0.1875L || IntegerVarianceFloor(3.0L) != 0)
        throw std::runtime_error("integer variance-floor self-check failed");
    if (std::abs(Interval(-1.2L, 0.7L) - (Phi(0.7L) - Phi(-1.2L))) > 1e-24L)
        throw std::runtime_error("normal interval self-check failed");
    const auto large = CurrentRoundedMoments(1000000.0L, 0.16L);
    if (std::abs(large.mass - 1) > 1e-12L || large.upperTailBound > Q(12.0L))
        throw std::runtime_error("Gaussian mass/tail self-check failed");
    const auto low = CurrentRoundedMoments(0.1L, 0.16L);
    if (!(low.mean > 0 && low.variance > 0 && low.mass > 0.99L && low.mass <= 1.0000000001L))
        throw std::runtime_error("low-mean probability self-check failed");
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2 || argc > 3)
            throw std::runtime_error("Usage: diagnose_ionization_moments OUTPUT_DIR [ROOT_SEED]");
        const std::filesystem::path outDir(argv[1]);
        const std::uint32_t root = argc == 3 ? ParseRoot(argv[2]) : kDefaultRootSeed;
        std::filesystem::create_directories(outDir);
        SelfChecks();

        std::ofstream step(outDir / "step_moments.csv");
        std::ofstream split(outDir / "split_scan.csv");
        std::ofstream mc(outDir / "mc_checks.csv");
        std::ofstream f0(outDir / "f0_checks.csv");
        std::ofstream meta(outDir / "metadata.txt");
        if (!step || !split || !mc || !f0 || !meta) throw std::runtime_error("cannot open diagnostic outputs");
        SetFormat(step); SetFormat(split); SetFormat(mc); SetFormat(f0);
        Header(step, "gas,W_eV,F,mu_step,sigma_step,analytic_mean,analytic_variance,target_mean,target_variance,mean_bias,variance_ratio,p0,mass,upper_tail_bound,upper_second_tail_bound,nmax,integer_variance_floor,target_status");
        Header(split, "gas,W_eV,F,total_Eion_keV,segments,mu_step,analytic_event_mean,analytic_event_variance,target_event_mean,target_event_variance,mean_bias,variance_ratio,sigma_over_mean,target_sigma_over_mean,integer_variance_floor_step,target_status");
        Header(mc, "kind,gas,W_eV,F,total_Eion_keV,segments,mu_step,seed,draws,analytic_mean,analytic_variance,mc_mean,mc_variance,mc_mean_se,mc_variance_se,mean_z,variance_z");
        Header(f0, "gas,W_eV,F,requested_mu,model_mu_from_double_energy,current_mean,current_variance,target_mean,target_variance,mean_bias,integer_variance_floor,observed_model_n,target_status");

        std::vector<GasProperties> gases{GasPropertiesFactory::GetGas("Ar"), GasPropertiesFactory::GetGas("Xe")};
        for (auto& gas : gases) {
            gas.attachmentCoeff = 0; // Diagnostic condition only; production is unchanged.
            meta << "gas=" << gas.name << " W_eV=" << gas.wValue << " F=" << gas.fanoFactor
                 << " attachment=0\n";
        }
        meta << "root_seed=" << root << "\n"
             << "seed_rule=splitmix64-v1-low32(root+case_index), uint32 addition\n"
             << "mc_per_step=" << kMcPerStep << "\nmc_events_per_representative=" << kMcEvents << "\n"
             << "gaussian_tail_z=" << static_cast<double>(kTailZ) << "\n"
             << "compiler=" << __VERSION__ << "\ncplusplus=" << __cplusplus << "\n"
             << "model=current IonizationModel; no production source changes\n"
             << "analytic_bin_edges=n-0.5..n+0.5; n=0 includes all raw values below 0.5\n"
             << "note=MC standard errors use iid sample fourth moments; analytic sums are not MC\n";

        const std::vector<Real> stepMeans{0.01L, 0.05L, 0.1L, 0.25L, 0.5L, 0.9L, 1.0L,
                                          1.25L, 2.5L, 5.0L, 10.0L, 50.0L, 1000.0L, 100000.0L};
        std::uint32_t caseIndex = 0;
        for (const auto& gas : gases) {
            for (const Real mu : stepMeans) {
                const auto a = CurrentRoundedMoments(mu, gas.fanoFactor);
                const Real targetVar = gas.fanoFactor * mu;
                const Real ratio = targetVar > 0 ? a.variance / targetVar : std::numeric_limits<Real>::quiet_NaN();
                const std::string status = (std::abs(a.mean - mu) > 1e-9L * std::max<Real>(1, mu) ||
                                            (targetVar > 0 && std::abs(a.variance - targetVar) > 1e-6L * std::max<Real>(1, targetVar)))
                    ? "TARGET_MISMATCH" : "NUMERICALLY_CLOSE";
                step << GasRow(gas) << ',' << static_cast<double>(mu) << ','
                     << static_cast<double>(std::sqrt(gas.fanoFactor * mu)) << ','
                     << static_cast<double>(a.mean) << ',' << static_cast<double>(a.variance) << ','
                     << static_cast<double>(mu) << ',' << static_cast<double>(targetVar) << ','
                     << static_cast<double>(a.mean - mu) << ',';
                if (std::isfinite(ratio)) step << static_cast<double>(ratio); else step << "NA";
                step << ',' << static_cast<double>(a.p0) << ',' << static_cast<double>(a.mass)
                     << ',' << static_cast<double>(a.upperTailBound) << ','
                     << static_cast<double>(a.upperSecondTailBound) << ',' << a.nMax << ','
                     << static_cast<double>(IntegerVarianceFloor(mu)) << ',' << status << '\n';

                const auto seed = DeriveIonizationSeed(root + caseIndex++);
                IonizationModel model(gas, seed);
                std::vector<int> values;
                values.reserve(kMcPerStep);
                const double energy = static_cast<double>(mu * gas.wValue);
                for (int i = 0; i < kMcPerStep; ++i) values.push_back(model.ComputeElectrons(energy, 0.0));
                const auto sample = Summarize(values);
                const Real meanZ = sample.meanSE > 0 ? (sample.mean - a.mean) / sample.meanSE : 0;
                const Real varZ = sample.varianceSE > 0 ? (sample.variance - a.variance) / sample.varianceSE : 0;
                mc << "step," << GasRow(gas) << ",NA,1," << static_cast<double>(mu) << ',' << seed << ','
                   << kMcPerStep << ',' << static_cast<double>(a.mean) << ',' << static_cast<double>(a.variance)
                   << ',' << static_cast<double>(sample.mean) << ',' << static_cast<double>(sample.variance)
                   << ',' << static_cast<double>(sample.meanSE) << ',' << static_cast<double>(sample.varianceSE)
                   << ',' << static_cast<double>(meanZ) << ',' << static_cast<double>(varZ) << '\n';
            }
        }

        const std::vector<Real> f0Means{0.25L, 1.25L, 2.5L, 3.0L};
        for (const auto& gas : gases) {
            auto zeroGas = gas;
            zeroGas.fanoFactor = 0;
            for (const Real mu : f0Means) {
                const double energy = static_cast<double>(mu * gas.wValue);
                const Real modelMu = static_cast<Real>(energy / zeroGas.wValue);
                const auto a = CurrentRoundedMoments(modelMu, 0);
                IonizationModel model(zeroGas, DeriveIonizationSeed(root + caseIndex++));
                const int observed = model.ComputeElectrons(energy, 0.0);
                if (observed != static_cast<int>(a.mean))
                    throw std::runtime_error("F=0 analytic/current-model mismatch for " + gas.name +
                        " requested_mu=" + std::to_string(static_cast<double>(mu)) +
                        " model_mu=" + std::to_string(static_cast<double>(modelMu)) +
                        " analytic_n=" + std::to_string(a.mean) +
                        " observed_n=" + std::to_string(observed));
                const std::string status = (a.mean == mu) ? "INTEGER_MEAN_ONLY" : "NONINTEGER_MEAN_UNREACHABLE";
                f0 << GasRow(zeroGas) << ',' << static_cast<double>(mu) << ',' << static_cast<double>(modelMu) << ','
                   << static_cast<double>(a.mean) << ',' << static_cast<double>(a.variance) << ','
                   << static_cast<double>(mu) << ",0," << static_cast<double>(a.mean - mu) << ','
                   << static_cast<double>(IntegerVarianceFloor(mu)) << ',' << observed << ',' << status << '\n';
            }
        }

        const std::vector<Real> energies{500.0L, 2457.8L, 2997.9L, 5486.0L};
        const std::vector<int> segments{1, 2, 4, 8, 16, 32, 64, 128, 256, 1024, 4096, 16384, 65536, 262144};
        for (const auto& gas : gases) {
            for (const Real energy : energies) {
                const Real targetMean = energy * 1000.0L / gas.wValue;
                const Real targetVar = gas.fanoFactor * targetMean;
                for (const int k : segments) {
                    const Real mu = targetMean / k;
                    const auto a = CurrentRoundedMoments(mu, gas.fanoFactor);
                    const Real eventMean = k * a.mean;
                    const Real eventVar = k * a.variance;
                    const Real ratio = eventVar / targetVar;
                    const std::string status = (std::abs(eventMean - targetMean) > 1e-9L * std::max<Real>(1, targetMean) ||
                                                std::abs(eventVar - targetVar) > 1e-6L * std::max<Real>(1, targetVar))
                        ? "TARGET_MISMATCH" : "NUMERICALLY_CLOSE";
                    split << GasRow(gas) << ',' << static_cast<double>(energy) << ',' << k << ','
                          << static_cast<double>(mu) << ',' << static_cast<double>(eventMean) << ','
                          << static_cast<double>(eventVar) << ',' << static_cast<double>(targetMean) << ','
                          << static_cast<double>(targetVar) << ',' << static_cast<double>(eventMean - targetMean)
                          << ',' << static_cast<double>(ratio) << ','
                          << static_cast<double>(std::sqrt(eventVar) / eventMean) << ','
                          << static_cast<double>(std::sqrt(targetVar) / targetMean) << ','
                          << static_cast<double>(IntegerVarianceFloor(mu)) << ',' << status << '\n';
                }
            }
        }

        // A few aggregate MC checks use independent current-model step draws;
        // most split rows above are analytic sums rather than brute-force events.
        for (const auto& gas : gases) {
            for (const Real energy : {500.0L, 5486.0L}) {
                for (const int k : {16, 1024}) {
                    const Real targetMean = energy * 1000.0L / gas.wValue;
                    const Real mu = targetMean / k;
                    const auto a = CurrentRoundedMoments(mu, gas.fanoFactor);
                    const auto seed = DeriveIonizationSeed(root + caseIndex++);
                    IonizationModel model(gas, seed);
                    std::vector<int> totals;
                    totals.reserve(kMcEvents);
                    const double stepEnergy = static_cast<double>(energy * 1000.0L / k);
                    for (int event = 0; event < kMcEvents; ++event) {
                        long long total = 0;
                        for (int j = 0; j < k; ++j) total += model.ComputeElectrons(stepEnergy, 0.0);
                        totals.push_back(static_cast<int>(total));
                    }
                    const auto sample = Summarize(totals);
                    const Real analyticMean = k * a.mean;
                    const Real analyticVar = k * a.variance;
                    const Real meanZ = sample.meanSE > 0 ? (sample.mean - analyticMean) / sample.meanSE : 0;
                    const Real varZ = sample.varianceSE > 0 ? (sample.variance - analyticVar) / sample.varianceSE : 0;
                    mc << "event," << GasRow(gas) << ',' << static_cast<double>(energy) << ',' << k << ','
                       << static_cast<double>(mu) << ',' << seed << ',' << (kMcEvents * k) << ','
                       << static_cast<double>(analyticMean) << ',' << static_cast<double>(analyticVar) << ','
                       << static_cast<double>(sample.mean) << ',' << static_cast<double>(sample.variance) << ','
                       << static_cast<double>(sample.meanSE) << ',' << static_cast<double>(sample.varianceSE) << ','
                       << static_cast<double>(meanZ) << ',' << static_cast<double>(varZ) << '\n';
                }
            }
        }
        meta << "step_cases=" << (gases.size() * stepMeans.size()) << "\n"
             << "f0_cases=" << (gases.size() * f0Means.size()) << "\n"
             << "split_rows=" << (gases.size() * energies.size() * segments.size()) << "\n"
             << "mc_step_draws=" << (gases.size() * stepMeans.size() * kMcPerStep) << "\n"
             << "mc_event_step_draws=" << (gases.size() * 2 * 2 * kMcEvents * (16 + 1024)) << "\n";
        std::cout << "DIAGNOSTIC_OK: analytic bins/self-checks and current-model MC outputs written to "
                  << outDir << "\n"
                  << "Physical target status is recorded per row; TARGET_MISMATCH is not hidden.\n";
    } catch (const std::exception& error) {
        std::cerr << "DIAGNOSTIC_ERROR: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
